"""CAMS European air quality reanalyses: O3 de MONARCH para Barcelona."""
from calendar import monthrange
import errno
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
import time
import zipfile

from netCDF4 import Dataset, num2date
import numpy as np
import requests

SITE = "https://ads.atmosphere.copernicus.eu"
API = SITE + "/api"
DATASET = "cams-europe-air-quality-reanalyses"
PRODUCT = SITE + "/datasets/" + DATASET
LEVELS = (0, 50, 100, 250, 500, 750, 1000, 2000, 3000, 5000)
TYPES = {"validated_reanalysis": "Validated", "interim_reanalysis": "Interim"}
STATION = (41.38, 2.11)
_session = None  # None: consola. La interfaz siempre comienza con sesión vacía.


def set_session(key=""):
    global _session
    _session = key


def access_key():
    return os.getenv("ARTDECO_CAMS_TOKEN", "").strip() if _session is None else _session


def local_key():
    """Importación explícita de la clave local; nunca usar un servidor configurable."""
    try:
        lines = (Path.home() / ".cdsapirc").read_text(encoding="utf-8-sig").splitlines()
        values = {k.strip(): v.strip() for k, v in (line.split(":", 1) for line in lines if ":" in line)}
        if values.get("url", "").rstrip("/") == API and values.get("key"):
            return values["key"]
    except OSError:
        pass
    raise RuntimeError("No hay una clave local configurada para ADS en ~/.cdsapirc.")


def client(key):
    from ecmwf.datastores import Client
    return Client(url=API, key=key, timeout=(10, 60), progress=False, maximum_tries=2,
                  retry_after=3, sleep_max=12, log_callback=lambda *args, **kwargs: None)


def verify(email, key):
    """No enviar la contraseña web como clave ni guardar información de la cuenta."""
    try:
        ads = client(key)
        account = ads.check_authentication()
        accepted = ads.get_accepted_licences()
    except Exception:
        raise RuntimeError("ADS no pudo verificar la cuenta. Revisa el token personal y la conexión.") from None
    if not account.get("email") or (email and account["email"].casefold() != email.casefold()):
        raise RuntimeError("El correo no coincide con la cuenta del token ADS.")
    if not any(item["id"] == "cc-by" and item["revision"] >= 1 for item in accepted):
        raise RuntimeError("Falta aceptar la licencia CC-BY en la pestaña Download del producto CAMS.")


def product_type(day):
    """El intervalo general del catálogo puede estar desactualizado. Consultar las combinaciones."""
    response = requests.get(f"{API}/catalogue/v1/collections/{DATASET}", timeout=(5, 15))
    response.raise_for_status()
    url = next(link["href"] for link in response.json()["links"] if link["rel"] == "constraints")
    response = requests.get(url, timeout=(5, 15))
    response.raise_for_status()
    rows = response.json()
    for kind in TYPES:
        levels = set()
        for row in rows:
            if ("monarch" in row["model"] and "ozone" in row["variable"]
                    and day.strftime("%Y") in row["year"] and day.strftime("%m") in row["month"]
                    and kind in row["type"]):
                levels.update(map(int, row["level"]))
        if levels.issuperset(LEVELS):
            return kind
    return None


def parameters(day, kind):
    return dict(variable=["ozone"], model=["monarch"], level=list(map(str, LEVELS)),
                type=[kind], year=[day.strftime("%Y")], month=[day.strftime("%m")])


def retrieve(key, day, kind, target):
    """Tiempo de cola acotado y errores sin URLs firmadas ni respuestas privadas."""
    try:
        job = client(key).submit(DATASET, parameters(day, kind))
        deadline = time.monotonic() + 1800
        while not job.results_ready:
            if time.monotonic() >= deadline:
                raise TimeoutError
            time.sleep(10)
        result = job.get_results()
        if shutil.disk_usage(target.parent).free < result.content_length + 1_000_000_000:
            raise OSError(errno.ENOSPC, "CAMS")
        print(f"[CAMS] Descargando {result.content_length / 1e6:.0f} MB de ADS.", flush=True)
        result.download(str(target))
    except TimeoutError:
        raise RuntimeError("CAMS: solicitud pendiente tras 30 min. Consulta tus solicitudes en ADS.") from None
    except OSError as exc:
        if exc.errno == errno.ENOSPC:
            raise RuntimeError("CAMS: se necesitan unos 10 GB libres para procesar el mes.") from None
        raise RuntimeError("CAMS: error de red o de escritura al obtener el mes.") from None
    except Exception:
        raise RuntimeError("CAMS: falló la descarga. Comprueba Acceso CAMS, licencia y solicitudes en ADS.") from None


def read_level(path, day, kind):
    """El ZIP de ADS contiene un NetCDF (time, lat, lon) por altura sobre el suelo."""
    with Dataset(path) as nc:
        var = nc["o3"]
        match = re.search(r"at (\d+) meters above the surface from MONARCH\b", var.source, re.I)
        if (not match or var.standard_name != "mass_concentration_of_ozone_in_air"
                or var.units.replace("μ", "µ") not in ("µg/m3", "ug/m3", "µg m-3")
                or set(var.dimensions) != {"time", "lat", "lon"}
                or TYPES[kind].lower() + " reanalysis" not in nc.Title.lower()):
            raise ValueError("CAMS: el producto, modelo, ejes o unidades de ozono no corresponden a MONARCH.")
        level = int(match[1])
        selection, grid = {}, []
        for axis, target in zip(("lat", "lon"), STATION):
            values = nc[axis][:]
            index = int(np.argmin(abs(values - target)))
            if np.ma.is_masked(values) or not abs(values[index] - target) <= 0.05001:
                raise ValueError("CAMS: Barcelona queda fuera de la malla.")
            selection[axis] = index
            grid.append(round(float(values[index]), 6))
        t = nc["time"]
        dates = num2date(t[:], t.units, calendar=getattr(t, "calendar", "standard"))
        indices = [i for i, dt in enumerate(dates) if (dt.hour, dt.minute, dt.second) == (12, 0, 0)]
        stamps = [dates[i].strftime("%Y%m%d%H") for i in indices]
        if stamps != monthly_stamps(day):
            raise ValueError("CAMS: falta la hora exacta de las 12 UTC o el mes no coincide.")
        selection["time"] = indices
        data = var[tuple(selection[axis] for axis in var.dimensions)]
        if np.ma.is_masked(data) or not np.isfinite(data).all() or np.any(data < 0):
            raise ValueError("CAMS: concentración de ozono no válida.")
        return level, grid, data.tolist()


def monthly_stamps(day):
    return [f"{day:%Y%m}{d:02}12" for d in range(1, monthrange(day.year, day.month)[1] + 1)]


def extract_month(archive, day, kind, work):
    """Leer de uno en uno; no extraer nombres ni rutas del archivo remoto."""
    columns, grid = {}, None
    with zipfile.ZipFile(archive) as z:
        files = [info for info in z.infolist() if info.filename.endswith(".nc")]
        if len(files) != len(LEVELS) or any(info.file_size > 1_000_000_000 for info in files):
            raise ValueError("CAMS: ZIP mensual inesperado, se requieren diez niveles.")
        for info in files:
            path = work / "level.nc"
            with z.open(info) as src, path.open("wb") as target:
                shutil.copyfileobj(src, target, length=1024**2)
            level, cell, values = read_level(path, day, kind)
            if level not in LEVELS or level in columns or (grid and grid != cell):
                raise ValueError("CAMS: altura repetida, desconocida o celda incoherente.")
            grid = cell
            columns[level] = values
    return dict(dataset=DATASET, request=parameters(day, kind), grid=grid, units="µg/m³",
                ozone={stamp: [columns[z][i] for z in LEVELS]
                       for i, stamp in enumerate(monthly_stamps(day))})


def cache_file(inputs, day, kind):
    outputs = Path(os.getenv("ARTDECO_OUTPUTS_DIR", inputs.parent / "OUTPUTS"))
    return outputs / "CAMS" / f"MONARCH_{TYPES[kind]}_{day:%Y%m}.json"


def read_cache(path, day, kind):
    month = json.loads(path.read_text(encoding="utf-8"))
    grid = np.asarray(month["grid"], dtype=float)
    values = np.asarray(list(month["ozone"].values()), dtype=float)
    if (month["dataset"] != DATASET or month["request"] != parameters(day, kind)
            or month["units"] != "µg/m³" or grid.shape != (2,)
            or not np.all(abs(grid - STATION) <= 0.05001)
            or sorted(month["ozone"]) != monthly_stamps(day)
            or values.shape != (len(monthly_stamps(day)), len(LEVELS))
            or not np.isfinite(values).all() or np.any(values < 0)):
        raise ValueError("CAMS: caché mensual inválida.")
    return month


def resolve(inputs, date):
    """Priorizar Validated; conservar acceso sin conexión a la caché ya verificada."""
    if os.getenv("ARTDECO_CAMS_FILE") or (date.hour, date.minute, date.second) != (12, 0, 0):
        return None
    key = access_key()
    kind = None
    for candidate in TYPES:
        path = cache_file(inputs, date, candidate)
        if path.is_file():
            if key and candidate == "interim_reanalysis":
                try:
                    kind = product_type(date)
                except (requests.RequestException, ValueError, KeyError, StopIteration):
                    kind = None
                if kind == "validated_reanalysis":
                    break
            read_cache(path, date, candidate)
            return path, candidate
    if not key:
        return None
    kind = kind or product_type(date)
    if not kind:
        return None
    path = cache_file(inputs, date, kind)
    print(f"[CAMS] MONARCH {TYPES[kind]} {date:%Y-%m} · solicitando los diez niveles.", flush=True)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        work = Path(tmp)
        archive = work / "ads.zip"
        retrieve(key, date, kind, archive)
        month = extract_month(archive, date, kind, work)
        ready = work / path.name
        ready.write_text(json.dumps(month, allow_nan=False, indent=2), encoding="utf-8")
        read_cache(ready, date, kind)
        ready.replace(path)
    return path, kind


def apply_ozone(root, profile, path, date, kind):
    """Interpolar concentración en altura antes de convertir con P y T de cada nivel."""
    from atmosphere_artdeco import STANDARD_PROFILE, write_atm_file

    month = read_cache(path, date, kind)
    stamp = date.strftime("%Y%m%d%H")
    concentration = month["ozone"][stamp]
    atm = np.loadtxt(profile, skiprows=10)
    z = atm[:, 0] * 1000
    use = (z >= 0) & (z <= LEVELS[-1])
    if not use.any():
        raise ValueError("CAMS: la atmósfera no tiene niveles entre 0 y 5000 m.")
    # µg/m³ -> g/m³ y fracción molar -> ppmv se cancelan. M en g/mol, P en Pa.
    atm[use, 4] = np.interp(z[use], LEVELS, concentration) * 8.314462618 * atm[use, 2] / (48 * atm[use, 1] * 100)
    write_atm_file(root, profile, atm)
    return dict(dataset=DATASET, request=month["request"], stamp_utc=stamp,
                grid=month["grid"], units=month["units"], ozone=concentration,
                height_m=list(LEVELS), above_5000_m=STANDARD_PROFILE, file=path.name)
