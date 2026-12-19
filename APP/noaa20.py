"""CERES SSF NOAA-20 FM6: subconjunto diario de Barcelona, como en CGD."""
import os
import hashlib
import time
from earthdata_credentials import expired, get_token, renew_token
from datetime import datetime, timedelta
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import requests
from netCDF4 import Dataset, date2num, num2date

COLLECTION = "C3880506472-LARC_CLOUD"
CMR = "https://cmr.earthdata.nasa.gov/search/granules.json"
HOST = "https://data.asdc.earthdata.nasa.gov/"
FIELDS = (
    "Time_and_Position/instrument_fov_longitude",
    "Time_and_Position/instrument_fov_latitude",
    "Full_Footprint_Area/surface_skin_temperature",
    "TOA_and_Surface_Fluxes/longwave_surface_emissivity",
)
UNITS = "seconds since 1970-01-01 00:00:00"


def footprints(file, date, days=1):
    with Dataset(file) as nc:
        t = nc["time"] if "time" in nc.variables else nc["Time_and_Position/time"]
        arrays = [np.ma.asarray(v[:], dtype=float).filled(np.nan)
                  for v in [t, *(nc[key] for key in FIELDS)]]
        times, lon, lat, temp, emiss = arrays
        midnight = datetime(date.year, date.month, date.day)
        start, end = date2num([midnight, midnight + timedelta(days=days)], t.units)
        valid = ((times >= start) & (times < end) &
                 (lon >= 1.899) & (lon <= 2.399) & (lat >= 41.1) & (lat <= 41.6) &
                 (temp > 0) & np.isfinite(temp) & (emiss >= 0) & (emiss <= 1))
        if not valid.any():
            return np.empty((0, 5))
        seconds = date2num(num2date(times[valid], t.units), UNITS)
        return np.column_stack([seconds, *(a[valid] for a in arrays[1:])])


def nearest(file, date, lat, lon):
    rows = footprints(file, date)
    rows = rows[(abs(rows[:, 1] - lon) < .5) & (abs(rows[:, 2] - lat) < .5)]
    if not len(rows):
        raise ValueError("NO_DATA: NOAA-20 sin huellas válidas para el día UTC")
    row = rows[np.argmin(abs(rows[:, 0] - date2num(date, UNITS)))]
    return num2date(row[0], UNITS).isoformat(), float(row[3]), float(row[4])


def granules(date):
    day = date.strftime("%Y-%m-%d")
    response = requests.get(CMR, params={
        "collection_concept_id": COLLECTION, "page_size": 100,
        "temporal": f"{day}T00:00:00Z,{day}T23:59:59Z",
        "bounding_box": "1.899,41.1,2.399,41.6",
    }, timeout=30)
    response.raise_for_status()
    urls = []
    for item in response.json()["feed"]["entry"]:
        url = next((link["href"] for link in item["links"]
                    if link["href"].startswith(HOST) and link["href"].endswith(".nc")), None)
        if not url:
            raise ValueError("CERES: gránulo sin enlace NetCDF de ASDC")
        urls.append(url)
    return sorted(set(urls))


class EarthdataSession(requests.Session):
    renewed = False

    def refresh(self):
        print("[NOAA-20] Solicitando un token vigente a NASA Earthdata.", flush=True)
        token = renew_token(self.headers["Authorization"].removeprefix("Bearer "))
        self.headers["Authorization"] = "Bearer " + token
        self.renewed = True

    def rebuild_auth(self, prepared_request, response):
        super().rebuild_auth(prepared_request, response)
        if prepared_request.url.startswith(("https://urs.earthdata.nasa.gov/", HOST)):
            prepared_request.headers["Authorization"] = self.headers["Authorization"]


class AccessDenied(ValueError):
    pass


def download(url, session, target):
    try:
        # Una solicitud nueva evita reutilizar redirecciones firmadas caducadas.
        with session.get(url, params={"download": str(time.time_ns())},
                         stream=True, timeout=(40, 120)) as response:
            status = response.status_code
            if status in (401, 403) or "html" in response.headers.get("Content-Type", ""):
                raise AccessDenied(f"Earthdata HTTP {status}: acceso denegado o sesión caducada")
            response.raise_for_status()
            with target.open("wb") as out:
                for block in response.iter_content(1024 * 1024):
                    out.write(block)
                    if out.tell() % (32 * 1024 * 1024) == 0:
                        print(f"[NOAA-20] Recibidos {out.tell() // (1024*1024)} MiB del archivo actual.", flush=True)
    except requests.RequestException as exc:
        reason = f"HTTP {exc.response.status_code}" if exc.response is not None else type(exc).__name__
        raise ValueError(f"NASA ASDC: {reason}") from None


def read_chunk(url, session, raw, date, checkpoint):
    if checkpoint.is_file():
        try:
            rows = np.load(checkpoint, allow_pickle=False)
            if rows.ndim == 2 and rows.shape[1] == 5 and np.isfinite(rows).all():
                print("[NOAA-20] Reanudando: gránulo ya procesado.", flush=True)
                return rows
        except (OSError, ValueError, EOFError):
            pass
    for attempt in range(3):
        try:
            download(url, session, raw)
            rows = footprints(raw, date)
            break
        except (OSError, ValueError, IndexError, KeyError, RuntimeError) as exc:
            if attempt == 2:
                raise ValueError(f"{url.split('/')[-1]}: {exc}. Vuelve a preparar para reanudar.") from None
            if isinstance(exc, AccessDenied):
                session.cookies.clear()
                if not session.renewed and attempt == 1:
                    session.refresh()
            print(f"[AVISO] {exc}. Reintento {attempt+1}/2.", flush=True)
            time.sleep(2 ** attempt)
    checkpoint.parent.mkdir(exist_ok=True)
    partial = raw.with_suffix(".npy")
    np.save(partial, rows, allow_pickle=False)
    os.replace(partial, checkpoint)
    return rows


def resource(folder, date, token=None):
    historical = folder / "NOAA20.nc"
    daily = folder / f"NOAA20_{date:%Y%m%d}.nc"
    print(f"[NOAA-20] Buscando temperatura y emisividad para Barcelona, {date:%Y-%m-%d %H:%M} UTC.", flush=True)
    if daily.is_file():
        print(f"[NOAA-20] Reutilizando datos diarios: {daily.name}.", flush=True)
        return daily
    if historical.is_file() and len(footprints(historical, date)):
        print("[NOAA-20] Consultando archivo local CGD.", flush=True)
        return historical
    if token is None:
        token = get_token()
    if not token:
        print("[NOAA-20] Modo local sin descarga. Se consultará el histórico CGD.", flush=True)
        return historical
    print("[NOAA-20] Consultando el catálogo NASA CMR para CERES SSF FM6.", flush=True)
    urls = granules(date)
    if not urls:
        raise ValueError("NASA CMR: sin gránulos NOAA-20 para la fecha solicitada")
    cache = folder / f".noaa20-{date:%Y%m%d}"
    checkpoints = []
    with TemporaryDirectory(dir=folder) as tmp, EarthdataSession() as session:
        session.headers["Authorization"] = "Bearer " + token
        if expired(token):
            session.refresh()
        raw = Path(tmp) / "raw.nc"
        chunks = []
        for i, url in enumerate(urls, 1):
            print(f"[NOAA-20] Gránulo {i}/{len(urls)}: {url.split('/')[-1]}", flush=True)
            checkpoint = cache / (hashlib.sha256(url.encode()).hexdigest() + ".npy")
            checkpoints.append(checkpoint)
            chunk = read_chunk(url, session, raw, date, checkpoint)
            print(f"[NOAA-20] {len(chunk)} huellas válidas en el área CGD.", flush=True)
            chunks.append(chunk)
        rows = np.concatenate(chunks)
        if not len(rows):
            raise ValueError("CERES: sin huellas válidas en el área CGD para esta fecha")
        subset = Path(tmp) / daily.name
        with Dataset(subset, "w") as nc:
            nc.collection = COLLECTION
            nc.source = "\n".join(urls)
            nc.createDimension("footprint", len(rows))
            for key, values, units in zip(("time", *FIELDS), rows.T,
                                          (UNITS, "degrees_east", "degrees_north", "K", "1")):
                var = nc.createVariable(key, "f8", ("footprint",))
                var.units = units
                var[:] = values
        nearest(subset, date, 41.38, 2.11)
        os.replace(subset, daily)
        for checkpoint in checkpoints:
            checkpoint.unlink(missing_ok=True)
        try:
            cache.rmdir()
        except OSError:
            pass
        print(f"[NOAA-20] Guardadas {len(rows)} huellas en {daily.name}.", flush=True)
    return daily
