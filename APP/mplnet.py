"""Consultas y descargas verificadas de MPLNET, sin caché persistente.

Disponibilidad pública: calendario oficial + cabeceras del servicio de descarga.
Un quicklook no garantiza que el archivo sea público. La ventana móvil cubre
cinco años de calendario UTC, incluido hoy. Admite fechas históricas verificadas.
API NASA: https://mplnet.gsfc.nasa.gov/mplnet_web_services.cgi?download=
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import date, datetime, timedelta, timezone
from email.message import Message
from html.parser import HTMLParser
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import tempfile
import threading
import time
from typing import List, Union
from urllib.parse import parse_qs, unquote, urlsplit
import zipfile

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

BASE_URL = os.getenv("ARTDECO_MPLNET_URL","https://mplnet.gsfc.nasa.gov/download")
CALENDAR_URL = os.getenv("ARTDECO_MPLNET_CALENDAR","https://mplnet.gsfc.nasa.gov/data")
for endpoint in (BASE_URL,CALENDAR_URL):
    parts=urlsplit(endpoint)
    if parts.scheme!="https" or parts.username or parts.password or parts.query or parts.fragment:
        raise ValueError("MPLNET requiere URL HTTPS sin credenciales ni consulta")
CACHE_TTL = 1800  # segundos; nunca conserva respuestas fallidas de red
_TIMEOUT = (15, 90)
_CACHE = {}
_LOCK = threading.RLock()
_LOCAL = threading.local()
_HDF5_MAGIC = b"\x89HDF\r\n\x1a\n"


class MPLNETAvailabilityError(RuntimeError):
    """No se pudo comprobar el índice; no equivale a ausencia de datos."""


def _normalise_date(value):
    if isinstance(value, datetime):
        return value.astimezone(timezone.utc).date() if value.tzinfo else value.date()
    if isinstance(value, date):
        return value
    if isinstance(value, str) and re.fullmatch(r"[0-9]{8}", value):
        return datetime.strptime(value, "%Y%m%d").date()
    raise ValueError("La fecha debe ser date/datetime o una fecha válida YYYYMMDD.")


def _availability_start_date(end):
    """Primer día de los cinco años de calendario anteriores, incluido end."""
    try:
        anniversary = end.replace(year=end.year - 5)
    except ValueError:
        # El 29 de febrero no existe en el año de la quinta fecha aniversario.
        anniversary = end.replace(year=end.year - 5, day=28)
    return anniversary + timedelta(days=1)


def _parameters(site, version, level, product, var):
    for name, value in (("site", site), ("version", version), ("level", level), ("product", product)):
        if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value):
            raise ValueError(f"Parámetro MPLNET inválido: {name}={value!r}.")
    if version not in {"V2", "V3"} or level not in {"L1", "L15", "L2", "L3"}:
        raise ValueError("Versión o nivel MPLNET no admitido.")
    variables = var.split(",") if isinstance(var, str) else []
    if not variables or any(not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", item) for item in variables):
        raise ValueError("var debe contener nombres de variables separados por comas.")
    return {"site": site, "version": version, "level": level, "product": product, "var": var}


def _request(method, url, **kwargs):
    if not hasattr(_LOCAL, "session"):
        session = requests.Session()
        retries = Retry(total=2, connect=2, read=2, status=2, backoff_factor=0.5,
                        status_forcelist=(429, 500, 502, 503, 504),
                        allowed_methods=frozenset({"GET", "HEAD"}), raise_on_status=False)
        session.mount("https://", HTTPAdapter(max_retries=retries))
        _LOCAL.session = session
    return _LOCAL.session.request(method, url, timeout=_TIMEOUT,
                                  allow_redirects=True, **kwargs)


def _cached(key):
    with _LOCK:
        item = _CACHE.get(key)
        if item and time.monotonic() - item[0] < CACHE_TTL:
            return item[1]
    return None


def _remember(key, value):
    with _LOCK:
        _CACHE[key] = (time.monotonic(), value)
    return value


class _Calendar(HTMLParser):
    """Lee los días del calendario y verifica el producto seleccionado."""
    def __init__(self):
        super().__init__()
        self.month = None
        self.daily = False
        self.absent = False
        self.select = None
        self.selected = {}
        self.months = set()
        self.dates = set()
        self.day_count = 0

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "select":
            self.select = attrs.get("name")
        elif tag == "option" and self.select and "selected" in attrs:
            self.selected[self.select] = attrs.get("value")
        elif tag == "a":
            query = parse_qs(urlsplit(attrs.get("href", "")).query)
            month = query.get("mo", [""])[0]
            if re.fullmatch(r"[0-9]{6}", month):
                self.month = month
                self.months.add(month)
                self.daily = False
            elif self.month:
                self.daily = True
                self.absent = "n" in attrs.get("class", "").split()

    def handle_data(self, data):
        if self.daily and re.fullmatch(r"[0-9]{1,2}", data.strip()):
            day = date(int(self.month[:4]), int(self.month[4:]), int(data.strip()))
            self.day_count += 1
            if not self.absent:
                self.dates.add(day)

    def handle_endtag(self, tag):
        if tag == "a":
            self.daily = False
        elif tag == "select":
            self.select = None


def _calendar_dates(params, refresh):
    key = ("calendar", params["site"], params["version"], params["level"], params["product"])
    cached = None if refresh else _cached(key)
    if cached is not None:
        return cached
    try:
        with _request("GET", CALENDAR_URL, params={"s": params["site"], "v": params["version"],
                                                    "product": f'{params["level"]}_{params["product"]}'}) as response:
            response.raise_for_status()
            calendar = _Calendar()
            calendar.feed(response.text)
        expected = {"s": params["site"], "v": params["version"],
                    "product": f'{params["level"]}_{params["product"]}'}
        if any(calendar.selected.get(name) != value for name, value in expected.items()):
            raise ValueError("El calendario no devuelve la estación, versión y producto solicitados.")
        if not calendar.months or not calendar.day_count:
            raise ValueError("El calendario MPLNET no tiene una estructura reconocible.")
    except (requests.RequestException, ValueError) as error:
        raise MPLNETAvailabilityError(f"No se pudo consultar la disponibilidad MPLNET: {error}") from error
    return _remember(key, frozenset(calendar.dates))


def _filename(headers):
    message = Message()
    message["Content-Disposition"] = headers.get("Content-Disposition", "")
    filename = unquote(message.get_filename() or "")
    if filename and (filename != PurePosixPath(filename).name or "\\" in filename or "\x00" in filename):
        raise ValueError("MPLNET devuelve un nombre de archivo inseguro.")
    return filename


def _file_date(filename, params):
    pattern = (rf'MPLNET_{re.escape(params["version"])}_{re.escape(params["level"])}_'
               rf'{re.escape(params["product"])}_([0-9]{{8}})_[A-Za-z0-9]+_'
               rf'{re.escape(params["site"])}\.nc(?:4)?$')
    match = re.fullmatch(pattern, filename)
    return _normalise_date(match.group(1)) if match else None


def _day_parameters(params, day):
    return {**params, "year": day.year, "month": day.month, "day": day.day}


def _public_day(params, day, refresh=False):
    key = ("public", *params.values(), day)
    cached = None if refresh else _cached(key)
    if cached is not None:
        return cached
    try:
        with _request("HEAD", BASE_URL, params=_day_parameters(params, day)) as response:
            if response.status_code == 404:
                return _remember(key, False)
            if response.status_code not in {405, 501}:
                response.raise_for_status()
                filename = _filename(response.headers)
                if "fail" in filename.lower():
                    return _remember(key, False)
                if filename:
                    if _file_date(filename, params) != day:
                        raise ValueError(f"MPLNET anuncia un archivo inesperado para {day}: {filename}.")
                    return _remember(key, True)
        # Algunos servidores no admiten HEAD. GET lee ocho bytes y cierra el flujo.
        with _request("GET", BASE_URL, params=_day_parameters(params, day), stream=True) as response:
            if response.status_code == 404:
                return _remember(key, False)
            response.raise_for_status()
            filename = _filename(response.headers)
            first = next(response.iter_content(128), b"")
            if "fail" in filename.lower() or first.lstrip().lower().startswith(b"fail"):
                return _remember(key, False)
            if _file_date(filename, params) != day or not _is_netcdf(first):
                raise ValueError(f"La respuesta MPLNET de {day} no es el netCDF solicitado.")
        return _remember(key, True)
    except (requests.RequestException, ValueError) as error:
        raise MPLNETAvailabilityError(f"No se pudo verificar el archivo MPLNET de {day}: {error}") from error


def get_mplnet_available_dates(*, site="Barcelona", product="AER", var="extinction",
                              version="V3", level="L1", start_date=None, end_date=None,
                              refresh=False) -> set[date]:
    """Días con archivo público confirmado, por defecto los últimos cinco años UTC.

    Consulta un calendario compacto y confirma los candidatos con HEAD (máximo
    cuatro solicitudes simultáneas, sin descargar perfiles). HTTP 200 con archivo
    ``fail`` significa ausencia; un fallo de red lanza MPLNETAvailabilityError.
    Caché sólo en memoria durante 30 minutos. ``refresh=True`` fuerza la consulta.
    Tener archivo no garantiza datos válidos para cada minuto o altura; el lector
    del perfil valida las variables y observaciones al preparar los inputs.
    """
    params = _parameters(site, version, level, product, var)
    end = _normalise_date(end_date) if end_date is not None else datetime.now(timezone.utc).date()
    start = _normalise_date(start_date) if start_date is not None else _availability_start_date(end)
    if start > end:
        raise ValueError("La fecha inicial no puede ser posterior a la fecha final.")
    candidates = sorted(day for day in _calendar_dates(params, refresh) if start <= day <= end)
    available = set()
    with ThreadPoolExecutor(max_workers=4) as executor:
        futures = {executor.submit(_public_day, params, day, refresh): day for day in candidates}
        for future in as_completed(futures):
            if future.result():
                available.add(futures[future])
    return available


def _is_netcdf(first):
    return first.startswith(_HDF5_MAGIC) or first[:4] in (b"CDF\x01", b"CDF\x02", b"CDF\x05")


def _validate_netcdf(path, params, expected_day, *, require_site=False):
    """Comprueba formato, variables y estación antes de publicar el archivo."""
    with path.open("rb") as handle:
        if not _is_netcdf(handle.read(8)):
            raise ValueError("El archivo descargado no tiene formato netCDF/HDF5.")
    try:
        from netCDF4 import Dataset, num2date
    except ImportError as error:
        raise ImportError("Se necesita netCDF4 para validar la descarga MPLNET.") from error
    with Dataset(path) as dataset:
        missing = set(params["var"].split(",")) - set(dataset.variables)
        if missing:
            raise ValueError(f"La descarga MPLNET no contiene las variables solicitadas: {sorted(missing)}.")
        recorded_site = getattr(dataset, "site", None)
        if recorded_site is not None and str(recorded_site).strip() != params["site"]:
            raise ValueError("El archivo MPLNET pertenece a otra estación.")
        if (require_site and recorded_site is None
                and _file_date(path.name, params) != expected_day):
            raise ValueError("No se puede comprobar la estación del archivo MPLNET: "
                             "se necesita el atributo site o un nombre canónico.")
        if "time" not in dataset.variables:
            raise ValueError("El archivo MPLNET no contiene tiempos de observación.")
        times = dataset.variables["time"]
        units = getattr(times, "units", None)
        if not units:
            raise ValueError("Los tiempos MPLNET no tienen unidades CF.")
        values = times[:]
        finite = [float(value) for value in values if not getattr(value, "mask", False)
                  and float("-inf") < float(value) < float("inf")]
        if not finite:
            raise ValueError("El archivo MPLNET no tiene tiempos válidos.")
        decoded = num2date([min(finite), max(finite)], units=units,
                           calendar=getattr(times, "calendar", "standard"))
        if any(date(value.year, value.month, value.day) != expected_day for value in decoded):
            raise ValueError("Las fechas CF del netCDF no corresponden al día solicitado.")


def validate_local_mplnet_file(path, target_date, *, site="Barcelona", var="extinction") -> Path:
    """Valida un archivo ya descargado, sin consultar disponibilidad ni descargar.

    Requiere formato netCDF/HDF5, variables solicitadas y tiempos CF del día UTC
    objetivo. La estación se acredita con el atributo ``site`` o con un nombre
    MPLNET canónico; si ambos existen deben coincidir. Un nombre canónico debe
    declarar también el día objetivo. No activa replay histórico ni modifica el
    archivo. La validez del perfil de extinción la comprueba su lector.
    """
    path = Path(path)
    target = _normalise_date(target_date)
    params = _parameters(site, "V3", "L1", "AER", var)
    if not path.is_file():
        raise FileNotFoundError(f"No existe el archivo MPLNET local: {path}")
    canonical = re.fullmatch(
        r"MPLNET_(V2|V3)_(L1|L15|L2|L3)_([A-Za-z0-9][A-Za-z0-9_.-]*)_"
        r"([0-9]{8})_[A-Za-z0-9]+_([A-Za-z0-9][A-Za-z0-9_.-]*)\.nc(?:4)?",
        path.name,
    )
    if canonical:
        version, level, product, named_date, named_site = canonical.groups()
        if named_site != site:
            raise ValueError("El nombre del archivo MPLNET declara otra estación.")
        if _normalise_date(named_date) != target:
            raise ValueError("El nombre del archivo MPLNET no corresponde al día solicitado.")
        params = _parameters(site, version, level, product, var)
    _validate_netcdf(path, params, target, require_site=True)
    return path


def download_mplnet_range(target_date: Union[str, date], *, site="Barcelona", product="AER",
                          var="extinction", version="V3", level="L1",
                          download_dir: Union[str, Path] = Path("INPUTS/resources"),
                          unzip=True, keep_zip=True) -> Union[Path, List[Path]]:
    """Descarga el día objetivo y, si existe, el anterior; rechaza un objetivo ausente.

    ``unzip=True`` devuelve siempre una lista de Path (también para un nc4 único).
    ``unzip=False`` devuelve el archivo recibido, nc4 o ZIP. La API puede devolver
    HTTP 200 con texto ``Fail``: esa respuesta nunca se guarda como dato. Descargas
    y extracciones se validan en archivos temporales y se publican con os.replace;
    un error elimina los temporales. No se extraen rutas arbitrarias del ZIP.
    """
    target = _normalise_date(target_date)
    params = _parameters(site, version, level, product, var)
    previous = target - timedelta(days=1)
    available = get_mplnet_available_dates(**params, start_date=previous, end_date=target)
    if target not in available:
        raise FileNotFoundError(f"MPLNET no tiene archivo público {version}/{level}/{product} de {site} para {target}.")
    start = previous if previous in available else target
    query = _day_parameters(params, start)
    if start != target:
        query.update(app="download_tool", eyear=target.year, emonth=target.month, eday=target.day,
                     no_qa="false", no_flags="false")
    directory = Path(download_dir)
    directory.mkdir(parents=True, exist_ok=True)
    print(f"Consultando MPLNET {site} {start} → {target} ({var})…")
    with tempfile.TemporaryDirectory(prefix=".mplnet-", dir=directory) as staging:
        staging = Path(staging)
        payload = staging / "download.part"
        with _request("GET", BASE_URL, params=query, stream=True) as response:
            response.raise_for_status()
            filename = _filename(response.headers)
            if "fail" in filename.lower():
                raise FileNotFoundError(f"El servicio MPLNET no devuelve archivos para {target}; vuelva a consultar disponibilidad.")
            size = 0
            with payload.open("wb") as handle:
                for chunk in response.iter_content(65536):
                    if chunk:
                        size += len(chunk)
                        if size > 512 * 1024 * 1024:
                            raise ValueError("La descarga MPLNET de dos días excede 512 MiB.")
                        handle.write(chunk)
            expected_length = response.headers.get("Content-Length")
            if expected_length and not response.headers.get("Content-Encoding") and size != int(expected_length):
                raise ValueError("La descarga MPLNET está incompleta.")
        with payload.open("rb") as handle:
            first = handle.read(128)
        if first.lstrip().lower().startswith(b"fail"):
            raise FileNotFoundError(f"MPLNET responde sin archivos para {target}.")
        if zipfile.is_zipfile(payload):
            files = []
            dates = set()
            with zipfile.ZipFile(payload) as archive:
                members = archive.infolist()
                if sum(member.file_size for member in members) > 512 * 1024 * 1024:
                    raise ValueError("El ZIP MPLNET excede 512 MiB descomprimidos.")
                for member in members:
                    name = PurePosixPath(member.filename)
                    if name.is_absolute() or ".." in name.parts or "\\" in member.filename:
                        raise ValueError("El ZIP MPLNET contiene rutas inseguras.")
                    if (member.external_attr >> 16) & 0o170000 == 0o120000:
                        raise ValueError("El ZIP MPLNET contiene enlaces simbólicos.")
                    if member.is_dir():
                        continue
                    day = _file_date(name.name, params)
                    if day is None or not start <= day <= target:
                        raise ValueError(f"Archivo inesperado en el ZIP MPLNET: {member.filename}.")
                    if name.name in {path.name for path in files}:
                        raise ValueError("El ZIP MPLNET contiene nombres de archivo duplicados.")
                    path = staging / name.name
                    with archive.open(member) as source, path.open("wb") as destination:
                        shutil.copyfileobj(source, destination)
                    _validate_netcdf(path, params, day)
                    files.append(path)
                    dates.add(day)
            if target not in dates:
                raise FileNotFoundError("El ZIP contiene datos anteriores pero no el día objetivo solicitado.")
            archive_path = directory / (filename or f"mplnet_{site}_{start:%Y%m%d}-{target:%Y%m%d}.zip")
            if not unzip:
                os.replace(payload, archive_path)
                return archive_path
            result = []
            for path in files:
                destination = directory / path.name
                os.replace(path, destination)
                result.append(destination)
            if keep_zip:
                os.replace(payload, archive_path)
            return sorted(result)
        if not _is_netcdf(first):
            raise ValueError("La respuesta MPLNET no es un ZIP ni un netCDF válido.")
        _validate_netcdf(payload, params, target)
        filename = filename or f"MPLNET_{version}_{level}_{product}_{target:%Y%m%d}_MPLunknown_{site}.nc4"
        if _file_date(filename, params) != target:
            raise FileNotFoundError("El netCDF recibido no corresponde al día objetivo solicitado.")
        destination = directory / filename
        os.replace(payload, destination)
        return [destination] if unzip else destination


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Disponibilidad pública MPLNET de los últimos cinco años; no descarga perfiles.")
    parser.add_argument("--site", default="Barcelona")
    parser.add_argument("--version", default="V3")
    parser.add_argument("--level", default="L1")
    parser.add_argument("--product", default="AER")
    parser.add_argument("--var", default="extinction")
    parser.add_argument("--start", help="Inicio opcional YYYYMMDD para consultas históricas")
    parser.add_argument("--end", help="Final opcional YYYYMMDD")
    parser.add_argument("--refresh", action="store_true")
    options = parser.parse_args()
    end = _normalise_date(options.end) if options.end else datetime.now(timezone.utc).date()
    start = _normalise_date(options.start) if options.start else _availability_start_date(end)
    dates = get_mplnet_available_dates(site=options.site, version=options.version, level=options.level,
                                      product=options.product, var=options.var, start_date=start,
                                      end_date=end, refresh=options.refresh)
    print(f"{options.site} {options.version}/{options.level}/{options.product}: {len(dates)} días disponibles de {start} a {end}")
    for day in sorted(dates):
        print(day.strftime("%Y%m%d"))
