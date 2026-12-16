import requests
from requests.auth import HTTPBasicAuth
from datetime import datetime, date as date_cls
from pathlib import Path


def radiosoun(date_input: str | date_cls | datetime | None = None, *, download_dir=None):
    """Return the exact 00/12 UTC sounding; reject missing or HTML responses.

    A datetime retains its hour. A date/string requests 00 UTC, as before.
    Existing files are reused. No neighbouring date replaces a missing one.
    """
    username = 'fernando.pincay'
    password = 'Mimadre196455!'
    if date_input is None:
        date_input = input("Fecha (YYYY-MM-DD): ").strip()
    if isinstance(date_input, datetime):
        date_obj = date_input
    elif isinstance(date_input, date_cls):
        date_obj = datetime.combine(date_input, datetime.min.time())
    elif isinstance(date_input, str):
        try:
            date_obj = datetime.strptime(date_input, "%Y-%m-%d")
        except ValueError as exc:
            raise ValueError("La fecha de radiosondeo debe ser YYYY-MM-DD.") from exc
    else:
        raise TypeError("La fecha de radiosondeo debe ser str, date o datetime.")
    if date_obj.hour not in (0, 12):
        raise ValueError("El radiosondeo debe solicitarse a las 00 o 12 UTC.")
    stamp = date_obj.strftime("%y%m%d" if date_obj.year < 2013 else "%Y%m%d")
    name = f"DORSBCNT0001_{date_obj.hour:02d}{stamp}"
    directory = Path(download_dir) if download_dir is not None else Path(__file__).resolve().parent / "INPUTS/resources/Radiosoundings"
    destination = directory / name
    if destination.is_file() and destination.stat().st_size:
        return str(destination)
    url = f"https://drive.tsc.upc.edu/remote.php/webdav/Lidar/upclidar_Data/Radiosoundings/{date_obj.year}/{name}"
    try:
        with requests.get(url, auth=HTTPBasicAuth(username, password), timeout=(10, 60)) as response:
            response.raise_for_status()
            content = response.content
            if not content.strip() or "text/html" in response.headers.get("Content-Type", "").lower() or content.lstrip().startswith(b"<"):
                raise ValueError(f"El servidor no devolvió un radiosondeo válido para {date_obj:%Y-%m-%d %H:00} UTC.")
        directory.mkdir(parents=True, exist_ok=True)
        temporary = destination.with_name(destination.name + ".part")
        try:
            temporary.write_bytes(content)
            temporary.replace(destination)
        finally:
            temporary.unlink(missing_ok=True)
    except requests.RequestException as exc:
        raise RuntimeError(f"No se pudo obtener el radiosondeo del {date_obj:%Y-%m-%d %H:00} UTC; "
                           "revisa su disponibilidad y el acceso al servidor.") from exc
    return str(destination)
