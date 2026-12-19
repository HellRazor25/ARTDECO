import os
import tempfile
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import requests
from requests.auth import HTTPBasicAuth
from datetime import datetime, date as date_cls
from pathlib import Path
from urllib.parse import urlsplit
from xml.etree import ElementTree

UPC_URL = "https://drive.tsc.upc.edu/remote.php/webdav/Lidar/upclidar_Data/Radiosoundings"


_session_login = None


def set_session(login=()):
    global _session_login
    _session_login = login


def get_login():
    if _session_login is not None:
        return _session_login or None
    user = os.getenv("ARTDECO_UPC_USER")
    password = os.getenv("ARTDECO_UPC_PASSWORD")
    return (user, password) if user and password else None


def verify_upc(username, password):
    """Check folder access without requesting a dated observation."""
    if not username.strip() or not password or ":" in username:
        return False, "Introduce un usuario válido y la contraseña."
    try:
        response = requests.request(
            "PROPFIND", UPC_URL + "/", headers={"Depth": "0"},
            auth=HTTPBasicAuth(username, password), timeout=(5, 12),
            allow_redirects=False,
        )
        if response.status_code == 401:
            return False, "UPC rechazó el usuario o la contraseña."
        if response.status_code == 403:
            return False, "UPC denegó el acceso a la carpeta de radiosondeos."
        if response.status_code != 207:
            return False, f"No se pudo verificar el acceso UPC (HTTP {response.status_code})."
        doc = ElementTree.fromstring(response.content)
        for prop in doc.findall("{DAV:}response/{DAV:}propstat"):
            status = prop.findtext("{DAV:}status", "").split()
            if (doc.tag == "{DAV:}multistatus" and status[1:2] == ["200"]
                    and prop.find("{DAV:}prop/{DAV:}resourcetype/{DAV:}collection") is not None):
                return True, "Acceso UPC verificado. Puedes preparar los radiosondeos en esta sesión."
    except requests.RequestException:
        return False, "No se pudo conectar con UPC. Revisa la red y vuelve a intentarlo."
    except UnicodeEncodeError:
        return False, "Las credenciales contienen caracteres incompatibles con HTTP Basic."
    except ElementTree.ParseError:
        pass
    return False, "UPC no confirmó el acceso a la carpeta de radiosondeos."


def sounding_name(when):
    stamp = when.strftime("%y%m%d" if when.year < 2013 else "%Y%m%d")
    return f"DORSBCNT0001_{when.hour:02d}{stamp}"


def radiosoun(
    date_input: str | date_cls | datetime | None = None, *, download_dir=None
):
    """Return the exact 00/12 UTC sounding; reject missing or HTML responses.

    A datetime retains its hour. A date/string requests 00 UTC, as before.
    Existing files are reused. No neighbouring date replaces a missing one.
    """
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
    name = sounding_name(date_obj)
    directory = (
        Path(download_dir)
        if download_dir is not None
        else Path(__file__).resolve().parent / "INPUTS/resources/Radiosoundings"
    )
    destination = directory / name
    if destination.is_file() and destination.stat().st_size:
        return str(destination)
    login = get_login()
    if not login:
        raise RuntimeError(
            "UNAVAILABLE: usa Acceso UPC o configura ARTDECO_UPC_USER y ARTDECO_UPC_PASSWORD"
        )
    username, password = login
    base = UPC_URL if _session_login is not None else os.getenv("ARTDECO_RS_URL", UPC_URL)
    endpoint = urlsplit(base)
    if (
        endpoint.scheme != "https"
        or endpoint.username
        or endpoint.password
        or endpoint.query
        or endpoint.fragment
    ):
        raise ValueError("Se requiere HTTPS para UPC")
    url = f"{base.rstrip('/')}/{date_obj.year}/{name}"
    try:
        with requests.Session() as session:
            session.mount(
                "https://",
                HTTPAdapter(
                    max_retries=Retry(
                        total=2,
                        backoff_factor=0.5,
                        status_forcelist=(429, 500, 502, 503, 504),
                        respect_retry_after_header=False,
                    )
                ),
            )
            response = session.get(
                url,
                auth=HTTPBasicAuth(username, password),
                timeout=(10, 60),
                allow_redirects=False,
            )
            if response.status_code == 404:
                raise FileNotFoundError("NO_DATA: UPC sin sondeo para " + name)
            if response.status_code in (401, 403):
                raise RuntimeError("UNAVAILABLE: acceso UPC denegado")
            if response.status_code != 200:
                raise RuntimeError(f"UNAVAILABLE: UPC HTTP {response.status_code}")
            content = response.content
            rows = content.splitlines()[1:]
            if (
                content.lstrip().startswith(b"<")
                or len(rows) < 2
                or any(len(row.split(b"\t")) < 5 for row in rows if row.strip())
            ):
                raise ValueError("INVALID_DATA: respuesta UPC incompleta")
        directory.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=directory, delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(content)
        try:
            temporary.replace(destination)
        finally:
            temporary.unlink(missing_ok=True)
    except requests.RequestException:
        raise RuntimeError("UNAVAILABLE: fallo de red UPC") from None
    return str(destination)
