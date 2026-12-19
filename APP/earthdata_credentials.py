"""Token Earthdata protegido por Windows DPAPI para el usuario actual."""
import ast
import base64
import json
import time
import requests
import os
from pathlib import Path
import ctypes as ct
from tempfile import NamedTemporaryFile


LOCAL = Path(__file__).with_name("earthdata_local.py")


def embedded_token():
    # Leer solo el literal, sin ejecutar el archivo de configuracion.
    prefix = "EARTHDATA_DPAPI = "
    content = LOCAL.read_text(encoding="ascii").strip()
    if not content.startswith(prefix):
        raise ValueError("Configuracion Earthdata local no valida")
    return transform(ast.literal_eval(content[len(prefix):]), False)


def location():
    return Path(os.environ["LOCALAPPDATA"]) / "ARTDECO" / "earthdata.dpapi"


def transform(value, encrypt):
    class Blob(ct.Structure):
        _fields_ = [("size", ct.c_uint32), ("data", ct.c_void_p)]

    raw = value.encode("utf-16-le") if encrypt else bytes.fromhex(value)
    buf = ct.create_string_buffer(raw)
    source = Blob(len(raw), ct.addressof(buf))
    result = Blob()
    api = ct.windll.crypt32
    operation = api.CryptProtectData if encrypt else api.CryptUnprotectData
    if not operation(ct.byref(source), None, None, None, None, 1, ct.byref(result)):
        raise RuntimeError("No se pudo acceder al token Earthdata con Windows DPAPI")
    try:
        data = ct.string_at(result.data, result.size)
        return data.hex() if encrypt else data.decode("utf-16-le")
    finally:
        ct.windll.kernel32.LocalFree(ct.c_void_p(result.data))


def save_token(token):
    file = LOCAL if LOCAL.is_file() else location()
    if not token:
        login_file().unlink(missing_ok=True)
        location().unlink(missing_ok=True)
        LOCAL.unlink(missing_ok=True)
        return
    encrypted = transform(token, True)
    file.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode="w", dir=file.parent, delete=False) as tmp:
        tmp.write(f"EARTHDATA_DPAPI = {encrypted!r}\n" if file == LOCAL else encrypted)
    os.replace(tmp.name, file)


def runtime_file():
    return Path("/dev/shm") / f"artdeco-earthdata-{os.getuid()}.json"


def runtime_data():
    if os.name == "nt" or not runtime_file().exists():
        return {}
    return json.loads(runtime_file().read_text())


def store_runtime(data):
    file = runtime_file()
    with NamedTemporaryFile(mode="w", dir=file.parent, delete=False) as tmp:
        json.dump(data, tmp)
    os.replace(tmp.name, file)


def get_token():
    if "EARTHDATA_TOKEN" in os.environ:
        return os.environ["EARTHDATA_TOKEN"].strip()
    if os.name == "nt" and LOCAL.is_file():
        return embedded_token()
    if os.name == "nt" and location().is_file():
        return transform(location().read_text(), False)
    return runtime_data().get("token", "")



def login_file():
    return location().with_name("earthdata-login.dpapi")


def save_login(user, password):
    if not user or not password:
        raise ValueError("Faltan datos de acceso Earthdata")
    file = login_file()
    file.parent.mkdir(parents=True, exist_ok=True)
    encrypted = transform(json.dumps([user, password]), True)
    with NamedTemporaryFile(mode="w", dir=file.parent, delete=False) as tmp:
        tmp.write(encrypted)
    os.replace(tmp.name, file)


def expired(token):
    # Solo para decidir cuándo renovar; NASA valida la firma.
    try:
        payload = token.split(".")[1]
        return float(json.loads(base64.urlsafe_b64decode(payload + "==="))["exp"]) <= time.time()
    except (ValueError, KeyError, TypeError, IndexError):
        return False


def renew_token(previous):
    if os.name != "nt":
        login = runtime_data().get("login")
        if not login:
            raise RuntimeError("Earthdata: reinicia Docker con el lanzador WSL y una cuenta de renovación.")
        user, password = login
    elif not login_file().is_file():
        raise RuntimeError("Earthdata: configura la cuenta de renovación en el menú NOAA-20.")
    else:
        user, password = json.loads(transform(login_file().read_text(), False))
    for attempt in range(3):
        try:
            response = requests.post(
                "https://urs.earthdata.nasa.gov/api/users/find_or_create_token",
                auth=(user, password), allow_redirects=False, timeout=(20, 45),
            )
            if response.status_code in (200, 201):
                token = response.json()["access_token"]
                break
            reason = f"HTTP {response.status_code}"
            if response.status_code < 500 and response.status_code != 429:
                raise RuntimeError(f"Earthdata {reason}: revisa la cuenta de renovación NASA.")
        except (requests.RequestException, ValueError, KeyError, TypeError) as exc:
            reason = type(exc).__name__
        if attempt == 2:
            raise RuntimeError(f"Earthdata: no se pudo renovar el token ({reason}).")
        print(f"[AVISO] Earthdata: {reason}. Reintento de renovación {attempt+1}/2.", flush=True)
        time.sleep(2 ** attempt)
    if not isinstance(token, str) or not token or expired(token):
        raise RuntimeError("Earthdata no devolvió un token vigente.")
    if token != previous:
        if os.name == "nt":
            save_token(token)
        else:
            store_runtime(dict(runtime_data(), token=token))
    return token



if __name__ == "__main__":
    import sys
    data = json.load(sys.stdin)
    store_runtime(data)
    if "--start" in sys.argv:
        os.execv(sys.executable, [sys.executable, "Main_inputs_ARTDECO.py"])
