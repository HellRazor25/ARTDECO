"""Acceso a CERES con cuenta Earthdata local y token en memoria."""
import ast
import base64
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
import time

LOCAL = Path(__file__).with_name("ceres_login.py")
_token = ""
# None: configuración externa de la CLI. Tupla vacía: sesión cerrada en la GUI.
_session_login = None


def set_session(login=(), token=""):
    global _session_login, _token
    _session_login, _token = login, token


def get_login():
    """Lee dos cadenas sin ejecutar el archivo ni mostrar valores en errores."""
    if _session_login is not None:
        return _session_login or None
    if "EARTHDATA_USER" in os.environ or "EARTHDATA_PASSWORD" in os.environ:
        user = os.getenv("EARTHDATA_USER", "")
        password = os.getenv("EARTHDATA_PASSWORD", "")
    elif LOCAL.is_file():
        try:
            values = {}
            for stmt in ast.parse(LOCAL.read_text(encoding="utf-8-sig")).body:
                if not isinstance(stmt, ast.Assign) or len(stmt.targets) != 1:
                    raise ValueError
                values[stmt.targets[0].id] = ast.literal_eval(stmt.value)
            user, password = values["EARTHDATA_USER"], values["EARTHDATA_PASSWORD"]
            if not isinstance(user, str) or not isinstance(password, str):
                raise ValueError
        except (AttributeError, SyntaxError, KeyError, TypeError, ValueError):
            raise ValueError("Revisa las dos cadenas de ceres_login.py.") from None
    else:
        user, password = runtime_data().get("login") or ("", "")
    user = user.strip()
    if not user and not password:
        return None
    if not user or not password or ":" in user:
        raise ValueError("Completa usuario y contraseña de Earthdata o deja ambos vacíos.")
    return user, password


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


def configured_token():
    if _session_login is not None:
        return ""
    return os.getenv("EARTHDATA_TOKEN", runtime_data().get("token", "")).strip()


def enabled():
    return bool(configured_token() or get_login())


def get_token():
    token = _token or configured_token()
    if token and not expired(token):
        return token
    if token or get_login():
        return renew_token(token)
    return ""


def expired(token):
    # Solo para decidir cuándo renovar; NASA valida la firma.
    try:
        payload = token.split(".")[1]
        return float(json.loads(base64.urlsafe_b64decode(payload + "==="))["exp"]) <= time.time()
    except (ValueError, KeyError, TypeError, IndexError):
        return False


def renew_token(previous):
    global _token
    login = get_login()
    if not login:
        raise RuntimeError("Inicia sesión en Acceso CERES para renovar el acceso Earthdata.")
    _token = request_token(*login)
    return _token


def request_token(user, password):
    """Verifica la cuenta sin cambiar la sesión hasta que la interfaz lo confirme."""
    import requests

    if not user.strip() or ":" in user or not password:
        raise ValueError("Introduce un usuario válido y la contraseña.")
    for attempt in range(3):
        try:
            response = requests.post(
                "https://urs.earthdata.nasa.gov/api/users/find_or_create_token",
                auth=(user, password), allow_redirects=False, timeout=(5, 12),
            )
            if response.status_code in (200, 201):
                token = response.json()["access_token"]
                break
            reason = f"HTTP {response.status_code}"
            if response.status_code < 500 and response.status_code != 429:
                raise RuntimeError(f"Earthdata {reason}: comprueba el usuario y la contraseña de NASA.")
        except (requests.RequestException, ValueError, KeyError, TypeError) as exc:
            reason = type(exc).__name__
        if attempt == 2:
            raise RuntimeError(f"Earthdata: no se pudo renovar el token ({reason}).")
        print(f"[AVISO] Earthdata: {reason}. Reintento de renovación {attempt+1}/2.", flush=True)
        time.sleep(2 ** attempt)
    if not isinstance(token, str) or not token or expired(token):
        raise RuntimeError("Earthdata no devolvió un token vigente.")
    return token


if __name__ == "__main__":
    import sys
    data = json.load(sys.stdin)
    store_runtime(data)
    if "--start" in sys.argv:
        os.execv(sys.executable, [sys.executable, "Main_inputs_ARTDECO.py"])
