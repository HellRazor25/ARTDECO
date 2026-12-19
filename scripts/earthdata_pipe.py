"""Puente WSL -> Docker. Solo transmite por una tubería, nunca por argumentos."""
import json
import os
from pathlib import Path
import stat
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "APP"))
import earthdata_credentials as credentials

if __name__ == "__main__":
    if not stat.S_ISFIFO(os.fstat(sys.stdout.fileno()).st_mode):
        raise SystemExit("Se requiere una tubería hacia el contenedor.")
    print(json.dumps({"token": credentials.configured_token(), "login": credentials.get_login()}))
