"""Comprueba la ausencia L1.5 sin confundir errores HTTP con falta de datos."""

from pathlib import Path
import json, requests, hashlib
from datetime import datetime
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "APP"))
import mplnet


def probe(out, stamp):
    day = datetime.strptime(stamp, "%Y%m%d%H").date()
    file = out / ("L15" + stamp + ".json")
    meta = dict(stamp=stamp, level="L15")
    try:
        for var in ["extinction,aerosol_top", "extinction"]:
            params = mplnet._day_parameters(
                mplnet._parameters("Barcelona", "V3", "L15", "AER", var), day
            )
            with requests.get(
                mplnet.BASE_URL, params=params, timeout=(12, 45)
            ) as response:
                response.raise_for_status()
                name = mplnet._filename(response.headers)
                meta.update(url=response.url, status=response.status_code, name=name)
                if (
                    name == "MPLNET_download_fail.txt"
                    and response.content.strip() == b"Fail, no files found"
                ):
                    meta.setdefault("empty", []).append(
                        dict(
                            url=response.url,
                            body=response.text,
                            status=response.status_code,
                        )
                    )
                    continue
                if not name or not name.endswith((".nc4", ".nc")):
                    raise ValueError("Respuesta MPLNET sin NetCDF")
                path = out / "L15" / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(response.content)
                mplnet.validate_local_mplnet_file(
                    path, datetime.combine(day, datetime.min.time())
                )
                meta.update(
                    path=str(path.resolve()),
                    sha256=hashlib.sha256(response.content).hexdigest(),
                )
                break
        if not meta.get("path") and len(meta.get("empty", [])) == 2:
            meta["state"] = "NO_DATA"
    except Exception as exc:
        meta.update(error=str(exc), state="ERROR")
    file.write_text(json.dumps(meta, indent=2))
    print(stamp, meta.get("state", "OK"), flush=True)
    return meta


if __name__ == "__main__":
    for stamp in sys.argv[2:]:
        probe(Path(sys.argv[1]), stamp)
