"""Muestreo de posibles cirros: cartografía de disponibilidad, no inversión TM."""

from pathlib import Path
from datetime import datetime
import json, sys, hashlib
import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "APP"))
import mplnet


def inspect(out, stamp):
    t = datetime.strptime(stamp, "%Y%m%d%H")
    query = mplnet._day_parameters(
        mplnet._parameters(
            "Barcelona",
            "V3",
            "L15",
            "CLD",
            "cloud_base,cloud_top,extinction_lo,extinction_hi,profile_to_layer_index",
        ),
        t.date(),
    )
    p = out / f"CLD{stamp}.nc4"
    report = out / f"CLD{stamp}.json"
    meta = json.loads(report.read_bytes()) if report.exists() else {}
    if not p.exists() and not meta.get("reason"):
        with mplnet._request("GET", mplnet.BASE_URL, params=query) as res:
            meta.update(
                url=res.url, status=res.status_code, name=mplnet._filename(res.headers)
            )
            res.raise_for_status()
            if "fail" in meta["name"].lower():
                meta["reason"] = res.text[:100]
            elif meta["name"].endswith(".nc4"):
                p.write_bytes(res.content)
            else:
                raise ValueError("respuesta MPLNET no reconocida")
    if p.exists():
        mplnet._validate_netcdf(p, query, t.date())
        with Dataset(p) as f:
            get = lambda k: np.ma.filled(f[k][:], np.nan).squeeze()
            z = get("cloud_base")
            lo, hi = get("extinction_lo"), get("extinction_hi")
            m = (lo > 0) & (hi > 0) & np.isfinite(hi) & np.isfinite(lo)
            meta.update(
                sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                height_units=f["cloud_base"].units,
                extinction_units=f["extinction_lo"].units,
                intervals=int(len(z)),
                minutes_with_base_above_7km=int(
                    np.sum(np.any((z > 7) & np.isfinite(z), axis=1))
                ),
                minutes_with_finite_extinction_pair=int(np.sum(np.any(m, axis=1))),
                finite_pairs_1130_1230=int(m[690:751].sum()),
                temperature_variables=[k for k in f.variables if "temp" in k.lower()],
            )
    report.write_text(json.dumps(meta, indent=2))
    print(stamp, meta.get("reason", meta.get("finite_pairs_1130_1230")), flush=True)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    for y in range(2022, 2027):
        stamps = json.loads((out / f"dates{y}.json").read_bytes())[:6]
        for stamp in stamps:
            try:
                inspect(out, stamp)
            except Exception as e:
                (out / f"CLD{stamp}_error.json").write_text(
                    json.dumps(dict(error=str(e)))
                )
                print(stamp, str(e)[:160], flush=True)
