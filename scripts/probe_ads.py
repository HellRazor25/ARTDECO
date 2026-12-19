"""Prueba acotada de EAC4 con la cuenta oficial ADS local; sin registrar la clave."""

import json, sys, logging
from datetime import datetime
from pathlib import Path
import netCDF4 as nc
import requests

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
date = datetime.strptime(sys.argv[2], "%Y%m%d")
day = date.date().isoformat()
dataset = "cams-global-reanalysis-eac4"
base = "https://ads.atmosphere.copernicus.eu/api"
levels = [
    1,
    2,
    3,
    5,
    7,
    10,
    20,
    30,
    50,
    70,
    100,
    150,
    200,
    250,
    300,
    400,
    500,
    600,
    700,
    800,
    850,
    900,
    925,
    950,
    1000,
]
request = dict(
    variable=["ozone"],
    pressure_level=list(map(str, levels)),
    date=[f"{day}/{day}"],
    time=["12:00"],
    area=[42, 1.5, 40.5, 3],
    data_format="netcdf",
)
meta = dict(
    dataset=dataset,
    request=request,
    endpoint=base,
    usage="Prueba de adquisición; no sustituye al fichero original",
)
logging.disable(logging.CRITICAL)
try:
    import cdsapi

    info = requests.get(base + "/catalogue/v1/collections/" + dataset, timeout=18)
    meta["catalogue_status"] = info.status_code
    if info.ok:
        meta["coverage"] = info.json().get("extent", {}).get("temporal")
    dest = out / f"eac4_{date:%Y%m%d}.nc"
    temp = dest.with_suffix(".part.nc")
    if not dest.exists():
        client = cdsapi.Client(
            quiet=True, progress=False, timeout=45, retry_max=2, sleep_max=10
        )
        client.retrieve(dataset, request, str(temp))
    with nc.Dataset(dest if dest.exists() else temp) as f:
        var = f["go3"]
        if (
            var.units not in ("kg kg**-1", "kg/kg", "kg kg-1")
            or sorted(f["pressure_level"][:].tolist()) != levels
        ):
            raise ValueError("Unidades o presiones de EAC4 incorrectas")
        time = f["valid_time"]
        if nc.num2date(time[0], time.units).strftime("%Y%m%d%H") != f"{date:%Y%m%d}12":
            raise ValueError("Hora EAC4 incorrecta")
        meta.update(
            status="DOWNLOADED",
            units=var.units,
            dimensions=var.dimensions,
            shape=var.shape,
            min=float(var[:].min()),
            max=float(var[:].max()),
        )
    if not dest.exists():
        temp.replace(dest)
except Exception as exc:
    meta.update(
        status="BLOCKED",
        error=type(exc).__name__,
        http=getattr(getattr(exc, "response", None), "status_code", None),
    )
    for reason in (
        "licence",
        "license",
        "terms",
        "forbidden",
        "not authorised",
        "unauthorized",
        "invalid request",
        "authentication",
        "not found",
        "Invalid combination",
        "No data",
    ):
        if reason.lower() in str(exc).lower():
            meta["reason"] = reason
            break
(out / f"ads_{date:%Y%m%d}.json").write_text(json.dumps(meta, indent=2))
print(meta)
sys.exit(int(meta["status"] != "DOWNLOADED"))
