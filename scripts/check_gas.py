"""Check two completed daytime GAS runs: python scripts/check_gas.py SW_manifest LW_manifest."""

import ast
import hashlib
import json
import math
from pathlib import Path
import sys


def setting(path, key):
    for node in ast.parse(path.read_text(encoding="utf-8")).body:
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == key for t in node.targets
        ):
            return ast.literal_eval(node.value)
    raise ValueError(f"{path}: missing {key}")


def check_run(path, band):
    run = json.loads(path.read_text(encoding="utf-8"))
    if (run["scene"], run["band"]) != ("GAS", band) or not run["status"].startswith("SUCCESS"):
        raise ValueError(f"{path}: expected completed GAS/{band}")
    if run["requirements"]["cloud"] or run["requirements"]["aerosol"]:
        raise ValueError(f"{band}: unexpected particles")
    cfg = path.parent / "effective_config"
    table = setting(cfg / "kdis.py", "K_distribution_parameterization")
    if table != f"game{band.lower()}_1":
        raise ValueError(f"{band}: wrong absorption table {table}")
    thermal_only = setting(cfg / "disort.py", "Thermal_only")
    if band == "LW" and not setting(cfg / "disort.py", "Thermal_emission"):
        raise ValueError("LW: thermal emission disabled")
    flux = path.parent / "results" / "ARTDECO_Integrated_flux.dat"
    if hashlib.sha256(flux.read_bytes()).hexdigest() != run["results"][flux.name]:
        raise ValueError(f"{band}: archived flux checksum mismatch")
    rows = []
    lines = iter(flux.read_text().splitlines())
    next(line for line in lines if "number of sampled altitudes" in line)
    levels = int(next(lines))
    next(line for line in lines if "FLUX DW" in line)
    for line in lines:
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        row = tuple(float(x.replace("D", "E")) for x in line.split())
        z, pressure, down, up, direct = row
        if not all(map(math.isfinite, row)) or min(down, up, direct) < -1e-6:
            raise ValueError(f"{band}: invalid flux at {z} km")
        if direct > down + 1e-6 or (thermal_only and abs(direct) > 1e-6):
            raise ValueError(f"{band}: invalid direct component at {z} km")
        if rows and not (z < rows[-1][0] and pressure > rows[-1][1]):
            raise ValueError(f"{band}: inconsistent vertical grid")
        rows.append(row)
    if len(rows) != levels or levels < 2 or rows[-1][2] <= 0 or rows[-1][3] <= 0:
        raise ValueError(f"{band}: missing daytime surface flux")
    print(band, run["status"], len(rows), "levels; surface down/up W/m2:", *rows[-1][2:4])
    return run["target_utc"], run["coordinates"], run["solver_sha256"]


if __name__ == "__main__":
    sw, lw = map(Path, sys.argv[1:])
    if check_run(sw, "SW") != check_run(lw, "LW"):
        raise ValueError("Different times, coordinates or solver binaries")
