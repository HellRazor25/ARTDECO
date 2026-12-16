#!/usr/bin/env python3
"""Audit a six-case ARTDECO report and extract presentation-ready metrics."""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
import os
from pathlib import Path
import re


EXPECTED = (
    "ARTDECO_Integrated_flux.dat", "ARTDECO_Incoming_radiation_flux.dat",
    "ARTDECO_Kdis_bands_flux.dat", "ARTDECO_Net_radiative_heating_rate.dat",
    "ARTDECO_Warming_rate.dat",
)


def host_path(value):
    value = str(value)
    if os.name == "nt" and re.match(r"^/mnt/[a-z]/", value):
        return Path(value[5].upper() + ":/" + value[7:])
    return Path(value)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path, columns):
    result = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        tokens = line.partition("#")[0].split()
        if len(tokens) != columns:
            continue
        try:
            values = [float(token.replace("D", "E").replace("d", "e")) for token in tokens]
        except ValueError:
            continue
        if not all(map(math.isfinite, values)):
            raise ValueError(f"Valores no finitos en {path}")
        result.append(values)
    if not result:
        raise ValueError(f"Sin filas numéricas de {columns} columnas en {path}")
    return result


def all_numeric_values(path):
    count = 0
    for line_number, line in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
        tokens = line.partition("#")[0].split()
        if not tokens:
            continue
        try:
            numbers = [float(token.replace("D", "E").replace("d", "e")) for token in tokens]
        except ValueError as exc:
            raise ValueError(f"Texto no numérico en {path}:{line_number}") from exc
        if not all(map(math.isfinite, numbers)):
            raise ValueError(f"NaN/Inf en {path}:{line_number}")
        count += len(numbers)
    if not count:
        raise ValueError(f"Sin números en {path}")
    return count


def particle_entries(config):
    tree = ast.parse((config / "particles.py").read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(target, ast.Name) and target.id == "Particle_option"
            for target in node.targets
        ):
            return ast.literal_eval(node.value)
    raise ValueError(f"Particle_option ausente: {config}")


def spectral_bands(path):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    starts = [i for i, line in enumerate(lines) if line.strip().lower() == "# wavelength (microns)"]
    bands = []
    for pos, start in enumerate(starts):
        section = lines[start + 1: starts[pos + 1] if pos + 1 < len(starts) else len(lines)]
        wavelength = next(float(line.strip()) for line in section if line.strip() and not line.lstrip().startswith("#"))
        values = []
        for line in section:
            tokens = line.partition("#")[0].split()
            if len(tokens) == 5:
                try:
                    values.append([float(token.replace("D", "E")) for token in tokens])
                except ValueError:
                    pass
        if len(values) != 31:
            raise ValueError(f"Banda {wavelength} µm sin 31 alturas: {path}")
        bands.append({"wavelength_um": wavelength,
                      "toa_down_w_m2": values[0][2], "toa_up_w_m2": values[0][3],
                      "surface_down_w_m2": values[-1][2], "surface_up_w_m2": values[-1][3]})
    if not bands:
        raise ValueError(f"Sin bandas espectrales: {path}")
    return bands


def optical_hashes(config, suffix):
    return {path.name: digest(path) for path in sorted(config.glob(suffix))}


def extract_case(entry):
    case = {"scene": entry["scene"], "band": entry["band"], "status": entry["status"]}
    if entry["status"] != "success":
        case["error"] = entry.get("error")
        return case
    if len(entry.get("run_archives", [])) != 1:
        raise ValueError(f"Se esperaba un archivo de intento para {entry['scene']} {entry['band']}")
    archive = host_path(entry["run_archives"][0])
    config = archive / "config"
    log = (archive / "log/logfile.txt").read_text(encoding="utf-8", errors="replace")
    if "Exit ARTDECO OK" not in log or re.search(r"\bERROR\b|\bFATAL\b|\bNaN\b|Fortran runtime error", log, re.I):
        raise ValueError(f"Log de ARTDECO no válido: {archive}")
    case.update(archive=str(archive), config=str(config), exit_artdeco_ok=True,
                warnings=len(re.findall(r"\bWARNING\b", log, re.I)),
                large_temperature_step_warning="CHEKIN--vertical temperature step" in log)
    case["files"] = {}
    for name in EXPECTED:
        path = archive / name
        if not path.is_file():
            raise FileNotFoundError(path)
        case["files"][name] = {"sha256": digest(path), "finite_numbers": all_numeric_values(path)}
    flux = rows(archive / EXPECTED[0], 5)
    heat = rows(archive / EXPECTED[3], 3)
    warm = rows(archive / EXPECTED[4], 3)
    if len(flux) != 31 or len(heat) != 30 or len(warm) != 30:
        raise ValueError(f"Malla vertical inesperada en {archive}")
    if any(flux[i][0] <= flux[i + 1][0] for i in range(len(flux) - 1)):
        raise ValueError(f"Alturas de flujo no decrecientes en {archive}")
    if any(row[2] < 0 or row[3] < 0 for row in flux):
        raise ValueError(f"Flujos radiativos negativos en {archive}")
    top, surface = flux[0], flux[-1]
    net_top = top[2] - top[3]
    net_surface = surface[2] - surface[3]
    absorbed = net_top - net_surface
    heating_integral = sum((high - low) * 1000 * rate for low, high, rate in heat)
    case["flux"] = {
        "altitude_km": [r[0] for r in flux],
        "pressure_hpa": [r[1] for r in flux],
        "down_w_m2": [r[2] for r in flux],
        "up_w_m2": [r[3] for r in flux],
        "direct_w_m2": [r[4] for r in flux],
        "net_down_w_m2": [r[2] - r[3] for r in flux],
        "toa_down_w_m2": top[2], "toa_up_w_m2": top[3],
        "surface_down_w_m2": surface[2], "surface_up_w_m2": surface[3],
        "toa_net_down_w_m2": net_top, "surface_net_down_w_m2": net_surface,
        "atmospheric_absorption_w_m2": absorbed,
    }
    spectral = spectral_bands(archive / EXPECTED[2])
    case["spectral"] = {
        "bands": spectral,
        "surface_down_sum_w_m2": sum(b["surface_down_w_m2"] for b in spectral),
        "surface_down_tail_gt40_w_m2": sum(b["surface_down_w_m2"] for b in spectral
                                          if b["wavelength_um"] > 40),
        "surface_down_tail_gt40_fraction": (
            sum(b["surface_down_w_m2"] for b in spectral if b["wavelength_um"] > 40)
            / max(sum(b["surface_down_w_m2"] for b in spectral), 1e-300)),
    }
    case["heating"] = {
        "midpoint_km": [(r[0] + r[1]) / 2 for r in heat],
        "net_rate_w_m2_m": [r[2] for r in heat],
        "warming_k_day": [r[2] for r in warm],
        "column_integral_w_m2": heating_integral,
        "closure_residual_w_m2": heating_integral - absorbed,
        "max_abs_warming_k_day": max(abs(r[2]) for r in warm),
    }
    particles = particle_entries(config)
    aerosol = [p for p in particles if p[0] == "aerosol_lw" or "_aer_sw" in p[0]]
    cloud = [p for p in particles if "_cld_" in p[0]]
    case["particles"] = {"aerosol_layers": len(aerosol), "cloud_layers": len(cloud),
                         "aerosol_aod550": sum(float(p[4]) for p in aerosol),
                         "cloud_aod550": sum(float(p[4]) for p in cloud)}
    case["config_hashes"] = {name: digest(config / name)
                             for name in ("main.py", "kdis.py", "disort.py", "atmosphere.py",
                                          "geometrics.py", "surface.py", "particles.py")}
    case["optical_hashes"] = {"cloud": optical_hashes(config, "opt_*_cld_*.dat"),
                              "aerosol_sw": optical_hashes(config, "opt_*_aer_sw.dat"),
                              "aerosol_lw": optical_hashes(config, "opt_aerosol_lw.dat")}
    case["metadata"] = entry["metadata"]
    return case


def compare(cases):
    index = {(case["scene"], case["band"]): case for case in cases}
    checks = {}
    for band in ("SW", "LW"):
        trio = [index[(scene, band)] for scene in ("CLD", "AER", "GAC")]
        for name in ("atmosphere.py", "geometrics.py", "surface.py"):
            checks[f"{band}_{name}_common"] = len({c["config_hashes"][name] for c in trio}) == 1
        checks[f"{band}_cloud_CLD_GAC_same"] = (
            index[("CLD", band)]["optical_hashes"]["cloud"] == index[("GAC", band)]["optical_hashes"]["cloud"])
        key = "aerosol_sw" if band == "SW" else "aerosol_lw"
        checks[f"{band}_aerosol_AER_GAC_same"] = (
            index[("AER", band)]["optical_hashes"][key] == index[("GAC", band)]["optical_hashes"][key])
        for scene in ("AER", "GAC"):
            c = index[(scene, band)]
            observed = c["metadata"]["aerosol"]["aod550"]
            checks[f"{scene}_{band}_aod550_conserved"] = math.isclose(
                c["particles"]["aerosol_aod550"], observed, rel_tol=1e-6, abs_tol=1e-10)
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    report = json.loads(args.report.read_text(encoding="utf-8"))
    cases = [extract_case(entry) for entry in report["cases"]]
    if len(cases) != 6 or any(c["status"] != "success" for c in cases):
        raise ValueError("El análisis requiere seis casos ejecutados con éxito")
    checks = compare(cases)
    result = {"target_utc": report["target_utc"], "report": str(args.report.resolve()),
              "input_files": report["input_files"], "assumptions": report["assumptions"],
              "cases": cases, "comparability": checks,
              "finite_result_files": sum(len(c["files"]) for c in cases)}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"finite_result_files": result["finite_result_files"],
                      "comparability": checks}, ensure_ascii=False, indent=2))
    if not all(checks.values()):
        raise SystemExit(2)


if __name__ == "__main__":
    main()
