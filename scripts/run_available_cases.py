#!/usr/bin/env python3
r"""Prepare and run CLD/AER/GAC in SW and LW with explicit local observations.

Example inside the project image (with this repository mounted at /work):
    python3 /work/scripts/run_available_cases.py --app-root /APP \
        --date 2025011612 --mplnet /work/data/MPLNET_CASE.nc4 \
        --aeronet /work/data/Barcelona_AERONET_INVERSION_L15.all

This is a diagnostic calculation with the existing standard atmosphere and a
synthetic ice cloud at 8-10 km whose temperatures follow that atmosphere. Aerosol observations retain their real dates; historical
replay and network downloads are not enabled. Missing aerosol LW optics block
only the affected cases. All attempts have persistent logs and a JSON report.
"""
from __future__ import annotations

import argparse
from contextlib import redirect_stderr, redirect_stdout
from datetime import datetime, timezone
import hashlib
import importlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import sys
import traceback


SCENES = (("CLD", True, False), ("AER", False, True), ("GAC", True, True))
BANDS = {"SW": (0.350, 0.408), "LW": (4.000, 50.000)}
LATITUDE, LONGITUDE = 41.38, 2.11
CLOUD_BASE_KM, CLOUD_TOP_KM = 8.0, 10.0
CLOUD_EXTINCTION_M_INVERSE = 2e-5
MODULE_NAMES = (
    "atmosphere_artdeco", "geometrics_artdeco", "main_kdis_disort_artdeco",
    "mplnet", "particles_artdeco", "prop_rad_aer_artdeco",
    "prop_rad_cirrus_artdeco", "surface_artdeco",
)


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def case_date(value):
    if not re.fullmatch(r"[0-9]{10}", value):
        raise argparse.ArgumentTypeError("--date debe tener formato UTC YYYYMMDDHH")
    try:
        return datetime.strptime(value, "%Y%m%d%H")
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def file_record(path):
    """Record exact bytes without loading a large NetCDF into memory."""
    path = Path(path).resolve()
    result = {"path": str(path), "exists": path.is_file()}
    if result["exists"]:
        digest = hashlib.sha256()
        with path.open("rb") as source:
            for chunk in iter(lambda: source.read(1024 * 1024), b""):
                digest.update(chunk)
        result.update(size_bytes=path.stat().st_size, sha256=digest.hexdigest())
    return result


def file_inventory(directory):
    return [file_record(path) for path in sorted(Path(directory).rglob("*"))
            if path.is_file() and "__pycache__" not in path.parts]


def save_report(report, destination):
    temporary = destination.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(json_safe(report), indent=2, ensure_ascii=False,
                                    allow_nan=False, default=str) + "\n", encoding="utf-8")
    temporary.replace(destination)


def json_safe(value):
    # LW legitimately does not require valid SW albedo. Preserve any invalid
    # unused metadata explicitly rather than writing nonstandard JSON NaN.
    if isinstance(value, float) and not math.isfinite(value):
        return {"non_finite": str(value)}
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    return value


def load_application(app_root):
    sys.path.insert(0, str(app_root))
    modules = {}
    for name in MODULE_NAMES:
        module = importlib.import_module(name)
        if Path(module.__file__).resolve().parent != app_root:
            raise ImportError(f"{name} se importó desde otra aplicación: {module.__file__}")
        modules[name] = module
    return modules


def prepare_case(modules, options, entry):
    """Generate one band, preserving provenance even when LW optics are absent."""
    import numpy as np

    inputs = options.app_root / "INPUTS"
    date, band = options.date, entry["band"]
    cld, aer = entry["cloud"], entry["aerosol"]
    sw, lw = band == "SW", band == "LW"
    minimum, maximum = BANDS[band]
    config = Path(entry["config_dir"])
    config.mkdir(parents=True, exist_ok=True)
    metadata = entry["metadata"]

    aerosol_profile = aerosol_spectrum = aerosol_metadata = None
    if aer:
        local = modules["mplnet"].validate_local_mplnet_file(options.mplnet, date)
        metadata["mplnet_validation"] = {"mode": "explicit_local_file", "file": str(local)}
        aerosol_profile, aerosol_spectrum, aerosol_metadata = modules[
            "prop_rad_aer_artdeco"
        ].prop_rad_aer_artdeco(
            inputs, date, aeronet_file=options.aeronet, mplnet_file=local,
            allow_historical_replay=False, return_metadata=True,
            include_sw_optics=sw,
        )
        metadata["aerosol"] = aerosol_metadata
        metadata["aerosol_profile"] = {
            "shape": list(aerosol_profile.shape),
            "aod550_sum": float(aerosol_profile[:, 1].sum()),
            "spectrum_shape": list(aerosol_spectrum.shape) if sw else None,
        }
    elif sw:
        # Select the same measured inversion as AER/GAC SW; never use the
        # unrelated seasonal/historical surface fallback in this diagnostic.
        _, aerosol_metadata = modules["prop_rad_aer_artdeco"].aeronet_spectrum_artdeco(
            inputs, date, aeronet_file=options.aeronet,
            allow_historical_replay=False, return_metadata=True,
        )

    albedo = None
    if sw:
        albedo = aerosol_metadata.get("surface_albedo_440_675_870_1020")
        if albedo is None:
            raise ValueError("La inversión AERONET seleccionada no contiene albedo superficial SW")
        metadata["surface"] = {
            "policy": "same_measured_AERONET_inversion_as_aerosol_SW",
            "selection": aerosol_metadata,
            "albedo_440_675_870_1020": albedo,
        }
    else:
        metadata["surface"] = {"policy": "existing_NOAA20_selection_or_current_LW_defaults"}

    modules["main_kdis_disort_artdeco"].main_kdis_disort_artdeco(
        inputs, minimum, maximum, date, cld, aer, sw, lw,
    )
    disort_file = config / "disort.py"
    disort_text = disort_file.read_text(encoding="utf-8")
    revised, count = re.subn(r"(?m)^N_stream[ \t]*=[ \t]*\d+[ \t]*$",
                             f"N_stream = {options.streams}", disort_text, count=1)
    if count != 1:
        raise ValueError(f"No se pudo fijar N_stream en {disort_file}")
    disort_file.write_text(revised, encoding="utf-8")
    metadata["atmosphere"] = modules["atmosphere_artdeco"].use_standard_atmosphere(
        inputs, config,
        reason="Diagnóstico explícito: atmósfera estándar existente, sin descargar radiosondeo",
    )
    modules["geometrics_artdeco"].geometrics_artdeco(
        inputs, date, cld, aer, sw, lw, LATITUDE, LONGITUDE,
    )
    metadata["surface"]["created"] = modules["surface_artdeco"].surface_artdeco(
        inputs, minimum, maximum, date, cld, aer, sw, lw, LATITUDE, LONGITUDE,
        aeronet_albedo=albedo,
    )

    cloud_properties = [None] * 4
    if cld:
        heights = np.linspace(0, 20, 100)
        standard, standard_source = modules["atmosphere_artdeco"].read_standard_atmosphere(inputs)
        order = np.argsort(standard[:, 0])
        temperature = np.interp(heights, standard[order, 0], standard[order, 2])
        extinction = np.full_like(heights, CLOUD_EXTINCTION_M_INVERSE)
        ext, asymmetry, ssa, _, _, _ = modules[
            "prop_rad_cirrus_artdeco"
        ].prop_rad_cirrus_artdeco(inputs, (CLOUD_BASE_KM, CLOUD_TOP_KM), heights, temperature, extinction)
        cloud_properties = [(CLOUD_BASE_KM, CLOUD_TOP_KM), ext, asymmetry, ssa]
        metadata["cloud"] = {
            "kind": "AFGL_temperature_synthetic_ice_cloud", "base_km": CLOUD_BASE_KM,
            "top_km": CLOUD_TOP_KM, "temperature_source": str(standard_source),
            "extinction_policy": "uniform_2e-5_m_inverse",
            "sample_height_km": heights.tolist(),
            "sample_temperature_K": temperature.tolist(),
            "sample_extinction_m_inverse": extinction.tolist(),
        }

    modules["particles_artdeco"].particles_artdeco(
        inputs, date, cld, aer, sw, lw, cloud_properties,
        [aerosol_profile, aerosol_spectrum],
        aerosol_lw_file=options.aerosol_lw if aer and lw else None,
    )
    # ARTDECO/DISORT requires at least as many Legendre phase coefficients as
    # angular streams; the shipped template fixes both numbers at ten.
    particles_file = config / "particles.py"
    particles_text = particles_file.read_text(encoding="utf-8")
    revised, count = re.subn(r"(?m)^Number_of_betal[ \t]*=[ \t]*\d+[ \t]*$",
                             f"Number_of_betal = {options.streams}", particles_text, count=1)
    if count != 1:
        raise ValueError(f"No se pudo fijar Number_of_betal en {particles_file}")
    particles_file.write_text(revised, encoding="utf-8")
    provenance = json.dumps(json_safe(metadata), ensure_ascii=False, indent=2, allow_nan=False, default=str)
    with particles_file.open("a", encoding="utf-8") as output:
        output.write("\n# Procedencia y supuestos del diagnóstico local (UTC):\n")
        output.writelines(f"# {line}\n" for line in provenance.splitlines())


def execute_case(options, entry, directory):
    date = options.date.strftime("%Y%m%d%H")
    dates_file = directory / "dates_ARTDECO.txt"
    dates_file.write_text(f"{entry['scene']}\n1\n{date}\n", encoding="utf-8")
    settings = {
        "ARTDECO_APP_ROOT": str(options.app_root),
        "ARTDECO_DATES_FILE": str(dates_file),
        "ARTDECO_SPECS": entry["band"],
        "ARTDECO_MPLNET_FILE": str(options.mplnet),
    }
    os.environ.update(settings)
    entry["execution_environment"] = settings
    # APP_ROOT and DATES_FILE are module globals read at import time.
    executor = importlib.import_module("execute_ARTDECO")
    executor = importlib.reload(executor)
    if Path(executor.__file__).resolve().parent != options.app_root:
        raise ImportError(f"execute_ARTDECO pertenece a otra aplicación: {executor.__file__}")
    return int(executor.main())


def attempt_case(modules, options, entry, directory, report, report_path):
    directory.mkdir()
    config = Path(entry["config_dir"])
    if config.is_dir():
        shutil.copytree(config, directory / "previous_config")
    stdout_path, stderr_path = directory / "preparation.stdout.log", directory / "preparation.stderr.log"
    entry["logs"] = {"preparation_stdout": str(stdout_path), "preparation_stderr": str(stderr_path)}
    entry["status"] = "preparing"
    save_report(report, report_path)
    with stdout_path.open("w", encoding="utf-8") as stdout, stderr_path.open("w", encoding="utf-8") as stderr:
        with redirect_stdout(stdout), redirect_stderr(stderr):
            try:
                prepare_case(modules, options, entry)
                entry["status"] = "prepared"
            except Exception as exc:
                entry["status"] = "blocked" if (
                    isinstance(exc, FileNotFoundError) and "opt_aerosol_lw.dat" in str(exc)
                ) else "preparation_failed"
                entry["error"] = {"type": type(exc).__name__, "message": str(exc)}
                traceback.print_exc()
    if config.is_dir():
        shutil.copytree(config, directory / "prepared_config")
        entry["prepared_files"] = file_inventory(directory / "prepared_config")
    save_report(report, report_path)
    if entry["status"] != "prepared":
        entry["finished_utc"] = utc_now()
        return

    band, scene, date = entry["band"], entry["scene"], options.date.strftime("%Y%m%d%H")
    archives = options.app_root / "OUTPUTS" / scene / band / "runs" / f"{band}_{date}"
    previous = set(archives.iterdir()) if archives.is_dir() else set()
    stdout_path, stderr_path = directory / "execution.stdout.log", directory / "execution.stderr.log"
    entry["logs"].update(execution_stdout=str(stdout_path), execution_stderr=str(stderr_path))
    entry["status"] = "running"
    save_report(report, report_path)
    with stdout_path.open("w", encoding="utf-8") as stdout, stderr_path.open("w", encoding="utf-8") as stderr:
        with redirect_stdout(stdout), redirect_stderr(stderr):
            try:
                entry["returncode"] = execute_case(options, entry, directory)
                entry["status"] = "success" if entry["returncode"] == 0 else "execution_failed"
            except Exception as exc:
                entry["status"] = "execution_failed"
                entry["error"] = {"type": type(exc).__name__, "message": str(exc)}
                traceback.print_exc()
    new_archives = sorted(path for path in set(archives.iterdir()) - previous
                          if not path.name.startswith("previous_")) if archives.is_dir() else []
    entry["run_archives"] = [str(path) for path in new_archives]
    entry["output_files"] = [record for archive in new_archives for record in file_inventory(archive)]
    entry["result_files"] = [record for record in entry["output_files"]
                             if Path(record["path"]).name.startswith("ARTDECO_")
                             and Path(record["path"]).suffix == ".dat"]
    entry["finished_utc"] = utc_now()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--app-root", type=Path, default=Path(__file__).resolve().parents[1] / "APP")
    parser.add_argument("--date", required=True, type=case_date, help="Fecha/hora UTC YYYYMMDDHH")
    parser.add_argument("--mplnet", required=True, type=Path, help="NetCDF local explícito de Barcelona")
    parser.add_argument("--aeronet", required=True, type=Path, help="Inversión AERONET local explícita")
    parser.add_argument("--aerosol-lw", type=Path,
                        help="Tabla óptica de aerosol LW explícita (por defecto INPUTS/resources/opt_aerosol_lw.dat)")
    parser.add_argument("--streams", type=int, default=10,
                        help="Número par de streams DISORT; por defecto 10")
    options = parser.parse_args(argv)
    if options.streams < 2 or options.streams > 32 or options.streams % 2:
        parser.error("--streams debe ser par entre 2 y 32")
    for name in ("app_root", "mplnet", "aeronet"):
        setattr(options, name, getattr(options, name).resolve())
    options.aerosol_lw = (options.aerosol_lw or options.app_root / "INPUTS/resources/opt_aerosol_lw.dat").resolve()
    date = options.date.strftime("%Y%m%d%H")
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    directory = options.app_root / "OUTPUTS" / "validation" / date / run_id
    directory.mkdir(parents=True)
    report_path = directory / "report.json"
    report = {
        "schema_version": 1, "started_utc": utc_now(), "target_utc": options.date.isoformat(),
        "app_root": str(options.app_root), "report": str(report_path),
        "input_files": {"mplnet": file_record(options.mplnet), "aeronet": file_record(options.aeronet),
                        "aerosol_lw": file_record(options.aerosol_lw)},
        "assumptions": {"standard_atmosphere": "afgl_us62", "cloud": "AFGL_temperature_synthetic_ice_cloud_8_10_km",
                        "historical_replay": False, "network_downloads": False,
                        "latitude": LATITUDE, "longitude": LONGITUDE,
                        "bands_um": BANDS, "streams": options.streams},
        "cases": [],
    }
    save_report(report, report_path)
    print(f"Informe persistente: {report_path}", flush=True)
    initialization_log = directory / "initialization.stderr.log"
    try:
        os.environ["ARTDECO_APP_ROOT"] = str(options.app_root)
        with initialization_log.open("w", encoding="utf-8") as stderr, redirect_stderr(stderr):
            modules = load_application(options.app_root)
        report["application_files"] = [file_record(options.app_root / f"{name}.py")
                                       for name in (*MODULE_NAMES, "execute_ARTDECO", "radiosoun")]
        report["application_files"].append(file_record(Path(__file__)))
        report["templates"] = file_inventory(options.app_root / "INPUTS/templates")
        resources = ("lambda_ARTDECO_SW.txt", "lambda_ARTDECO_LW.txt", "z_p_ARTDECO_SW.txt",
                     "z_p_ARTDECO_LW.txt", "lambda_Baran.txt", "sca_coef_Baran.txt",
                     "abs_coef_Baran.txt", "asym_coef_Baran.txt", "NOAA20.nc",
                     "opt_aerosol_lw.dat")
        report["resources"] = [file_record(options.app_root / "INPUTS/resources" / name) for name in resources]
        report["resources"].append(file_record(options.app_root / "ARTDECO-1.2.0/lib/atm/reference/atm_afgl_us62.dat"))
        report["application_files"].append(file_record(options.app_root / "ARTDECO-1.2.0/Artdeco.py"))
        report["application_files"].append(file_record(options.app_root / "ARTDECO-1.2.0/src/artdeco"))
        save_report(report, report_path)
    except Exception as exc:
        with initialization_log.open("a", encoding="utf-8") as stderr:
            traceback.print_exc(file=stderr)
        report["initialization_error"] = {"type": type(exc).__name__, "message": str(exc)}
        report["finished_utc"] = utc_now()
        save_report(report, report_path)
        print(f"Error de inicialización: {exc}", file=sys.stderr)
        return 1

    for scene, cloud, aerosol in SCENES:
        for band in BANDS:
            entry = {"scene": scene, "band": band, "cloud": cloud, "aerosol": aerosol,
                     "started_utc": utc_now(), "metadata": {},
                     "config_dir": str(options.app_root / "INPUTS" / scene / band / f"{band}_{date}" / "config")}
            report["cases"].append(entry)
            print(f"Preparando y ejecutando {scene} {band} {date}…", flush=True)
            attempt_case(modules, options, entry, directory / f"{scene}_{band}", report, report_path)
            save_report(report, report_path)
            print(f"{scene} {band}: {entry['status']}", flush=True)

    report["finished_utc"] = utc_now()
    statuses = ("success", "blocked", "preparation_failed", "execution_failed")
    report["summary"] = {status: sum(case["status"] == status for case in report["cases"]) for status in statuses}
    save_report(report, report_path)
    print(json.dumps(report["summary"], ensure_ascii=False), flush=True)
    return 0 if report["summary"]["success"] == 6 else 1


if __name__ == "__main__":
    sys.exit(main())
