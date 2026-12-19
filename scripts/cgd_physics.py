"""Audit the five GAME tables using the Technical User Guide pp. 54–55.

No flux is clipped, sign-corrected or overwritten. The printed resolution of
ARTDECO tables (F18.9) is propagated through sums and finite differences.
"""

import ast
from datetime import datetime
from functools import lru_cache
import hashlib
import math
import os
from pathlib import Path
import re
import sys
import numpy as np

APP = Path(os.getenv("ARTDECO_APP_ROOT", Path(__file__).resolve().parents[1] / "APP"))
sys.path.insert(0, str(APP))
from geometrics_artdeco import sza_computation

HALF = 0.5e-9
RANGES = {"SW": [0.2, 4.0], "LW": [4.0, 50.0]}
REQUIRED = (
    "atmosphere",
    "disort",
    "geometrics",
    "kdis",
    "main",
    "particles",
    "surface",
)
FATAL = re.compile(
    r"failed to converge|not converged|no convergence|convergence failure|did not converge|non[- ]?convergence|fatal error|fortran runtime error|\bNaN\b|\bERROR\b",
    re.I,
)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def literal(file, key):
    for node in ast.parse(file.read_text(encoding="utf-8-sig")).body:
        if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", None) == key:
            return ast.literal_eval(node.value)
    raise ValueError(f"{key} ausente en {file.name}")


@lru_cache(maxsize=2)
def definition(band):
    p = APP / f"ARTDECO-1.2.0/lib/kdis/kdis_game{band.lower()}_1_def.dat"
    data = p.read_text().split("min, max wavelengths (microns)")[1].split("####")[0]
    a = np.loadtxt(data.splitlines())
    require(
        len(a) == (2375 if band == "SW" else 115)
        and [a[0, 2], a[-1, 3]] == RANGES[band]
        and np.array_equal(a[1:, 2], a[:-1, 3])
        and np.all((a[:, 2] < a[:, 1]) & (a[:, 1] < a[:, 3])),
        "Malla GAME incompleta",
    )
    return a, sha(p)


def emitted_bands(T, bounds):
    # DISORT PLKAVG: integrate Planck with the constants in od_disort.f.
    # Integrate in x=hc/(lambda kT) with Gauss-Legendre on each GAME interval.
    x, w = np.polynomial.legendre.leggauss(12)
    start, end = 14387.86 / (T * bounds[:, 3]), 14387.86 / (T * bounds[:, 2])
    u = (start[:, None] + end[:, None] + (end - start)[:, None] * x) * 0.5
    with np.errstate(over="ignore"):
        return (
            5.67032e-8
            * T**4
            * 15
            / math.pi**4
            * (end - start)
            * 0.5
            * ((u**3 / np.expm1(u)) @ w)
        )


def check_flux(flux, nbands):
    z, p, down, up, beam = flux.T
    require(
        np.all(np.diff(z) < 0)
        and np.all(np.diff(p) > 0)
        and np.all(p > 0)
        and z[-1] >= 0,
        "malla vertical",
    )
    # The downward flux and direct beam are integrated independently. At TOA
    # their difference can be a few last-place units from accumulated roundoff.
    tolerance = (nbands + 1) * 2 * HALF
    require(
        np.min(flux[:, 2:]) >= 0 and np.min(down - beam) >= -tolerance and down[0] > 0,
        "flujo negativo",
    )
    require(abs(down[0] - beam[0]) <= tolerance, "difusa TOA")
    require(np.all(np.diff(beam) <= tolerance), "haz directo crece al bajar")
    return down - up


def check_log(log):
    require("Exit ARTDECO OK" in log, "sin terminación confirmada")
    bad = FATAL.search(log)
    require(not bad, "error del solver o convergencia: " + (bad[0] if bad else ""))


def verify_files(root, hashes):
    for name, value in hashes.items():
        p = root / name
        require(p.is_file() and sha(p) == value, f"Integridad: {name}")


def check_dat(m):
    """Audit the conditional inventory independently of the original preflight."""
    stamp = datetime.fromisoformat(m["target_utc"].rstrip("Z")).strftime("%Y%m%d%H")
    band = m["band"].lower()
    files = m["inputs"]
    require(all(f"{key}.py" in files for key in REQUIRED), "configuración sin firma")
    if band == "sw":
        require(f"surfalb_{stamp}_sw.dat" in files, "albedo SW ausente")
    if m["sources"]["atmosphere"]["kind"] == "sounding" or m["sources"]["atmosphere"].get("in_ppmv"):
        require(f"atm_{stamp}_{band}_ppmv.dat" in files, "perfil fechado ausente")
    if m["scene"] in ("CLD", "GAC"):
        require(
            any(re.fullmatch(rf"opt_{stamp}_\d+_cld_{band}\.dat", f) for f in files),
            "óptica de nube ausente",
        )
    if m["scene"] in ("AER", "GAC"):
        if band == "sw":
            require(
                any(re.fullmatch(rf"opt_{stamp}_\d+_aer_sw\.dat", f) for f in files),
                "óptica SW de aerosol ausente",
            )
        else:
            require("opt_aerosol_lw.dat" in files, "referencia LW de aerosol ausente")


def audit(folder, m, *, source_inputs=None):
    r = folder / "results"
    src = m["sources"]
    inputs = folder / "inputs"
    cfg = inputs / src["case"] / "config"
    require(
        m["status"].startswith("SUCCESS") and m["runtime_checked"],
        "no hay éxito de motor",
    )
    require(
        all((cfg / f"{key}.py").is_file() for key in REQUIRED),
        "configuración incompleta",
    )
    require(
        m["coordinates"] == [41.38, 2.11] and folder.name == m["id"], "estación o UUID"
    )
    check_dat(m)
    verify_files(cfg, m["inputs"])
    verify_files(r, m["results"])
    # A --replay run copies only the configuration; audit its own output
    # and check the raw observations against the original UUID separately.
    observations = source_inputs or inputs
    verify_files(observations / "resources", src["resources"])
    verify_files(observations / "templates", src["templates"])
    for item in src["files"].values():
        verify_files(observations, {item["path"]: item["sha256"]})
    log = (folder / "logfile.txt").read_text(errors="replace")
    check_log(log)
    require(
        sha(folder / "logfile.txt") == sha(r / "log/logfile.txt"),
        "log del motor distinto",
    )
    band = m["band"]
    start, end = RANGES[band]
    grid, grid_hash = definition(band)
    require(m["parameters"]["range_um"] == [start, end], "rango solicitado no cubierto")
    angle = m["parameters"]["solar_angle"][0]
    date = datetime.fromisoformat(m["target_utc"].rstrip("Z"))
    require(
        abs(sza_computation(date, *m["coordinates"]) - angle) <= 0.00050001,
        "SZA incoherente",
    )

    def table(name, n, columns, units):
        file = f"ARTDECO_{name}.dat"
        require(file in m["results"], f"sin hash {file}")
        lines = (r / file).read_text().splitlines()
        header = " ".join(" ".join(lines[:16]).lower().split())
        require(columns in header and units in header, f"cabecera o unidades: {name}")
        rows = []
        for l in lines:
            if l.startswith("#") or not l.strip():
                continue
            v = l.split()
            if len(v) == n:
                rows.append(v)
            elif len(v) != 1 and not (
                name == "Incoming_radiation_flux" and len(v) == 6
            ):
                raise ValueError(f"ancho de tabla {file}")
        a = np.array(rows, dtype=float)
        require(a.size and np.isfinite(a).all(), f"vacíos o no finitos: {file}")
        return a, lines

    flux, lines = table("Integrated_flux", 5, "flux dw flux up flux dir", "w.m-2")
    require(
        float(lines[8]) == angle and int(lines[6]) == len(flux),
        "SZA o niveles de flujo",
    )
    net = check_flux(flux, len(grid))
    z, p, d, u, b = flux.T
    heat, _ = table("Net_radiative_heating_rate", 3, "net rad. heat. rate", "w m-2 m-1")
    warm, _ = table("Warming_rate", 3, "warming rate", "k / day")
    for a in (heat, warm):
        require(
            np.array_equal(a[:, 0], z[1:]) and np.array_equal(a[:, 1], z[:-1]),
            "límites de capa",
        )
    dz = -np.diff(z) * 1000
    err = heat[:, 2] * dz + np.diff(net)
    require(np.all(abs(err) <= HALF * (dz + 4) + 1e-11), "divergencia por capa")
    standard = src["atmosphere"]["kind"] == "standard" and not src["atmosphere"].get("in_ppmv")
    atm_path = (
        observations / src["files"]["profile"]["path"]
        if standard
        else next(cfg.glob("atm_*ppmv.dat"))
    )
    atm = np.loadtxt(atm_path, skiprows=10)
    require(
        np.allclose(atm[:, :2], flux[:, :2], rtol=0, atol=HALF + 1e-12),
        "presión o altura difiere del input",
    )
    # artdeco_inout.f90:4886-4894; constants of the shipped 1.2.0.
    density = atm[:, 3] if standard else atm[:, 1] * 1e-4 / (atm[:, 2] * 1.3806488e-23)
    rho = (density[1:] + density[:-1]) * 0.5 * 28.97 * 1.660538921e-24 * 1e6
    factor = 86400 / (rho * 1.012)
    warm_error = abs(-np.diff(net) / dz * factor - warm[:, 2])
    require(
        np.all(warm_error <= HALF * (1 + 4 * factor / dz) + 1e-10),
        "calentamiento incompatible con el flujo neto",
    )
    spectral, lines = table("Kdis_bands_flux", 5, "flux dw flux up flux dir", "w.m-2")
    bands = spectral.reshape(len(grid), len(z), 5)
    wavelengths = np.array(
        [
            float(lines[i + 1])
            for i, l in enumerate(lines)
            if l.startswith("# Wavelength (")
        ]
    )
    angles = np.array(
        [
            float(lines[i + 1])
            for i, l in enumerate(lines)
            if l.startswith("# Solar zenithal angle")
        ]
    )
    solar, incoming_lines = table(
        "Incoming_radiation_flux", 2, "lambda (microns)", "w m-2"
    )
    require(
        np.array_equal(wavelengths, grid[:, 1])
        and np.array_equal(solar[:, 0], wavelengths)
        and len(angles) == len(grid)
        and np.all(angles == angle),
        "centros o ángulos GAME",
    )
    require(np.all(bands[:, :, :2] == flux[:, :2]), "niveles por banda")
    require(
        np.min(solar[:, 1]) >= 0 and np.min(bands[:, :, 2:]) >= 0,
        "flujo espectral negativo",
    )
    delta = abs(bands[:, :, 2:].sum(axis=0) - flux[:, 2:]).max()
    require(delta <= (len(grid) + 1) * HALF + 1e-10, f"suma espectral {delta}")
    require(
        float(incoming_lines[-1].split()[1]) == 1.0, "varsol no unitario en modo angle"
    )
    toa_error = d[0] - solar[:, 1].sum() * math.cos(math.radians(angle))
    require(
        abs(toa_error) <= (len(grid) + 1) * HALF + 1e-10,
        "TOA no equivale a F0 cos(SZA)",
    )
    noaa = src["surface"]["NOAA20"]
    T = literal(cfg / "surface.py", "Surface_temperature")
    require(abs(T - noaa["temperature_K"]) <= 0.51e-6, "temperatura superficial")
    if band == "SW":
        data = np.loadtxt(next(cfg.glob("surfalb_*.dat")), skiprows=5)
        albedo = np.interp(wavelengths, *data.T)
    else:
        albedo = literal(cfg / "surface.py", "Surface_albedo")
        require(
            abs(albedo + noaa["emissivity"] - 1) < 0.51e-6, "emisividad y reflexión LW"
        )
    reflection = float(np.sum(bands[:, -1, 2] * albedo))
    emission = float(np.sum(emitted_bands(T, grid) * (1 - albedo)))
    boa_error = u[-1] - reflection - emission
    # PLKAVG is specified to six significant digits in od_disort.f.
    # Include the rounding of the outgoing flux and each reflected band.
    require(
        abs(boa_error) <= 5e-6 * emission + (len(grid) + 1) * HALF,
        "balance superficial por banda",
    )
    require(
        -len(grid) * HALF <= u[-1] - reflection <= 5.670374419e-8 * T**4,
        "emisión superficial imposible",
    )

    def level(i):
        return dict(
            z_km=z[i], down=d[i], up=u[i], direct=b[i], diffuse=d[i] - b[i], net=net[i]
        )

    return dict(
        TOA=level(0),
        BOA=level(-1),
        absorption_Wm2=net[0] - net[-1],
        heating_integral_Wm2=heat[:, 2] @ dz,
        heating_error_Wm2=abs(err).max(),
        warming_K_day=[warm[:, 2].min(), warm[:, 2].max()],
        warming_error_K_day=warm_error.max(),
        bands=len(grid),
        centers_um=[wavelengths[0], wavelengths[-1]],
        range_um=[start, end],
        grid_sha256=grid_hash,
        spectral_error_Wm2=delta,
        solar_error_Wm2=toa_error,
        reflected_Wm2=reflection,
        planck_Wm2=emission,
        surface_error_Wm2=boa_error,
        temperature_K=T,
        warnings={
            k: log.count(k)
            for k in (
                "CHEKIN--vertical temperature",
                "set_gasabs)    WARNING",
                "if betal(1,nbetal) = 0",
                "TOO MANY WARNING",
                "We renormalize it",
            )
        },
    )
