"""Caso documentado sin producto MPLNET. Gil-Díaz et al. (2025), §3.2.3."""

from pathlib import Path
from urllib.parse import urlparse, parse_qs
import numpy as np

POLICY = "CGD 2025: PBL uniforme 0-1.5 km"
DOI = "https://doi.org/10.5194/acp-25-3445-2025"


def validate_absence(data, stamp):
    """Un 401, una descarga corrupta o un fallo de transporte no son NO_DATA."""
    if (
        data.get("state") != "NO_DATA"
        or data.get("stamp") != stamp
        or data.get("level") != "L15"
    ):
        raise ValueError("No se acredita ausencia de MPLNET L1.5 para esta fecha")
    variables = set()
    for entry in data.get("empty", []):
        url = urlparse(entry["url"])
        q = parse_qs(url.query)
        expected = {
            "site": "Barcelona",
            "version": "V3",
            "level": "L15",
            "product": "AER",
            "year": stamp[:4],
            "month": str(int(stamp[4:6])),
            "day": str(int(stamp[6:8])),
        }
        if (
            url.scheme != "https"
            or url.netloc != "mplnet.gsfc.nasa.gov"
            or url.path != "/download"
            or any(q.get(k) != [v] for k, v in expected.items())
            or entry["status"] != 200
            or entry["body"].strip() != "Fail, no files found"
        ):
            raise ValueError("Consulta de disponibilidad MPLNET incorrecta")
        variables.update(q.get("var", []))
    if variables != {"extinction", "extinction,aerosol_top"}:
        raise ValueError("Falta confirmar la ausencia de extinción y de aerosol_top")


def layer_profile(grid, aod):
    # Proyección conservativa sobre las capas del motor. El límite 1,5 km
    # corta la celda [1,2]. La primera celda incluye los 5 m hasta el suelo.
    grid = np.asarray(grid, dtype=float)
    if not (
        np.all(np.diff(grid) > 0)
        and grid[0] > 0
        and grid[-1] >= 1.5
        and 0 < aod < np.inf
    ):
        raise ValueError("Malla o AOD no válida para la PBL")
    weights = np.diff(np.clip(np.r_[0.0, grid[1:], grid[-1]], 0.0, 1.5)) / 1.5
    return np.column_stack(
        [weights, weights * aod, np.where(weights > 0, aod / 1500.0, 0.0)]
    )


def uniform_profile(root, date, sw, absence, aeronet_file):
    from prop_rad_aer_artdeco import aeronet_spectrum_artdeco

    validate_absence(absence, date.strftime("%Y%m%d%H"))
    spec, meta = aeronet_spectrum_artdeco(
        root,
        date,
        aeronet_file=aeronet_file,
        return_metadata=True,
        require_scattering=sw,
    )
    aod = float(spec[1, np.flatnonzero(np.isclose(spec[0], 0.55))[0]])
    profile = layer_profile(
        np.loadtxt(Path(root) / "resources/z_p_ARTDECO_SW.txt"), aod
    )
    meta.update(
        profile_policy=POLICY,
        profile_fallback=POLICY,
        source_method=DOI,
        mplnet_absence=absence,
        top_km=1.5,
        aod550=aod,
    )
    return profile, spec if sw else None, meta
