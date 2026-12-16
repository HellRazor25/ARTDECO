# Optical aerosol inputs: observation dates are checked before any ARTDECO run.
from __future__ import annotations

from datetime import datetime, timedelta, timezone
from io import StringIO
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from netCDF4 import Dataset, num2date

_AERONET_MEMORY_CACHE = {}


def _aeronet_table(text, source):
    """AERONET's explanatory preamble varies between local and API files."""
    lines = text.splitlines()
    header = next((i for i, line in enumerate(lines)
                   if "Date(dd:mm:yyyy)" in line and "Time(hh:mm:ss)" in line), None)
    if header is None:
        raise ValueError(f"AERONET sin cabecera de inversión reconocible: {source}")
    return pd.read_csv(StringIO("\n".join(lines[header:])))


def _download_aeronet_inversion(date, site, max_time_delta):
    """NASA V3/ALM15/ALL, held in memory; no old CSV replaces missing data.

    Official API parameters:
    https://aeronet.gsfc.nasa.gov/print_web_data_help_v3_inv.html
    The date range covers the permitted observation age, then the exact
    timestamp is checked again, so a whole neighbouring day is not accepted.
    """
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry

    first, last = date - max_time_delta, date + max_time_delta
    params = {"site": site, "year": first.year, "month": first.month, "day": first.day,
              "year2": last.year, "month2": last.month, "day2": last.day,
              "product": "ALL", "AVG": 10, "ALM15": 1, "if_no_html": 1}
    cache_key = tuple(sorted(params.items()))
    cached = _AERONET_MEMORY_CACHE.get(cache_key)
    now = datetime.now(timezone.utc)
    if cached and now - cached[0] < timedelta(minutes=15):
        return cached[1].copy(), cached[2]
    with requests.Session() as session:
        retries = Retry(total=2, backoff_factor=0.5,
                        status_forcelist=(429, 500, 502, 503, 504), allowed_methods=("GET",))
        session.mount("https://", HTTPAdapter(max_retries=retries))
        try:
            response = session.get("https://aeronet.gsfc.nasa.gov/cgi-bin/print_web_data_inv_v3",
                                   params=params, timeout=(10, 45))
            response.raise_for_status()
        except requests.RequestException as exc:
            raise RuntimeError(f"No se pudo consultar AERONET para {site}, "
                               f"{date:%Y-%m-%d}. No se usarán datos históricos.") from exc
        table = _aeronet_table(response.text, response.url)
        _AERONET_MEMORY_CACHE[cache_key] = (now, table.copy(), response.url)
        return table, response.url


def _utc_naive(date):
    return date.astimezone(timezone.utc).replace(tzinfo=None) if date.tzinfo else date


def aeronet_spectrum_artdeco(path, date, *, aeronet_file=None,
                            max_time_delta=timedelta(days=1),
                            allow_historical_replay=False,
                            spectral_edge_policy="nearest", return_metadata=False,
                            site="Barcelona", require_scattering=True):
    """AOD/SSA/g from the nearest valid inversion, with an explicit age limit.

    `nearest` holds the measured SSA/g endpoint outside 440–1020 nm; this
    spectral assumption is recorded in metadata and warned about. AOD uses
    piecewise log-log interpolation and its endpoint Angstrom slopes.
    Without an explicit file, stale local observations trigger a NASA
    ALM15 query for the allowed time interval, parsed and cached in memory.
    Historical replay must be explicitly enabled and retains the real date.
    For aerosol LW, ``require_scattering=False`` reads only AOD and returns
    [wavelength, AOD]: missing SSA/g or surface albedo cannot reject that row.
    LW scattering comes from the existing opt_aerosol_lw.dat resource.
    """
    path = Path(path)
    date = _utc_naive(date)
    if not isinstance(max_time_delta, timedelta) or max_time_delta.total_seconds() <= 0:
        raise ValueError("max_time_delta debe ser una duración positiva.")
    wavelength = np.atleast_1d(np.loadtxt(path / "resources/lambda_ARTDECO_SW.txt"))
    if not np.all(np.isfinite(wavelength)) or np.any(wavelength <= 0) or np.any(np.diff(wavelength) <= 0):
        raise ValueError("La malla espectral SW debe ser positiva y creciente.")
    explicit_file = aeronet_file is not None
    files = ([Path(aeronet_file)] if explicit_file else
             sorted((path / "resources").glob("*AERONET_INVERSION_L15*")))
    tables, local_errors = [], []
    for file in files:
        try:
            table = _aeronet_table(file.read_text(encoding="utf-8-sig"), file)
            table["_input_source"] = str(file)
            tables.append(table)
        except (OSError, ValueError) as exc:
            if explicit_file:
                raise
            local_errors.append(str(exc))
    df = pd.concat(tables, ignore_index=True) if tables else pd.DataFrame()
    channels = (440, 675, 870, 1020)
    ssa_names = [f"Single_Scattering_Albedo[{nm}nm]" for nm in channels]
    asy_names = [f"Asymmetry_Factor-Total[{nm}nm]" for nm in channels]
    def observations(table):
        aod_names = [f"AOD_Extinction-Total[{nm}nm]" for nm in channels]
        if not all(c in table for c in aod_names):
            aod_names = [f"AOD_Coincident_Input[{nm}nm]" for nm in channels]
        names = aod_names + (ssa_names + asy_names if require_scattering else [])
        missing = [c for c in names + ["Date(dd:mm:yyyy)", "Time(hh:mm:ss)"] if c not in table]
        if missing:
            if explicit_file:
                raise ValueError(f"Faltan columnas de inversión AERONET: {missing}")
            return None
        dates = pd.to_datetime(table["Date(dd:mm:yyyy)"].astype(str) + " "
                               + table["Time(hh:mm:ss)"].astype(str),
                               format="%d:%m:%Y %H:%M:%S", errors="coerce")
        aod = table[aod_names].apply(pd.to_numeric, errors="coerce").to_numpy(float)
        ssa = asy = None
        valid = (dates.notna().to_numpy() & np.all(np.isfinite(aod), axis=1)
                 & np.all(aod > 0, axis=1))
        if require_scattering:
            ssa, asy = [table[names].apply(pd.to_numeric, errors="coerce").to_numpy(float)
                        for names in (ssa_names, asy_names)]
            valid &= (np.all(np.isfinite(ssa), axis=1) & np.all(np.isfinite(asy), axis=1)
                      & np.all((ssa >= 0) & (ssa <= 1), axis=1)
                      & np.all(np.abs(asy) < 1, axis=1))
        if "AERONET_Site" in table:
            valid &= table["AERONET_Site"].astype(str).str.strip().eq(site).to_numpy()
        albedo_names = [f"Surface_Albedo[{nm}m]" for nm in channels]
        if not all(c in table for c in albedo_names):
            albedo_names = [f"Surface_Albedo[{nm}nm]" for nm in channels]
        if require_scattering and all(c in table for c in albedo_names):
            albedo = table[albedo_names].apply(pd.to_numeric, errors="coerce").to_numpy(float)
            valid &= np.all(np.isfinite(albedo) & (albedo >= 0) & (albedo <= 1), axis=1)
        ages = np.abs((dates - pd.Timestamp(date)).dt.total_seconds().to_numpy())
        return dates, aod, ssa, asy, valid, ages, aod_names

    parsed = observations(df)
    needs_current_data = (parsed is None or not np.any(parsed[4]) or
                          not np.any(parsed[4] & (parsed[5] <= max_time_delta.total_seconds())))
    if not explicit_file and needs_current_data and not allow_historical_replay:
        df, query_url = _download_aeronet_inversion(date, site, max_time_delta)
        df["_input_source"] = query_url
        parsed = observations(df)
    if parsed is None:
        required = "AOD/SSA/g" if require_scattering else "AOD"
        raise ValueError(f"No hay inversión AERONET disponible con las columnas {required} necesarias.")
    dates, aod, ssa, asy, valid, age_seconds, aod_names = parsed
    if not np.any(valid):
        required = "AOD/SSA/g" if require_scattering else "AOD"
        raise ValueError(f"No hay inversión AERONET de {site} con {required} válidos "
                         f"en los cuatro canales para {date:%Y-%m-%d}.")
    idx = int(np.flatnonzero(valid)[np.argmin(age_seconds[valid])])
    measured = dates.iloc[idx].to_pydatetime()
    historical = age_seconds[idx] > max_time_delta.total_seconds()
    if historical and not allow_historical_replay:
        raise ValueError(f"AERONET más cercano: {measured.isoformat()} UTC; separación "
                         f"{age_seconds[idx] / 86400:.2f} días, superior al máximo permitido. "
                         "Se requieren datos del caso o allow_historical_replay=True para diagnóstico.")
    if historical:
        warnings.warn(f"REPLAY HISTÓRICO: AERONET de {measured.isoformat()} UTC para "
                      f"{date.isoformat()} UTC; no es una observación del caso.", RuntimeWarning)
    lam = np.asarray(channels, float) / 1000
    outside = (wavelength < lam[0]) | (wavelength > lam[-1])
    if spectral_edge_policy not in ("nearest", "error"):
        raise ValueError("spectral_edge_policy debe ser 'nearest' o 'error'.")
    if require_scattering and np.any(outside) and spectral_edge_policy == "error":
        raise ValueError("SSA/g fuera del rango medido 0.44–1.02 µm: se requiere política explícita.")
    if require_scattering and np.any(outside):
        warnings.warn("Supuesto espectral: SSA/g constantes en los extremos fuera de "
                      "0.44–1.02 µm; no son medidas adicionales.", RuntimeWarning)
    x, xp, yp = np.log(wavelength), np.log(lam), np.log(aod[idx])
    log_aod = np.interp(x, xp, yp)
    for mask, i, j in ((wavelength < lam[0], 0, 1), (wavelength > lam[-1], -1, -2)):
        log_aod[mask] = yp[i] + (x[mask] - xp[i]) * (yp[j] - yp[i]) / (xp[j] - xp[i])
    spectrum = np.vstack((wavelength, np.exp(log_aod)))
    if require_scattering:
        spectrum = np.vstack((spectrum, np.interp(wavelength, lam, ssa[idx]),
                              np.interp(wavelength, lam, asy[idx])))
    metadata = {"aeronet_file": str(df.iloc[idx]["_input_source"]),
                "aeronet_site": site, "aeronet_inversion_level": "ALM15",
                "aeronet_local_read_errors": local_errors,
                "aeronet_measured_utc": measured.isoformat(),
                "target_utc": date.isoformat(), "age_days": age_seconds[idx] / 86400,
                "historical_replay": bool(historical), "aod_columns": aod_names,
                "spectral_edge_policy": spectral_edge_policy,
                "sw_scattering_required": bool(require_scattering),
                "ssa_g_extrapolated_um": wavelength[outside].tolist() if require_scattering else []}
    albedo_names = [f"Surface_Albedo[{nm}m]" for nm in channels]
    if not all(c in df for c in albedo_names):
        albedo_names = [f"Surface_Albedo[{nm}nm]" for nm in channels]
    metadata["surface_albedo_440_675_870_1020"] = (
        df.iloc[idx][albedo_names].astype(float).tolist()
        if all(c in df for c in albedo_names) else None)
    return (spectrum, metadata) if return_metadata else spectrum


def _read_mplnet_extinction(file_path):
    """Read altitude/time coordinates and the actual extinction variable."""
    with Dataset(file_path) as nc:
        missing = [name for name in ("extinction", "altitude", "time") if name not in nc.variables]
        if missing:
            raise ValueError(f"MPLNET {file_path}: faltan variables {missing}; descarga var='extinction'.")
        ext_var = nc.variables["extinction"]
        alt_var = nc.variables["altitude"]
        time_var = nc.variables["time"]
        ext = np.ma.filled(ext_var[:], np.nan).astype(float)
        ext_dimensions = list(ext_var.dimensions)
        # Operational MPLNET AER has a singleton wavelength axis: (1, time, altitude).
        if ext.ndim == 3 and ext.shape[0] == 1:
            ext = ext[0]
            ext_dimensions = ext_dimensions[1:]
        altitude = np.ma.filled(alt_var[:], np.nan).astype(float)
        units = getattr(time_var, "units", "")
        time_values = np.ma.asarray(time_var[:])
        if (time_values.ndim != 1 or time_values.size == 0
                or np.any(np.ma.getmaskarray(time_values))
                or not np.all(np.isfinite(np.ma.filled(time_values, np.nan)))):
            raise ValueError("MPLNET requiere tiempos CF finitos y sin muestras enmascaradas.")
        try:
            decoded = num2date(time_values, units=units,
                               calendar=getattr(time_var, "calendar", "standard"),
                               only_use_cftime_datetimes=False)
            dates = np.array([datetime(v.year, v.month, v.day, v.hour, v.minute, v.second)
                              for v in np.ravel(decoded)], dtype="datetime64[us]")
        except (ValueError, OverflowError) as exc:
            raise ValueError(f"MPLNET time units no reconocidas: {units!r}") from exc
        if ext.ndim != 2 or np.any(np.isnat(dates)):
            raise ValueError("MPLNET requiere una matriz extinción(altura,tiempo) y tiempos finitos.")
        # MPLNET commonly stores (time, altitude); use dimensions rather than a guessed transpose.
        time_dimension = time_var.dimensions[0]
        if time_dimension in ext_dimensions:
            time_axis = ext_dimensions.index(time_dimension)
        elif ext.shape[0] == dates.size and ext.shape[1] != dates.size:
            time_axis = 0
        elif ext.shape[1] == dates.size and ext.shape[0] != dates.size:
            time_axis = 1
        else:
            raise ValueError("No se puede determinar la dimensión temporal de extinction.")
        ext = np.moveaxis(ext, time_axis, 1)
        if altitude.ndim == 2:
            if time_dimension in alt_var.dimensions:
                altitude = np.nanmedian(altitude, axis=alt_var.dimensions.index(time_dimension))
            else:
                altitude = np.nanmedian(altitude, axis=0 if altitude.shape[0] == dates.size else 1)
        altitude = np.ravel(altitude)
        if altitude.size != ext.shape[0] or ext.shape[1] != dates.size:
            raise ValueError("Coordenadas MPLNET no coinciden con extinction.")
        altitude_units = str(getattr(alt_var, "units", "")).strip().lower().replace(" ", "")
        extinction_units = str(getattr(ext_var, "units", "")).strip().lower().replace(" ", "")
        if altitude_units in ("m", "meter", "meters", "metre", "metres"):
            altitude = altitude / 1000
        elif altitude_units not in ("km", "kilometer", "kilometers", "kilometre", "kilometres"):
            raise ValueError(f"Unidades de altura MPLNET no reconocidas: {altitude_units!r}")
        if extinction_units in ("km^-1", "km-1", "1/km", "km**-1", "km^{-1}"):
            ext = ext / 1000
        elif extinction_units not in ("m^-1", "m-1", "1/m", "m**-1", "m^{-1}"):
            raise ValueError(f"Unidades de extinction MPLNET no reconocidas: {extinction_units!r}")
        # Height AGL; retain the file's actual lowest range bin, do not turn it into altitude zero.
        if "surface_altitude" in nc.variables:
            station_var = nc.variables["surface_altitude"]
            station_height = float(np.nanmedian(np.ma.filled(station_var[:], np.nan)))
            station_units = str(getattr(station_var, "units", "km")).strip().lower()
            if station_units in ("m", "meters", "meter"):
                station_height /= 1000
            elif station_units not in ("km", "kilometers", "kilometer"):
                raise ValueError(f"Unidades de surface_altitude no reconocidas: {station_units!r}")
            if not np.isfinite(station_height):
                raise ValueError("MPLNET surface_altitude no es finito.")
            altitude = altitude - station_height
        elif "above sea level" in str(getattr(alt_var, "long_name", "")).lower():
            raise ValueError("Altitud MPLNET ASL sin surface_altitude para convertir a AGL.")
    order = np.argsort(altitude)
    altitude, ext = altitude[order], ext[order]
    if np.any(~np.isfinite(altitude)) or np.any(np.diff(altitude) <= 0):
        raise ValueError("Alturas MPLNET inválidas o no estrictamente crecientes.")
    return altitude, dates, ext


def prop_rad_aer_artdeco(path, date, *, aeronet_file=None, mplnet_file=None,
                        max_time_delta=timedelta(days=1), allow_historical_replay=False,
                        spectral_edge_policy="nearest", return_metadata=False,
                        site="Barcelona", include_sw_optics=True):
    """Preserves the original two-array return; explicit local files avoid network.

    There is no `prove` fallback. The MPLNET extinction shape determines the
    vertical weights, normalized to the measured AERONET AOD550. No diagnostic
    historical data are used unless allow_historical_replay is explicitly True.
    Operational MPLNET observations must belong to the requested UTC day,
    including when the downloaded archive also contains the previous day.
    ``include_sw_optics=False`` prepares an LW-only aerosol profile: AERONET
    supplies AOD550, without requiring SSA/g or calculating an SW scattering
    spectrum. The returned tuple is (profile, None), plus metadata if requested.
    particles_artdeco then uses the preexisting opt_aerosol_lw.dat for LW optics.
    """
    path, date = Path(path), _utc_naive(date)
    spectrum, metadata = aeronet_spectrum_artdeco(
        path, date, aeronet_file=aeronet_file, max_time_delta=max_time_delta,
        allow_historical_replay=allow_historical_replay,
        spectral_edge_policy=spectral_edge_policy, return_metadata=True, site=site,
        require_scattering=include_sw_optics)
    if mplnet_file is None:
        from mplnet import download_mplnet_range
        candidates = download_mplnet_range(date, site=site, var="extinction",
                                          download_dir=path / "resources/MPLNET")
        candidates = [Path(p) for p in candidates if Path(p).suffix.lower() in (".nc", ".nc4", ".cdf")]
        if not candidates:
            raise FileNotFoundError("La descarga MPLNET no contiene ningún netCDF de extinction.")
    else:
        candidates = [Path(mplnet_file)]
    selected = None
    target_day = np.datetime64(date.date(), "D")
    for candidate in candidates:
        altitude, dates, extinction = _read_mplnet_extinction(candidate)
        if not allow_historical_replay:
            day_mask = dates.astype("datetime64[D]") == target_day
            if not np.any(day_mask):
                continue
            dates, extinction = dates[day_mask], extinction[:, day_mask]
        age = np.abs(dates - np.datetime64(date)).astype("timedelta64[us]").astype(float) / 1e6
        nearest = float(np.min(age))
        if selected is None or nearest < selected[0]:
            selected = nearest, candidate, altitude, dates, extinction, age
    if selected is None:
        raise ValueError(f"MPLNET no contiene tiempos CF del día UTC solicitado {date:%Y-%m-%d}; "
                         "no se usará el día anterior.")
    nearest, file_path, altitude, dates, extinction, age = selected
    if nearest > max_time_delta.total_seconds() and not allow_historical_replay:
        raise ValueError("El netCDF MPLNET no contiene datos próximos a la fecha solicitada.")
    nearest_idx = int(np.argmin(age))
    center = dates[nearest_idx]
    historical_mplnet = (nearest > max_time_delta.total_seconds()
                         or center.astype("datetime64[D]") != target_day)
    if historical_mplnet:
        warnings.warn(f"REPLAY HISTÓRICO: MPLNET {file_path} no corresponde a la fecha del caso.", RuntimeWarning)
    time_mask = np.abs(dates - center) <= np.timedelta64(30, "m")
    if not allow_historical_replay:
        time_mask &= dates.astype("datetime64[D]") == target_day
    values = extinction[:, time_mask]
    values = np.where(np.isfinite(values) & (values > 0), values, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mean_ext = np.nanmean(values, axis=1)
    ok = np.isfinite(mean_ext) & (altitude >= 0)
    if not np.any(ok):
        raise ValueError("MPLNET no tiene extinción positiva utilizable en ±30 minutos.")
    lower = np.atleast_1d(np.loadtxt(path / "resources/z_p_ARTDECO_SW.txt"))
    upper = np.r_[lower[1:], lower[-1]]
    if not np.all(np.isfinite(lower)) or lower[0] <= 0 or np.any(np.diff(lower) <= 0):
        raise ValueError("Malla vertical SW inválida.")
    ext_profile = np.zeros(upper.size)
    for j, (lo, hi) in enumerate(zip(lower, upper)):
        if hi <= lo:
            continue
        in_layer = ok & (altitude >= lo) & (altitude < hi)
        if np.any(in_layer):
            ext_profile[j] = float(np.mean(mean_ext[in_layer]))
        elif hi <= altitude[ok][0]:
            ext_profile[j] = float(mean_ext[ok][0])  # explicit near-surface constant assumption
    optical_depth = ext_profile * (upper - lower) * 1000
    if optical_depth.sum() <= 0:
        raise ValueError("No hay extinción MPLNET dentro de la malla SW.")
    weights = optical_depth / optical_depth.sum()
    idx550 = np.flatnonzero(np.isclose(spectrum[0], 0.55))
    if idx550.size != 1:
        raise ValueError("La malla espectral SW debe incluir 0.55 µm.")
    aod550 = float(spectrum[1, idx550[0]])
    layer_aod = weights * aod550
    layer_ext = np.divide(layer_aod, (upper - lower) * 1000,
                          out=np.zeros_like(layer_aod), where=upper > lower)
    profile = np.column_stack((weights, layer_aod, layer_ext))
    metadata.update({"mplnet_file": str(file_path), "mplnet_center_utc": str(center),
                     "mplnet_age_days": nearest / 86400, "mplnet_variable": "extinction",
                     "mplnet_historical_replay": bool(historical_mplnet),
                     "profile_policy": "MPLNET-positive-extinction-weights normalized to AERONET-AOD550",
                     "near_surface_policy": "hold first positive observed bin below minimum lidar height",
                     "vertical_domain_agl_km": [float(lower[0]), float(lower[-1])],
                     "aod550": aod550})
    output_spectrum = spectrum if include_sw_optics else None
    return (profile, output_spectrum, metadata) if return_metadata else (profile, output_spectrum)
