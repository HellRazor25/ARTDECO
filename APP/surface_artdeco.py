import os
import glob
import numpy as np
import pandas as pd
from netCDF4 import Dataset
from datetime import datetime, timedelta
import re
import warnings
from pathlib import Path


def surface_artdeco(path, min_wvl, max_wvl, date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place,
                   *, aeronet_albedo=None):
    """
    Genera los archivos de superficie para ARTDECO en SW y/o LW.

    - SW: crea surface.py + surfalb_<case>.dat (albedo espectral, desde AERONET, con dependencia eliminada > 1.02 µm)
    - LW: crea surface.py con Surface_parameters/Surface_nature = cste y valores constantes (albedo = 1 - emisividad)

    FIX SW:
    ARTDECO puede usar working wavelengths SW fuera de [min_wvl, max_wvl] (p.ej. 0.2–4.0).
    Si el surfalb sólo cubre 0.35–0.408, la interpolación falla ("out of range").
    Por eso, en SW extendemos (padding) el fichero para cubrir [0.2, 4.0] con albedo constante
    en los extremos (igual al primer/último valor disponible).
    """

    # -------------------------
    # Helpers
    # -------------------------
    def _set_kv(lines, key, value_literal):
        """Reemplaza 'key = ...' por 'key = {value_literal}' (o lo añade al final si no existe)."""
        pat = re.compile(rf'^(\s*){re.escape(key)}\s*=', re.I)
        for i, ln in enumerate(lines):
            m = pat.match(ln)
            if m:
                indent = m.group(1)
                lines[i] = f'{indent}{key} = {value_literal}\n'
                return
        lines.append(f'{key} = {value_literal}\n')

    def _safe_float(x):
        try:
            v = float(np.asarray(x).squeeze())
            return v if np.isfinite(v) else float("nan")
        except Exception:
            return float("nan")

    def _season_months(dt):
        """Devuelve lista de meses de la estación (DJF/MAM/JJA/SON)."""
        m = dt.month
        if m in (12, 1, 2):   # Winter
            return [12, 1, 2]
        if m in (3, 4, 5):    # Spring
            return [3, 4, 5]
        if m in (6, 7, 8):    # Summer
            return [6, 7, 8]
        return [9, 10, 11]    # Autumn

    def _read_lambda_grid_sw():
        """
        Intenta leer lambda_GAME_SW.txt (o parecido) si existe.
        Si no existe, crea una malla razonable entre min_wvl y max_wvl.
        """
        candidates = []
        candidates += glob.glob(os.path.join(path, "resources", "*lambda*SW*.*"))
        candidates += glob.glob(os.path.join(path, "resources", "*lambda*sw*.*"))

        for f in candidates:
            try:
                arr = np.loadtxt(f)
                if arr.ndim == 1:
                    w = arr
                else:
                    w = arr[:, 0]
                w = w.astype(float)
                w = w[(w >= min_wvl) & (w <= max_wvl)]
                if w.size >= 2:
                    return np.unique(w)
            except Exception:
                pass

        # Fallback: ~200 puntos como en el ejemplo del manual
        n = 208
        if max_wvl <= min_wvl:
            return np.array([min_wvl], dtype=float)
        return np.linspace(min_wvl, max_wvl, n, dtype=float)

    def _write_surfalb_dat(out_file, wvl_um, alb):
        """
        Formato como el ejemplo del manual:
        # ...
        <N>
        # wavelength        albedo
        # (microns)
        <wvl> <alb>
        """
        wvl_um = np.asarray(wvl_um, dtype=float).ravel()
        alb = np.asarray(alb, dtype=float).ravel()
        if wvl_um.size != alb.size:
            raise ValueError("wvl_um y alb deben tener el mismo tamaño")

        with open(out_file, "w", encoding="utf-8") as f:
            f.write("# Surface albedo : AERONET (seasonal mean)\n")
            f.write("# Number of sampled values :\n")
            f.write(f"{wvl_um.size}\n")
            f.write("# wavelength        albedo\n")
            f.write("# (microns)\n")
            for w, a in zip(wvl_um, alb):
                f.write(f"{w:0.7f}   {a:0.7f}\n")

    def _pad_surfalb_sw_range(wvl_um, alb, wmin=0.2, wmax=4.0):
        """
        Extiende el rango del surfalb para evitar 'Working wavelength out of range'.
        - Si faltan puntos por debajo, añade wmin con albedo = primer valor.
        - Si faltan puntos por arriba, añade wmax con albedo = último valor.
        Mantiene orden creciente y elimina duplicados.
        """
        wvl_um = np.asarray(wvl_um, dtype=float).ravel()
        alb = np.asarray(alb, dtype=float).ravel()
        if wvl_um.size == 0:
            return wvl_um, alb

        # Asegura orden creciente
        order = np.argsort(wvl_um)
        wvl_um = wvl_um[order]
        alb = alb[order]

        # Elimina duplicados (conserva el primero)
        uniq_w, idx = np.unique(wvl_um, return_index=True)
        wvl_um = uniq_w
        alb = alb[idx]

        # Padding inferior
        if wvl_um[0] > wmin:
            wvl_um = np.insert(wvl_um, 0, float(wmin))
            alb = np.insert(alb, 0, float(alb[0]))

        # Padding superior
        if wvl_um[-1] < wmax:
            wvl_um = np.append(wvl_um, float(wmax))
            alb = np.append(alb, float(alb[-1]))

        return wvl_um, alb

    # -------------------------
    # Normaliza date
    # -------------------------
    if isinstance(date, str):
        # Acepta "YYYY-mm-dd HH:MM:SS" o "YYYYmmddHH"
        try:
            date = datetime.strptime(date, "%Y-%m-%d %H:%M:%S")
        except Exception:
            date = datetime.strptime(date, "%Y%m%d%H")

    if not isinstance(date, datetime):
        raise TypeError("date debe ser datetime o string compatible")

    # -------------------------
    # 1) Tipo de escena
    # -------------------------
    if bool_cld and bool_aer:
        str_type = "GAC"
    elif bool_cld and not bool_aer:
        str_type = "CLD"
    elif (not bool_cld) and bool_aer:
        str_type = "AER"
    else:
        str_type = "GAS"

    # -------------------------
    # 2) Carga plantilla surface.py
    # -------------------------
    template_path = os.path.join(path, "templates", "surface.py")
    if not os.path.isfile(template_path):
        raise FileNotFoundError(f"No existe plantilla surface.py en: {template_path}")

    with open(template_path, "r", encoding="utf-8") as f:
        template_lines = f.readlines()

    # -------------------------
    # 3) NOAA20 (emisividad + SST) con fallback (NO debe romper SW si falta)
    # -------------------------
    sst = float("nan")
    emiss_sel = float("nan")

    try:
        nc_file = os.path.join(path, "resources", "NOAA20.nc")
        if not os.path.isfile(nc_file):
            raise FileNotFoundError("No se encontró NOAA20.nc")

        with Dataset(nc_file, "r") as nc:
            tp_group = nc.groups["Time_and_Position"]
            lon_noaa = tp_group.variables["instrument_fov_longitude"][:]
            lat_noaa = tp_group.variables["instrument_fov_latitude"][:]

            aux_time = nc.variables["time"][:]
            time_noaa = np.array([datetime(1970, 1, 1) + timedelta(days=float(t)) for t in aux_time])

            toa_group = nc.groups["TOA_and_Surface_Fluxes"]
            emissivity = toa_group.variables["longwave_surface_emissivity"][:]

            ffa_group = nc.groups["Full_Footprint_Area"]
            sst_noaa = ffa_group.variables["surface_skin_temperature"][:]

        # Selección por lat/lon ±0.5°
        mask = (
            (lon_noaa < (lon_place + 0.5)) & (lon_noaa > (lon_place - 0.5)) &
            (lat_noaa < (lat_place + 0.5)) & (lat_noaa > (lat_place - 0.5))
        )

        # Coincidencia día
        time_years = np.array([t.year for t in time_noaa])
        time_months = np.array([t.month for t in time_noaa])
        time_days = np.array([t.day for t in time_noaa])
        mask_day = mask & (time_years == date.year) & (time_months == date.month) & (time_days == date.day)
        indices = np.where(mask_day)[0]

        if indices.size >= 1:
            if indices.size > 1:
                diffs = np.array([abs((time_noaa[i] - date).total_seconds()) for i in indices])
                idx_selected = indices[np.argmin(diffs)]
            else:
                idx_selected = indices[0]
            sst = _safe_float(sst_noaa[idx_selected])
            emiss_sel = _safe_float(emissivity[idx_selected])
        else:
            # Fallback: mismo mes y hora
            time_hours = np.array([t.hour for t in time_noaa])
            mask_alt = mask & (time_months == date.month) & (time_hours == date.hour)
            indices_alt = np.where(mask_alt)[0]
            if indices_alt.size >= 1:
                sst = _safe_float(np.nanmean(sst_noaa[indices_alt]))
                emiss_sel = _safe_float(np.nanmean(emissivity[indices_alt]))

    except Exception:
        # No abortamos: en LW aplicaremos defaults, en SW solo afecta a Surface_temperature si la usas
        sst = float("nan")
        emiss_sel = float("nan")

    # Defaults manual
    SST_DEFAULT = 301.15
    EMISS_DEFAULT = 0.984300  # => albedo 0.015700

    # -------------------------
    # 4) SW: surface.py + surfalb_case.dat
    # -------------------------
    created = {}

    if bool_sw:
        sw_dir = os.path.join(path, str_type, "SW", f"SW_{date:%Y%m%d%H}", "config")
        os.makedirs(sw_dir, exist_ok=True)

        # Case/tag SW (como el ejemplo: "..._sw")
        case_sw = f"{date:%Y%m%d%H}_sw"
        surfalb_base = f"surfalb_{case_sw}"
        surfalb_file = os.path.join(sw_dir, f"{surfalb_base}.dat")

        # --- 4.1) Genera surfalb_*.dat desde AERONET (seasonal mean + interp + constante > 1.02)
        if aeronet_albedo is not None:
            # GAC/AER SW: same actual inversion as the aerosol optical properties.
            alb_vals = np.asarray(aeronet_albedo, dtype=float)
            if alb_vals.shape != (4,) or not np.all(np.isfinite(alb_vals)) or np.any((alb_vals < 0) | (alb_vals > 1)):
                raise ValueError("AERONET: se requieren cuatro albedos finitos entre 0 y 1.")
        else:
            aeronet_files = glob.glob(os.path.join(path, "resources", "*AERONET_INVERSION_L15*"))
            if not aeronet_files:
                raise FileNotFoundError("No se encontró ningún archivo AERONET_INVERSION_L15 en /resources")

            aeronet_file = aeronet_files[0]

            from prop_rad_aer_artdeco import _aeronet_table
            df = _aeronet_table(Path(aeronet_file).read_text(encoding="utf-8-sig"), aeronet_file)
            alb_cols = [f"Surface_Albedo[{nm}m]" for nm in (440, 675, 870, 1020)]
            if not all(name in df for name in alb_cols):
                alb_cols = [f"Surface_Albedo[{nm}nm]" for nm in (440, 675, 870, 1020)]
            if not all(name in df for name in alb_cols):
                raise ValueError("AERONET no contiene los cuatro canales de albedo superficial requeridos en SW.")
            df[alb_cols] = df[alb_cols].apply(pd.to_numeric, errors="coerce")
            df["datetime"] = pd.to_datetime(
                df["Date(dd:mm:yyyy)"].astype(str) + " " + df["Time(hh:mm:ss)"].astype(str),
                format="%d:%m:%Y %H:%M:%S", errors="coerce")
            df["date_col"] = df["datetime"]
            valid = np.all(np.isfinite(df[alb_cols]) & (df[alb_cols] >= 0) & (df[alb_cols] <= 1), axis=1)
            df = df[valid & df["datetime"].notna()].copy()
            if df.empty:
                raise ValueError("AERONET no tiene albedos superficiales finitos entre 0 y 1 para SW.")

            season_months = _season_months(date)
            df_season = df[df["date_col"].dt.month.isin(season_months)].copy()

            if date.month in (1, 2):
                df_season = df_season[
                    (df_season["date_col"].dt.year == date.year) |
                    ((df_season["date_col"].dt.year == date.year - 1) & (df_season["date_col"].dt.month == 12))
                ]
            else:
                df_season = df_season[df_season["date_col"].dt.year == date.year]

            if df_season[alb_cols].dropna(how="all").shape[0] >= 1:
                alb_vals = df_season[alb_cols].astype(float).mean(skipna=True).values
            else:
                df["diff"] = df["datetime"].apply(lambda t: abs((t - date).total_seconds()) if pd.notna(t) else np.inf)
                idx = df["diff"].idxmin()
                alb_vals = df.loc[idx, alb_cols].astype(float).values
                warnings.warn(f"Sin albedo AERONET de la estación del año seleccionada: "
                              f"se usa el registro más cercano, {df.loc[idx, 'datetime']} UTC "
                              "(política existente de superficie).", RuntimeWarning)

        lambda_aeronet = np.array([0.440, 0.675, 0.870, 1.020], dtype=float)

        # Malla espectral de salida (inicialmente en tu min/max)
        wvl_um = _read_lambda_grid_sw()

        alb_interp = np.interp(wvl_um, lambda_aeronet, alb_vals)

        alb_1020 = float(alb_vals[-1]) if np.isfinite(alb_vals[-1]) else float(np.interp(1.020, lambda_aeronet, alb_vals))
        alb_interp = np.where(wvl_um > 1.020, alb_1020, alb_interp)

        # --- FIX: padding SW para cubrir el dominio de trabajo típico (0.2–4.0) ---
        wvl_um, alb_interp = _pad_surfalb_sw_range(wvl_um, alb_interp, wmin=0.2, wmax=4.0)

        _write_surfalb_dat(surfalb_file, wvl_um, alb_interp)
        created["sw_surfalb_dat"] = surfalb_file

        # --- 4.2) Escribe surface.py SW (apunta al surfalb_<case>.dat)
        with open(template_path, "r", encoding="utf-8") as f:
            sw_lines = f.readlines()

        _set_kv(sw_lines, "Surface_type", '"lambert"')
        _set_kv(sw_lines, "Surface_nature", f'"{case_sw}"')
        _set_kv(sw_lines, "Surface_parameters", f'["lambert","{case_sw}"]')

        sst_sw = sst if np.isfinite(sst) else SST_DEFAULT
        _set_kv(sw_lines, "Surface_temperature", f"{sst_sw:.6f}")

        if np.isfinite(emiss_sel):
            _set_kv(sw_lines, "Surface_emissivity", f"{float(emiss_sel):.6f}")

        sw_surface_py = os.path.join(sw_dir, "surface.py")
        with open(sw_surface_py, "w", encoding="utf-8") as f:
            f.writelines(sw_lines)
        created["sw_surface_py"] = sw_surface_py

    # -------------------------
    # 5) LW: surface.py constante (cste), albedo = 1 - emisividad
    # -------------------------
    if bool_lw:
        lw_dir = os.path.join(path, str_type, "LW", f"LW_{date:%Y%m%d%H}", "config")
        os.makedirs(lw_dir, exist_ok=True)

        with open(template_path, "r", encoding="utf-8") as f:
            lw_lines = f.readlines()

        _set_kv(lw_lines, "Surface_type", '"lambert"')
        _set_kv(lw_lines, "Surface_nature", '"cste"')
        _set_kv(lw_lines, "Surface_parameters", '["lambert","cste"]')

        emiss_lw = emiss_sel if np.isfinite(emiss_sel) else EMISS_DEFAULT
        alb_lw = 1.0 - emiss_lw

        _set_kv(lw_lines, "Surface_emissivity", f"{float(emiss_lw):.6f}")
        _set_kv(lw_lines, "Surface_albedo", f"{float(alb_lw):.6f}")

        sst_lw = sst if np.isfinite(sst) else SST_DEFAULT
        _set_kv(lw_lines, "Surface_temperature", f"{float(sst_lw):.6f}")

        lw_surface_py = os.path.join(lw_dir, "surface.py")
        with open(lw_surface_py, "w", encoding="utf-8") as f:
            f.writelines(lw_lines)
        created["lw_surface_py"] = lw_surface_py

    return created
