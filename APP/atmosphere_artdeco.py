import os
import numpy as np
from datetime import timedelta
import glob
import re
import warnings
from pathlib import Path
import pandas as pd
from netCDF4 import Dataset
from scipy.interpolate import interp1d
from radiosoun import radiosoun, sounding_name


STANDARD_PROFILE = "thermo_profil_us67.txt"


def read_standard_atmosphere(path):
    """Perfil CGD de Cristina: convertir las fracciones molares a ppmv una sola vez."""
    source = Path(path) / "resources" / STANDARD_PROFILE
    data = np.loadtxt(source, skiprows=1, ndmin=2)
    if (data.shape[1] != 5 or len(data) < 2 or not np.isfinite(data).all()
            or np.any(np.diff(data[:, 0]) >= 0) or np.any(np.diff(data[:, 1]) <= 0)
            or np.any(data[:, 1:3] <= 0) or np.any(data[:, 3:] < 0)
            or np.any(data[:, 3:] >= 1)):
        raise ValueError(f"Perfil estándar CGD inválido: {source}")
    data[:, 3:] *= 1e6
    return data, source


def write_atm_file(path, out_path, profile):
    if (not np.all(np.isfinite(profile)) or np.any(profile[:, 1:3] <= 0)
            or np.any(profile[:, 3:5] < 0) or np.any(profile[:, 3:5] >= 1e6)):
        raise ValueError("Perfil atmosférico no finito o fuera de rango en presión, K o gases ppmv.")
    header = (Path(path) / "resources/atm_X_ppmv.dat").read_text(encoding="utf-8").splitlines()
    header[3] = str(len(profile))
    header[9] = "# HGT [km] PRE [mb] TEM [K] H2O [ppmv] O3 [ppmv]"
    np.savetxt(out_path, profile, fmt="%.8e", header="\n".join(header[:10]), comments="")


def use_standard_atmosphere(path, config_dir, reason="No hay un perfil atmosférico fechado válido"):
    """Sin sondeo, conservar los niveles originales del recurso CGD."""
    data, source = read_standard_atmosphere(path)
    band, stamp = Path(config_dir).parent.name.split("_")
    profile = f"{stamp}_{band.lower()}_ppmv"
    destination = Path(config_dir) / "atmosphere.py"
    template = destination if destination.is_file() else Path(path) / "templates/atmosphere.py"
    text = template.read_text(encoding="utf-8")
    values = {
        "Atmospheric_profile": repr(profile),
        "Atmosphere_in_ppmv": "True",
    }
    for key, value in values.items():
        text, count = re.subn(rf"^{key}\s*=.*$", f"{key} = {value}", text, flags=re.MULTILINE)
        if count != 1:
            raise ValueError(f"La plantilla debe declarar una vez {key}: {template}")
    # Los comentarios viajan con la copia de config a OUTPUTS/logs. El motivo
    # se limita a una línea para conservar un módulo Python válido.
    clean_reason = " ".join(str(reason).split())
    text += (f"\n# Sin radiosondeo válido: {clean_reason}\n"
             f"# Se utiliza la atmósfera estándar existente: {source.name}\n")
    destination.parent.mkdir(parents=True, exist_ok=True)
    write_atm_file(path, destination.parent / f"atm_{profile}.dat", data)
    destination.write_text(text, encoding="utf-8")
    return {"source": str(source), "kind": "standard", "reason": clean_reason,
            "atmospheric_profile": profile, "in_ppmv": True, "ozone": source.name}


def cgd_pressures(pressure):
    adjusted = np.asarray(pressure, dtype=float).copy()
    for value in np.unique(adjusted):
        indices = np.flatnonzero(pressure == value)
        if indices.size > 1:
            adjusted[indices] += .01 * np.arange(indices.size, 0, -1)
    return adjusted


def atmosphere_artdeco(path, date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place):
    """
    Genera atmosphere.py y atm_<fecha>_<sw|lw>_ppmv.dat.

    Si el sondeo local o su descarga
    no existe, falla o no contiene datos válidos, se configura el .dat estándar
    de Cristina (thermo_profil_us67.txt). No se sustituye por un sondeo de otro día.
    Devuelve un diccionario de procedencia: ``kind`` es sounding o standard.

    Parámetros:
      - path (str): Ruta base donde se encuentran los archivos de entrada y se generarán los archivos.
      - date (datetime.datetime): Fecha y hora de la simulación.
      - bool_cld (bool): Indica si la escena atmosférica tiene nubes.
      - bool_aer (bool): Indica si la escena atmosférica tiene aerosoles.
      - bool_sw (bool): Indica si se crea el archivo para simulación SW.
      - bool_lw (bool): Indica si se crea el archivo para simulación LW.
      - lat_place (float): Latitud del lugar de la simulación.
      - lon_place (float): Longitud del lugar de la simulación.
    
    Para un sondeo válido se mantiene la estructura de directorios de MATLAB:
      1. Se determina el tipo de atmósfera a usar según la presencia de nubes y aerosoles.
      2. Se lee y modifica la plantilla de archivo (atmosphere.py) para cada tipo (SW/LW).
      3. Se leen los perfiles verticales (alturas) de los archivos correspondientes.
      4. Se leen los datos de concentración de ozono (si existen) desde un archivo NetCDF.
      5. Se leen el perfil estándar de atmósfera y los datos de radiosondeo (RS) a partir de archivos.
      6. Se calcula el perfil vertical de contenido de vapor (DH en ppmv) y se interpola
         (usando interpolación de vecino más cercano) para los perfiles SW y LW.
      7. Se corrigen valores faltantes y se reordena el perfil en orden descendente de altitud.
      8. Finalmente, se escribe el archivo final de salida con un encabezado modificado.

    FIXES aplicados (respecto a tu versión):
      1) El header SIEMPRE acaba en salto de línea (evita que el primer dato se pegue al final del header).
      2) La línea de columnas se normaliza a:
            # HGT [km] PRE [mb] TEM [K] H2O [ppmv] O3 [ppmv]
      3) El "number of sampled altitude" se rellena con len(perfil) real (no hardcode 31/40).
      4) Las filas numéricas se escriben con espacios (no tabs) y con \n final.
    """
    if not bool_sw and not bool_lw:
        raise ValueError("Selecciona SW, LW o ambas bandas.")
    # 1) Determinar tipo escena
    if bool_cld and bool_aer:
        str_type = "GAC"
    elif bool_cld and not bool_aer:
        str_type = "CLD"
    elif (not bool_cld) and bool_aer:
        str_type = "AER"
    else:
        str_type = "GAS"

    # Se consulta únicamente el sondeo 00/12 UTC correspondiente.
    path_rs = os.path.join(path, "resources", "Radiosoundings")
    try:
        data_rs, sounding = reading_rs(date, path_rs, with_source=True)
    except (OSError, RuntimeError, ValueError, IndexError, pd.errors.ParserError) as exc:
        reason = f"{type(exc).__name__}: {exc}"
        provenance = None
        for enabled, band in ((bool_sw, "SW"), (bool_lw, "LW")):
            if enabled:
                config_dir = Path(path) / str_type / band / f"{band}_{date:%Y%m%d%H}" / "config"
                provenance = use_standard_atmosphere(path, config_dir, reason)
        provenance["requested_date"] = date.isoformat()
        warnings.warn(
            f"Sin radiosondeo válido para {date:%Y-%m-%d %H:00} UTC ({reason}). "
            f"Se utiliza {STANDARD_PROFILE}.",
            RuntimeWarning, stacklevel=2,
        )
        return provenance
    data_rs[:, 0] = data_rs[:, 0] - data_rs[0, 0]  # altitud sobre el suelo, m

    # 2) Leer plantilla atmosphere.py y actualizar Atmospheric_profile
    template_path = os.path.join(path, "templates", "atmosphere.py")
    with open(template_path, "r", encoding="utf-8", errors="ignore") as f:
        template_lines = f.readlines()

    def update_template_line(sim_type: str):
        new_line = f'Atmospheric_profile = "{date.strftime("%Y%m%d%H")}_{sim_type}_ppmv"\n'
        updated_lines = template_lines.copy()
        # Mantengo tu convención: línea 10 (índice 9)
        if len(updated_lines) >= 10:
            updated_lines[9] = new_line
        else:
            # rellena hasta 10 por seguridad
            while len(updated_lines) < 9:
                updated_lines.append("\n")
            updated_lines.append(new_line)
        return updated_lines

    # 3) Crear atmosphere.py en config SW/LW
    if bool_sw:
        dir_sw = os.path.join(path, str_type, "SW", f"SW_{date.strftime('%Y%m%d%H')}", "config")
        os.makedirs(dir_sw, exist_ok=True)
        with open(os.path.join(dir_sw, "atmosphere.py"), "w", encoding="utf-8") as f:
            f.writelines(update_template_line("sw"))

    if bool_lw:
        dir_lw = os.path.join(path, str_type, "LW", f"LW_{date.strftime('%Y%m%d%H')}", "config")
        os.makedirs(dir_lw, exist_ok=True)
        with open(os.path.join(dir_lw, "atmosphere.py"), "w", encoding="utf-8") as f:
            f.writelines(update_template_line("lw"))

    # 4) Niveles verticales (km)
    if bool_sw:
        sw_levels_file = os.path.join(path, "resources", "z_p_ARTDECO_SW.txt")
        z_artdeco_sw = np.loadtxt(sw_levels_file, usecols=0)

    if bool_lw:
        lw_levels_file = os.path.join(path, "resources", "z_p_ARTDECO_LW.txt")
        z_artdeco_lw = np.loadtxt(lw_levels_file, usecols=0)

    # 5) O3 desde NetCDF (CAMS_O3.nc), si existe
    o3_file_path = os.path.join(path, "resources", "CAMS_O3.nc")
    bool_o3 = False
    data_o3_unique = None
    z_cams_unique = None
    level = None

    if os.path.exists(o3_file_path):
        from netCDF4 import num2date
        with Dataset(o3_file_path, "r") as nc:
            time_key = "time" if "time" in nc.variables else "valid_time"
            pressure_key = "level" if "level" in nc.variables else "pressure_level"
            time_var = nc[time_key]
            times = num2date(time_var[:],time_var.units,calendar=getattr(time_var,"calendar","standard"))
            matches = [i for i,t in enumerate(times) if (t.year,t.month,t.day,t.hour,t.minute,t.second)
                       == (date.year,date.month,date.day,date.hour,0,0)]
            if matches:
                var=nc["go3"]
                level=nc[pressure_key][:]
                select={time_key:matches[0],pressure_key:slice(None),
                        "latitude":int(np.argmin(abs(nc["latitude"][:]-lat_place))),
                        "longitude":int(np.argmin(abs(nc["longitude"][:]-lon_place)))}
                if set(var.dimensions)!=set(select) or var.units not in ("kg kg**-1","kg/kg","kg kg-1"):
                    raise ValueError("CAMS: dimensiones o unidades go3 incompatibles")
                data_o3=var[tuple(select[k] for k in var.dimensions)]
                if np.ma.is_masked(data_o3) or not np.isfinite(data_o3).all() or np.any(data_o3<0):
                    raise ValueError("CAMS: perfil go3 incompleto")
                # EAC4 actual ordena de 1000 a 1 hPa; CGD usa los 7 niveles
                # de menor presión primero. Mantener emparejados presión/O3.
                order = np.argsort(level)
                level, data_o3 = level[order], data_o3[order]
                data_o3=data_o3*(28.97/48.0)*1e6
                bool_o3=True

    # 6) Perfil estándar (us67): las columnas de gases del recurso legacy
    # son fracciones molares aunque su encabezado diga ppmv.
    data_std, _ = read_standard_atmosphere(path)

    # 8) Si hay O3, construir alturas de CAMS en km con tu lógica
    if bool_o3:
        z_cams = []
        # altos: 7 primeros niveles usando perfil estándar
        for l in level[:7]:
            idx = np.argmin(np.abs(data_std[:, 1] - l))
            z_cams.append(data_std[idx, 0])
        # bajos: resto usando RS (km)
        for l in level[7:]:
            idx = np.argmin(np.abs(data_rs[:, 1] - l))
            z_cams.append(data_rs[idx, 0] * 1e-3)

        z_cams = np.array(z_cams)

        z_unique = np.unique(z_cams)
        data_o3_agg = []
        for z_val in z_unique:
            indices = np.where(z_cams == z_val)[0]
            data_o3_agg.append(np.nanmean(data_o3[indices]))

        z_cams_unique = z_unique
        data_o3_unique = np.array(data_o3_agg)

    # 9) Vapor de agua en ppmv respecto al aire húmedo: 1e6 * e / p.
    es = 6.108 * np.exp(17.269 * (data_rs[:, 2] - 273.15) / ((data_rs[:, 2] - 273.15) + 237.19))
    ep = (data_rs[:, 3] / 100.0) * es
    dh = 1e6 * ep / data_rs[:, 1]
    dh[(dh < 0) | (dh >= 1e6)] = np.nan

    # 10) Interpolación nearest
    def interpolate_profile(z_target, x, y):
        # interpn(...,'nearest') de MATLAB no prolonga el sondeo por encima
        # del globo. Los NaN activan el relleno estándar de CGD.
        interp_func = interp1d(x, y, kind="nearest-up", bounds_error=False, fill_value=np.nan)
        return interp_func(z_target)

    # para evitar duplicados en x
    rs_alt_km, unique_indices = np.unique(data_rs[:, 0] * 1e-3, return_index=True)
    rs_z = data_rs[unique_indices, 0] * 1e-3
    rs_p = data_rs[unique_indices, 1]
    rs_T = data_rs[unique_indices, 2]
    rs_dh = dh[unique_indices]

    # SW/LW profiles
    profil_thermo_sw = None
    profil_thermo_lw = None

    if bool_sw:
        p_sw = interpolate_profile(z_artdeco_sw, rs_z, rs_p)
        T_sw = interpolate_profile(z_artdeco_sw, rs_z, rs_T)
        dh_sw = interpolate_profile(z_artdeco_sw, rs_z, rs_dh)
        if bool_o3:
            o3_sw = interpolate_profile(z_artdeco_sw, z_cams_unique, data_o3_unique)
        else:
            o3_sw = interpolate_profile(z_artdeco_sw, data_std[:, 0], data_std[:, 4])
        profil_thermo_sw = np.column_stack((z_artdeco_sw, p_sw, T_sw, dh_sw, o3_sw))

    if bool_lw:
        p_lw = interpolate_profile(z_artdeco_lw, rs_z, rs_p)
        T_lw = interpolate_profile(z_artdeco_lw, rs_z, rs_T)
        dh_lw = interpolate_profile(z_artdeco_lw, rs_z, rs_dh)
        if bool_o3:
            o3_lw = interpolate_profile(z_artdeco_lw, z_cams_unique, data_o3_unique)
        else:
            o3_lw = interpolate_profile(z_artdeco_lw, data_std[:, 0], data_std[:, 4])
        profil_thermo_lw = np.column_stack((z_artdeco_lw, p_lw, T_lw, dh_lw, o3_lw))

    # 11) Fix profile (tu lógica, con mínimos ajustes defensivos)
    def fix_profile(profile, data_std):
        # NaN en p/T
        for col in [1, 2]:
            nan_idx = np.where(np.isnan(profile[:, col]))[0]
            if nan_idx.size > 0:
                interp_std = interp1d(data_std[:, 0], data_std[:, col], kind="nearest", fill_value="extrapolate")
                profile[nan_idx, col] = interp_std(profile[nan_idx, 0])

        # DH forward/back fill (col 3)
        for i in range(len(profile)):
            if np.isnan(profile[i, 3]) or profile[i, 3] == 0:
                if i > 0:
                    profile[i, 3] = profile[i - 1, 3]
        for i in range(len(profile) - 1, -1, -1):
            if np.isnan(profile[i, 3]) or profile[i, 3] == 0:
                if i < len(profile) - 1:
                    profile[i, 3] = profile[i + 1, 3]

        # O3 forward/back fill (col 4) si viene de CAMS, si no ya está rellenado
        for i in range(len(profile)):
            if np.isnan(profile[i, 4]) or profile[i, 4] == 0:
                if i > 0:
                    profile[i, 4] = profile[i - 1, 4]
        for i in range(len(profile) - 1, -1, -1):
            if np.isnan(profile[i, 4]) or profile[i, 4] == 0:
                if i < len(profile) - 1:
                    profile[i, 4] = profile[i + 1, 4]

        # CGD, atmosphere_artdeco.m:265–273,317–325. En orden ascendente de z
        # el incremento mayor corresponde a la muestra más baja.
        profile[:,1] = cgd_pressures(profile[:,1])

        return profile

    if bool_sw:
        profil_thermo_sw = fix_profile(profil_thermo_sw, data_std)
        profil_thermo_sw = profil_thermo_sw[np.argsort(-profil_thermo_sw[:, 0])]  # desc alt

    if bool_lw:
        profil_thermo_lw = fix_profile(profil_thermo_lw, data_std)
        profil_thermo_lw = profil_thermo_lw[np.argsort(-profil_thermo_lw[:, 0])]

    if bool_sw:
        sw_output_path = os.path.join(
            path, str_type, "SW", f"SW_{date.strftime('%Y%m%d%H')}", "config",
            f"atm_{date.strftime('%Y%m%d%H')}_sw_ppmv.dat"
        )
        write_atm_file(path, sw_output_path, profil_thermo_sw)

    if bool_lw:
        lw_output_path = os.path.join(
            path, str_type, "LW", f"LW_{date.strftime('%Y%m%d%H')}", "config",
            f"atm_{date.strftime('%Y%m%d%H')}_lw_ppmv.dat"
        )
        write_atm_file(path, lw_output_path, profil_thermo_lw)
    return {"kind": "sounding", "source": sounding, "ozone": o3_file_path if bool_o3 else "thermo_profil_us67.txt", "requested_date": date.isoformat(),
            "in_ppmv": True, "standard_fill": "thermo_profil_us67.txt"}


# --- Sondeo real: la hora elegida es 00/12 UTC, nunca otro día vecino ---

def reading_rs(date, path, *, with_source=False):
    """Lee z(m), presión(mb), T(K), HR(%) del sondeo local o de su descarga.

    Rechaza un archivo vacío, HTML o sin dos alturas válidas. Los errores se
    propagan a atmosphere_artdeco, que aplica la atmósfera estándar opcional.
    Una humedad inválida se marca NaN sin perder una presión/T válida.
    """
    _, _, hour, adjusted = ConvertDate2String(date)
    requested = adjusted.replace(hour=int(hour), minute=0, second=0, microsecond=0)
    files = sorted(Path(path).glob(sounding_name(requested) + "*"))
    rs_file = files[0] if files else radiosoun(requested, download_dir=path)
    data_rs = read_sounding_file(rs_file)
    return (data_rs, str(rs_file)) if with_source else data_rs


def read_sounding_file(rs_file):
    df_rs = pd.read_csv(rs_file, delimiter="\t", skiprows=1, header=None)
    data_rs = df_rs.iloc[:, [1, 2, 3, 4]].to_numpy(dtype=float)
    data_rs[:, 2] = data_rs[:, 2] + 273.15
    # RH faltante no debe eliminar una presión/temperatura válida en altura.
    invalid_rh = ~np.isfinite(data_rs[:, 3]) | (data_rs[:, 3] < 0) | (data_rs[:, 3] > 100)
    data_rs[invalid_rh, 3] = np.nan
    valid = (np.all(np.isfinite(data_rs[:, :3]), axis=1) & (data_rs[:, 1] > 0)
             & (data_rs[:, 2] > 150) & (data_rs[:, 2] < 350))
    data_rs = data_rs[valid]
    data_rs = data_rs[np.argsort(data_rs[:, 0])]
    if len(data_rs) < 2 or not np.any(np.isfinite(data_rs[:, 3])):
        raise ValueError(f"Radiosondeo {rs_file} sin un perfil válido de altura, presión, K y HR.")
    return data_rs


def ConvertDate2String(date):
    """Elige el sondeo operativo 00/12 UTC y resuelve el cambio de día.

    Antes de las 08 UTC se pide 00; entre 08 y 20, 12; después de 20 se pide 00
    del siguiente día. Esta es la regla temporal ya existente en el proyecto.
    """
    adjusted_date = date
    if date.hour < 8:
        hour_str = "00"
    elif 8 <= date.hour <= 20:
        hour_str = "12"
    else:
        adjusted_date = date + timedelta(days=1)
        hour_str = "00"

    day_str = f"{adjusted_date.day:02d}"
    month_str = f"{adjusted_date.month:02d}"
    return month_str, day_str, hour_str, adjusted_date
