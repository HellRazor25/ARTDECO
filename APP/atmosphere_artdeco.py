import os
import numpy as np
import datetime
from datetime import timedelta
import glob
import pandas as pd
from netCDF4 import Dataset
from scipy.interpolate import interp1d
from radiosoun import radiosoun


def atmosphere_artdeco(path, date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place):
    """
    Genera atmosphere.py (config) y los ficheros atm_<YYYYMMDDHH>_<sw|lw>_ppmv.dat para ARTDECO.

       Crea los archivos atmosféricos para ARTDECO (SW y LW) a partir de insumos y perfiles termodinámicos.
    
    Parámetros:
      - path (str): Ruta base donde se encuentran los archivos de entrada y se generarán los archivos.
      - date (datetime.datetime): Fecha y hora de la simulación.
      - bool_cld (bool): Indica si la escena atmosférica tiene nubes.
      - bool_aer (bool): Indica si la escena atmosférica tiene aerosoles.
      - bool_sw (bool): Indica si se crea el archivo para simulación SW.
      - bool_lw (bool): Indica si se crea el archivo para simulación LW.
      - lat_place (float): Latitud del lugar de la simulación.
      - lon_place (float): Longitud del lugar de la simulación.
    
    Se mantiene la misma estructura de directorios que en MATLAB y se realizan los siguientes pasos:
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
    # 1) Determinar tipo escena
    if bool_cld and bool_aer:
        str_type = "GAC"
    elif bool_cld and not bool_aer:
        str_type = "CLD"
    elif (not bool_cld) and bool_aer:
        str_type = "AER"
    else:
        str_type = "GAS"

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
        nc = Dataset(o3_file_path, "r")
        lon = nc.variables["longitude"][:]
        lat = nc.variables["latitude"][:]
        level = nc.variables["level"][:]
        aux_hr = nc.variables["time"][:]
        base_time = datetime.datetime(1900, 1, 1)

        time_vals = np.array([base_time + timedelta(hours=float(hr)) for hr in aux_hr])

        ind_lon = np.argmin(np.abs(lon - lon_place))
        ind_lat = np.argmin(np.abs(lat - lat_place))

        time_match = [
            i for i, t in enumerate(time_vals)
            if (t.year == date.year and t.month == date.month and t.day == date.day and t.hour == date.hour)
        ]
        if time_match:
            ind_time = time_match[0]
            data_o3 = nc.variables["go3"][ind_lon, ind_lat, :, ind_time]
            data_o3 = data_o3 * 28.97 / 48  # tu conversión
            bool_o3 = True
        nc.close()

    # 6) Perfil estándar (us67)
    thermo_files = glob.glob(os.path.join(path, "resources", "thermo_profil_us67*"))
    if not thermo_files:
        raise FileNotFoundError("No se encontró thermo_profil_us67* en resources (necesario para fix_profile).")

    df_us67 = pd.read_csv(
        thermo_files[0],
        delimiter="\t",
        skiprows=1,
        header=None,
        names=["z", "p", "T", "h2o", "o3"]
    )
    data_us62 = df_us67[["z", "p", "T", "h2o", "o3"]].to_numpy()

    # 7) Radiosondeo (RS)
    path_rs = os.path.join(path, "resources", "Radiosoundings")
    data_rs = reading_rs(date, path_rs)
    data_rs[:, 0] = data_rs[:, 0] - data_rs[0, 0]  # altitud base = 0

    # 8) Si hay O3, construir alturas de CAMS en km con tu lógica
    if bool_o3:
        z_cams = []
        # altos: 7 primeros niveles usando perfil estándar
        for l in level[:7]:
            idx = np.argmin(np.abs(data_us62[:, 1] - l))
            z_cams.append(data_us62[idx, 0])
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

    # 9) Perfil DH (ppmv-ish según tu fórmula)
    es = 6.108 * np.exp(17.269 * (data_rs[:, 2] - 273.15) / ((data_rs[:, 2] - 273.15) + 237.19))
    ep = (data_rs[:, 3] / 100.0) * es
    w = 621.5 * ep / (data_rs[:, 1] - ep)
    dh = w * 1e-3 * 18 / 28.97
    dh[dh < 0] = np.nan

    # 10) Interpolación nearest
    def interpolate_profile(z_target, x, y):
        interp_func = interp1d(x, y, kind="nearest", fill_value="extrapolate")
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
            o3_sw = interpolate_profile(z_artdeco_sw, data_us62[:, 0], data_us62[:, 4])
        profil_thermo_sw = np.column_stack((z_artdeco_sw, p_sw, T_sw, dh_sw, o3_sw))

    if bool_lw:
        p_lw = interpolate_profile(z_artdeco_lw, rs_z, rs_p)
        T_lw = interpolate_profile(z_artdeco_lw, rs_z, rs_T)
        dh_lw = interpolate_profile(z_artdeco_lw, rs_z, rs_dh)
        if bool_o3:
            o3_lw = interpolate_profile(z_artdeco_lw, z_cams_unique, data_o3_unique)
        else:
            o3_lw = interpolate_profile(z_artdeco_lw, data_us62[:, 0], data_us62[:, 4])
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

        # Presiones duplicadas -> micro-ajuste
        # (mantengo tu idea pero evitando O(n^2) exagerado)
        # orden por altitud, y si hay duplicados consecutivos, ajusta un poco
        for i in range(1, len(profile)):
            if np.isclose(profile[i, 1], profile[i - 1, 1]):
                profile[i, 1] += 0.01

        return profile

    if bool_sw:
        profil_thermo_sw = fix_profile(profil_thermo_sw, data_us62)
        profil_thermo_sw = profil_thermo_sw[np.argsort(-profil_thermo_sw[:, 0])]  # desc alt

    if bool_lw:
        profil_thermo_lw = fix_profile(profil_thermo_lw, data_us62)
        profil_thermo_lw = profil_thermo_lw[np.argsort(-profil_thermo_lw[:, 0])]

    # 12) Header + escritura de atm_..._ppmv.dat (FIX salto de línea + columnas)
    header_file = os.path.join(path, "resources", "atm_X_ppmv.dat")
    with open(header_file, "r", encoding="utf-8", errors="ignore") as f:
        header_lines = f.readlines()

    # FIX 1: garantizar \n en cada línea
    header_lines = [ln if ln.endswith("\n") else ln + "\n" for ln in header_lines]

    # FIX 2: asegurar línea de columnas correcta
    col_line = "# HGT [km] PRE [mb] TEM [K] H2O [ppmv] O3 [ppmv]\n"
    replaced = False
    for i, ln in enumerate(header_lines):
        if ("HGT" in ln) and ("O3" in ln) and ("ppmv" in ln):
            header_lines[i] = col_line
            replaced = True
            break
    if not replaced:
        header_lines.append(col_line)

    def write_atm_file(out_path: str, profile: np.ndarray):
        # Copia del header para poder ajustar el número de niveles sin ensuciar el original
        h = header_lines.copy()

        # FIX 3: set correcto de "number of sampled altitude"
        # Tu template parece usar la línea 4 (índice 3). Mantenemos eso, pero sin hardcode.
        if len(h) >= 4:
            h[3] = f"{len(profile)}\n"
        else:
            while len(h) < 3:
                h.append("\n")
            h.append(f"{len(profile)}\n")

        with open(out_path, "w", encoding="utf-8") as f:
            f.writelines(h)
            for row in profile:
                # FIX 4: separar por espacios, no tabs, y siempre \n
                f.write(" ".join(f"{val:1.8e}" for val in row) + "\n")

    if bool_sw:
        sw_output_path = os.path.join(
            path, str_type, "SW", f"SW_{date.strftime('%Y%m%d%H')}", "config",
            f"atm_{date.strftime('%Y%m%d%H')}_sw_ppmv.dat"
        )
        write_atm_file(sw_output_path, profil_thermo_sw)

    if bool_lw:
        lw_output_path = os.path.join(
            path, str_type, "LW", f"LW_{date.strftime('%Y%m%d%H')}", "config",
            f"atm_{date.strftime('%Y%m%d%H')}_lw_ppmv.dat"
        )
        write_atm_file(lw_output_path, profil_thermo_lw)


# --- Funciones auxiliares (tal cual tu lógica, sin tocar) ---

def reading_rs(date, path):
    month_str, day_str, hour_str, adjusted_date = ConvertDate2String(date)
    year_str = str(adjusted_date.year)
    pattern = os.path.join(path, f"DORSBCNT0001_{hour_str}{year_str}{month_str}{day_str}*")

    print("--------------------")
    print("Este es date que se envía: ", date)
    print("Este es el path que se envía: ", path)
    print("Este es el month que se envía: ", month_str)
    print("Este es el year_str que se envía: ", year_str)
    print("Este es el pattern que se envía: ", pattern)
    print("--------------------")

    rs_files = radiosoun(date)

    # Si radiosoun devuelve lista de ficheros, pd.read_csv acepta lista? normalmente no.
    # Mantengo tu firma, pero hago robusto si devuelve lista:
    if isinstance(rs_files, (list, tuple)):
        if len(rs_files) == 0:
            raise FileNotFoundError("radiosoun(date) no devolvió archivos.")
        rs_file = rs_files[0]
    else:
        rs_file = rs_files

    df_rs = pd.read_csv(rs_file, delimiter="\t", skiprows=1, header=None)
    data_rs = df_rs.iloc[:, [1, 2, 3, 4]].to_numpy()
    data_rs[:, 2] = data_rs[:, 2] + 273.15
    return data_rs


def ConvertDate2String(date):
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
