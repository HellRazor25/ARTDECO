import os
import shutil


"""
    Crea los archivos main.py, kdis.py y disort.py para la simulación ARTDECO en los dominios SW y LW.

"""
def main_kdis_disort_artdeco(path, min_wvl, max_wvl, date, bool_cld, bool_aer, bool_sw, bool_lw):

    # Determinar el tipo de escena atmosférica
    if bool_cld and bool_aer:
        str_type = "GAC"
    elif bool_cld and not bool_aer:
        str_type = "CLD"
    elif not bool_cld and bool_aer:
        str_type = "AER"
    else:
        str_type = "GAS"

    # Ruta de la plantilla main.py
    main_template_path = os.path.join(path, "INPUTS", "templates","main.py")
    with open(main_template_path, "r") as f:
        tmp = f.readlines()

    # Función para actualizar la plantilla según el dominio (SW o LW)
    def update_main_template(tmp_lines, domain):
        # En MATLAB se modifica la línea 7 (1-indexed) -> índice 6 en Python:
        tmp_lines[6] = "With_particles = True\n" if (bool_cld or bool_aer) else "With_particles = False\n"
        # Línea 39 (índice 38): Prefix_of_input_files
        tmp_lines[38] = 'Prefix_of_input_files = "' + f'{str_type}/{domain}/{domain}_{date.strftime("%Y%m%d%H")}"\n'
        # Línea 51 (índice 50): Output_directory
        tmp_lines[50] = 'Output_directory = "' + f'{str_type}/{domain}/{domain}_{date.strftime("%Y%m%d%H")}"\n'
        return tmp_lines

    # Procesar dominio SW si bool_sw es True
    if bool_sw:
        sw_dir = os.path.join(path,"INPUTS",str_type, "SW", "SW_" + date.strftime("%Y%m%d%H"), "config")
        os.makedirs(sw_dir, exist_ok=True)
        
        # Copiar disort.py en el directorio SW
        dir_origin = os.path.join(path, "INPUTS","templates")
        shutil.copy(os.path.join(dir_origin, "disort.py"), os.path.join(sw_dir, "disort.py"))
        
        # Actualizar la plantilla para SW y escribir el archivo main.py
        tmp_sw = update_main_template(tmp.copy(), "SW")
        sw_main_path = os.path.join(sw_dir, "main.py")
        with open(sw_main_path, "w") as f:
            f.writelines(tmp_sw)

    # Procesar dominio LW si bool_lw es True
    if bool_lw:
        lw_dir = os.path.join(path,"INPUTS",str_type, "LW", "LW_" + date.strftime("%Y%m%d%H"), "config")
        os.makedirs(lw_dir, exist_ok=True)
        
        # Copiar disort.py en el directorio LW
        dir_origin = os.path.join(path, "INPUTS","templates")
        shutil.copy(os.path.join(dir_origin, "disort.py"), os.path.join(lw_dir, "disort.py"))
        
        # Actualizar la plantilla para LW y escribir el archivo main.py
        tmp_lw = update_main_template(tmp.copy(), "LW")
        lw_main_path = os.path.join(lw_dir, "main.py")
        with open(lw_main_path, "w") as f:
            f.writelines(tmp_lw)

    # Modificación del archivo kdis.py
    kdis_template_path = os.path.join(path, "INPUTS", "templates","kdis.py")
    with open(kdis_template_path, "r") as f:
        tmp_kdis = f.readlines()

    # Seleccionar el modelo de k-distribution según el dominio (SW o LW)
    k_dis_model = '"gamesw_1"' if bool_sw else '"gamelw_1"'

    print("Este es el kdismodel: ",k_dis_model)

    # Actualización de la plantilla kdis.py:
    # Línea 10 (índice 9): K_distribution_parameterization
    tmp_kdis[9] = "K_distribution_parameterization = " + k_dis_model + "\n"
    # Línea 30 (índice 29): Wavelength_start
    tmp_kdis[29] = "Wavelength_start = " + f"{min_wvl:.3f}" + "\n"
    # Línea 31 (índice 30): Wavelength_end
    tmp_kdis[30] = "Wavelength_end = " + f"{max_wvl:.3f}" + "\n"

    # Determinar el directorio donde escribir kdis.py:
    # Se utiliza el directorio SW si bool_sw es True; de lo contrario, se usa LW
    if bool_sw:
        kdis_dir = sw_dir
    elif bool_lw:
        kdis_dir = lw_dir
    else:
        kdis_dir = os.path.join(path,"INPUTS",str_type)
    
    kdis_path = os.path.join(path,"INPUTS",kdis_dir, "kdis.py")
    print("Este es el directorio", kdis_dir)
    print("Este es el directorio", kdis_path)
    with open(kdis_path, "w") as f:
        f.writelines(tmp_kdis)
