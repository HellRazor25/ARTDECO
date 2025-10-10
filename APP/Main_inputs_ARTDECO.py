import os
import numpy as np  # Asegurarse de importar numpy, ya que se usa en el código
import tkinter as tk
from datetime import datetime, timedelta
from tkinter import ttk
from tkcalendar import Calendar
from PIL import Image, ImageTk 
from datetime import date

# Importar los módulos propios (asegúrate de que estas rutas o el paquete estén correctamente configurados)
from atmosphere_artdeco import atmosphere_artdeco
from main_kdis_disort_artdeco import main_kdis_disort_artdeco
from surface_artdeco import surface_artdeco
from geometrics_artdeco import geometrics_artdeco
from prop_rad_cirrus_artdeco import prop_rad_cirrus_artdeco
from prop_rad_aer_artdeco import prop_rad_aer_artdeco
from particles_artdeco import particles_artdeco
from tkinter import messagebox


def build_scene_code(bool_cld: bool, bool_aer: bool) -> str:
    if bool_cld and bool_aer: return "GAC"
    if bool_cld: return "CLD"
    if bool_aer: return "AER"
    return "GAS"

def case_config_dir(base_inputs_path: str, *, bool_sw: bool, bool_lw: bool, v_date: datetime, code: str) -> str:
    """
    Respeta tu convención:
    INPUTS/<CODE>/<SW|LW>/<SW|LW>_YYYYMMDDHH/config
    """
    ymdh = v_date.strftime("%Y%m%d%H")
    if bool_sw and not bool_lw:
        return os.path.join(base_inputs_path, code, "SW", f"SW_{ymdh}", "config")
    if bool_lw and not bool_sw:
        return os.path.join(base_inputs_path, code, "LW", f"LW_{ymdh}", "config")
    # Si el usuario marca ambos, verificamos ambas ramas por separado (ver función verify_all_specs)
    # Esta función devuelve un path para un solo espectro.
    raise ValueError("case_config_dir espera un único espectro (SW o LW).")

def _non_empty_file(p: str) -> bool:
    try:
        return os.path.isfile(p) and os.path.getsize(p) > 0
    except Exception:
        return False

def expected_files_for(spec: str, base_config_dir: str, *, cld: bool, aer: bool) -> tuple[list[str], list[str]]:
    """
    Devuelve (requeridos, opcionales) como rutas absolutas.
    opt_case.dat es OPCIONAL (según tu indicación #3).
    """
    req_names = ["main.py", "disort.py", "kdis.py",
                 "atmosphere.py", "geometrics.py",
                 "atm_case.dat"]
    if spec == "SW":
        req_names += ["surface.py", "surfalb_case.dat"]
    # particles.py lo marcamos requerido si hay cld o aer (porque orquestas partículas en ese caso)
    if cld or aer:
        req_names += ["particles.py"]
    opt_names = ["opt_case.dat"]  # <-- opcional

    req = [os.path.join(base_config_dir, n) for n in req_names]
    opt = [os.path.join(base_config_dir, n) for n in opt_names]
    return req, opt

def verify_one_spec(base_inputs_path: str, spec: str, v_date: datetime, *, cld: bool, aer: bool, code: str):
    """
    Verifica un único espectro (SW o LW).
    No crea carpetas, solo comprueba.
    """
    # Construir config dir según tu convención
    if spec not in ("SW","LW"):
        raise ValueError("spec debe ser 'SW' o 'LW'")
    cfg_dir = case_config_dir(base_inputs_path, bool_sw=(spec=="SW"), bool_lw=(spec=="LW"), v_date=v_date, code=code)
    result = {
        "spec": spec,
        "config_dir": cfg_dir,
        "dir_exists": os.path.isdir(cfg_dir),
        "files": [],  # lista de dicts {path, status, required: bool}
        "summary": {"ok": 0, "warn": 0, "error": 0, "opt_missing": 0}
    }

    if not result["dir_exists"]:
        # Si la carpeta no existe, todos los ficheros (req y opt) quedan como ERROR de base
        req, opt = expected_files_for(spec, cfg_dir, cld=cld, aer=aer)
        for p in req:
            result["files"].append({"path": p, "status": "ERROR", "required": True, "note": "No existe la carpeta del caso"})
            result["summary"]["error"] += 1
        for p in opt:
            result["files"].append({"path": p, "status": "ERROR", "required": False, "note": "No existe la carpeta del caso"})
            result["summary"]["error"] += 1
        return result

    # Si la carpeta existe, comprobar contenidos
    req, opt = expected_files_for(spec, cfg_dir, cld=cld, aer=aer)

    # Requeridos
    for p in req:
        if _non_empty_file(p):
            result["files"].append({"path": p, "status": "OK", "required": True, "note": ""})
            result["summary"]["ok"] += 1
        else:
            # Carpeta existe pero falta el archivo o está vacío -> WARN
            result["files"].append({"path": p, "status": "WARN", "required": True, "note": "Falta o está vacío"})
            result["summary"]["warn"] += 1

    # Opcionales
    for p in opt:
        if _non_empty_file(p):
            result["files"].append({"path": p, "status": "OK", "required": False, "note": ""})
            result["summary"]["ok"] += 1
        else:
            # No penalizamos como WARN; lo marcamos como OPT_MISSING
            result["files"].append({"path": p, "status": "OPT_MISSING", "required": False, "note": "Opcional no presente"})
            result["summary"]["opt_missing"] += 1

    return result

def verify_all_specs(base_inputs_path: str, v_date: datetime, *, bool_sw: bool, bool_lw: bool, bool_cld: bool, bool_aer: bool):
    """
    Si el usuario marcó SW y LW, verifica AMBOS por separado.
    """
    code = build_scene_code(bool_cld, bool_aer)
    specs = []
    if bool_sw: specs.append("SW")
    if bool_lw: specs.append("LW")
    all_results = []
    for spec in specs:
        all_results.append(verify_one_spec(base_inputs_path, spec, v_date, cld=bool_cld, aer=bool_aer, code=code))
    return all_results


# GUI Logic
def show_selections():
    submit_btn.config(state="disabled")
    try:
        # Step 1: Get checkbox states
        bool_cld = bool_cld_check.get()
        bool_aer = bool_aer_check.get()
        bool_sw = bool_sw_check.get()
        bool_lw = bool_lw_check.get()

        # Step 2: Convert calendar date
        selected_date = calendar.get_date()
        v_date = datetime.strptime(selected_date, "%m/%d/%y").replace(hour=12)

        # Step 3: Update GUI with result
        # result = f"Checkboxes: {[bool_cld, bool_aer, bool_sw, bool_lw]}\nSelected Date: {v_date}"
        # result_label.config(text=result)

        # Ejecución de funciones

        # La función main_kdis_disort_artdeco funciona correctamente
        main_kdis_disort_artdeco(path, min_wvl, max_wvl, v_date, bool_cld, bool_aer, bool_sw, bool_lw)

        # atmosphere_artdeco "necesita retoques"; 
        # te recomiendo revisar la implementación de ese módulo, 
        # ya que puede requerir ajustes en los parámetros o en la forma de ejecución.
        atmosphere_artdeco(path, v_date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place)

        # La función surface_artdeco funciona correctamente
        surface_artdeco(path, min_wvl, max_wvl, v_date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place)

        # Se ejecuta la función geometrics_artdeco
        geometrics_artdeco(path, v_date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place)

        # Ejemplo de variables para la nube:
        # v_cbh y v_cth representan las alturas base y tope del cirrus [km]
        v_cbh = [1.0]   # Ejemplo: 1 km
        v_cth = [2.0]   # Ejemplo: 2 km
        k = 0  # Índice de la escena (en este ejemplo, el primero)

        # v_h_lidar: perfil vertical de alturas (ejemplo de 0 a 20 km con 100 puntos)
        y_nrb = np.linspace(0, 20, 100)
        # t_par_z: perfil de temperatura en la nube (por ejemplo, de 250K a 270K)
        t_par_z = [np.linspace(250, 270, 100)]
        # a_par_z: perfil de coeficientes de extinción (por ejemplo, de 0.01 a 0.05 m^-1)
        a_par_z = [np.linspace(0.01, 0.05, 100)]

        # Inicialización de las variables de salida de prop_rad_cirrus_artdeco
        m_ext_cld, m_asy_cld, m_ssa_cld, m_sc_cld, m_abs_cld, v_iwc_cld = (None,)*6

        if bool_cld:
            m_ext_cld, m_asy_cld, m_ssa_cld, m_sc_cld, m_abs_cld, v_iwc_cld = prop_rad_cirrus_artdeco(
                path,
                (v_cbh[k], v_cth[k]),      # prop_geo: (cbh, cth)
                y_nrb,                     # Perfil de alturas del MPL
                t_par_z[0] + 273.15,       # Temperatura en Kelvin (se suma 273.15 para conversión, si es necesario)
                a_par_z[0] * 1e-3          # Extinción en m^-1 (multiplicada por 1e-3)
            )
        if bool_aer:
            # Llamada a la función de aerosoles
            data_aeronet_prof, data_aeronet_interpn = prop_rad_aer_artdeco(path, v_date)

        # Construcción de la "cell array" de propiedades de la nube
        # (en MATLAB: prop_cld{1,1} = prop_geo; prop_cld{1,2} = m_ext_cld; etc.)
        prop_cld = [None]*4
        prop_cld[0] = m_ext_cld
        prop_cld[1] = m_asy_cld
        prop_cld[2] = m_ssa_cld
        prop_cld[3] = m_sc_cld

        # Construcción de la "cell array" de aerosoles
        # (en MATLAB: prop_aer{1,1} = data_aeronet_prof; prop_aer{1,2} = data_aeronet_interpn)
        prop_aer = [None]*2
        prop_aer[0] = data_aeronet_prof
        prop_aer[1] = data_aeronet_interpn

        particles_artdeco(path,v_date, bool_cld, bool_aer, bool_sw, bool_lw, prop_cld, prop_aer)
        # 3) Verificación (no crea nada)
        results = verify_all_specs(path, v_date, bool_sw=bool_sw, bool_lw=bool_lw, bool_cld=bool_cld, bool_aer=bool_aer)
        tree.delete(*tree.get_children())
        total_ok = total_warn = total_err = total_optmiss = 0
        for r in results:
                spec = r["spec"]
                if not r["dir_exists"]:
                    # Directorio del caso no existe
                    # Mostramos al menos una fila informativa
                    tree_insert_row(spec, r["config_dir"], "ERROR", "No existe la carpeta del caso")
                    total_err += 1
                for f in r["files"]:
                    tree_insert_row(spec, f["path"], f["status"], f["note"])
                    total_ok      += (f["status"] == "OK")
                    total_warn    += (f["status"] == "WARN")
                    total_err     += (f["status"] == "ERROR")
                    total_optmiss += (f["status"] == "OPT_MISSING")
        # 5) Resumen
        msg = (f"Resumen verificación:\n"
                f"  OK: {total_ok}\n"
                f"  WARN (faltan/0B, carpeta presente): {total_warn}\n"
                f"  ERROR (carpeta caso ausente): {total_err}\n"
                f"  Opcionales ausentes: {total_optmiss}")
        if total_err or total_warn:
                messagebox.showwarning("ARTDECO - Verificación", msg)
        else:
                messagebox.showinfo("ARTDECO - Verificación", msg)
                # --- Nueva lógica: control de simulación ARTDECO ---
        # Eliminar cualquier botón previo de simulación
        global sim_btn_id, sim_btn
        try:
            canvas.delete(sim_btn_id)
        except Exception:
            pass

        if total_err or total_warn:
            # Mostrar causa en mensaje
            cause = []
            if total_err:
                cause.append("Errores en la estructura de carpetas o archivos ausentes.")
            if total_warn:
                cause.append("Archivos vacíos o incompletos.")
            messagebox.showerror(
                "ARTDECO - Simulación no posible",
                f"No se puede ejecutar la simulación.\n\nCausas detectadas:\n- " + "\n- ".join(cause)
            )
        else:
            # Si todo está correcto -> mostrar botón de simulación
            date_str = v_date.strftime("%d/%m/%Y")
            sim_btn = tk.Button(
                root,
                text=f"ARTDECO Simulation {date_str}",
                bg="#4CAF50", fg="white",
                font=("Arial", 11, "bold"),
                command=lambda: run_artdeco_simulation(v_date)
            )
            sim_btn_id = canvas.create_window(150, 480, anchor="n", window=sim_btn)
            messagebox.showinfo(
                "ARTDECO - Simulación lista",
                f"Todos los archivos están correctos.\nPuedes lanzar la simulación para {date_str}."
            )


    except Exception as e:
        messagebox.showerror("ARTDECO", str(e))
    finally:
        submit_btn.config(state="normal")


def resize_bg(event):
    global bg_image, bg_photo

    new_width = event.width
    new_height = event.height
    x_center = new_width // 2

    # Resize and update background
    resized_bg = bg_image.resize((new_width, new_height), Image.Resampling.LANCZOS)
    bg_photo = ImageTk.PhotoImage(resized_bg)
    canvas.itemconfig(bg_image_id, image=bg_photo)

    # Reposition logo (top-right with margin)
    canvas.coords(logo_image_id, new_width - 10, 10)

    # Stack checkboxes
    start_y = 30
    spacing = 25
    for i, cb_id in enumerate(checkbox_ids):
        canvas.coords(cb_id, x_center, start_y + i * spacing)

    # Reposition calendar under checkboxes
    total_cb_height = start_y + len(checkbox_ids) * spacing
    canvas.coords(calendar_id, x_center, total_cb_height + 20)

    # Use actual calendar bounding box to place submit button
    bbox = canvas.bbox(calendar_id)
    if bbox:
        _, _, _, calendar_bottom = bbox
        canvas.coords(submit_id, x_center, calendar_bottom + 20)
        # Colocar la tabla bajo el botón
        canvas.coords(tree_id, x_center, calendar_bottom + 60)


# Variables
path = os.path.abspath("INPUTS")
min_wvl = 0.350
max_wvl = 0.408
lat_place = 41.38
lon_place = 2.11
BACKGROUND_PATH = "006_Tibidabo.png"
LOGO_PATH = "EETAC.png"

# GUI Setup
root = tk.Tk()
root.title("ARTDECO")
root.minsize(500, 500)

# Canvas base
canvas = tk.Canvas(root, width=500, height=500)
canvas.pack(fill="both", expand=True)

# Background image
bg_image = Image.open(BACKGROUND_PATH).resize((500, 500), Image.Resampling.LANCZOS)
logo_image = Image.open(LOGO_PATH).resize((150, 150), Image.Resampling.LANCZOS)

bg_photo = ImageTk.PhotoImage(bg_image)
logo_photo = ImageTk.PhotoImage(logo_image)
# canvas.create_image(0, 0, anchor='nw', image=bg_photo)
bg_image_id = canvas.create_image(0, 0, anchor='nw', image=bg_photo)
logo_image_id = canvas.create_image(0, 0, anchor='ne', image=logo_photo)

root.bg_photo = bg_photo  # prevent garbage collection
root.logo_photo = logo_photo

# Checkboxes
bool_cld_check = tk.BooleanVar()
bool_aer_check = tk.BooleanVar()
bool_sw_check = tk.BooleanVar()
bool_lw_check = tk.BooleanVar()

checkboxes = [
    tk.Checkbutton(root, text="CLD", variable=bool_cld_check),
    tk.Checkbutton(root, text="AER", variable=bool_aer_check),
    tk.Checkbutton(root, text="SW", variable=bool_sw_check),
    tk.Checkbutton(root, text="LW", variable=bool_lw_check)
]

checkbox_ids = []
for i, cb in enumerate(checkboxes):
    checkbox_ids.append(canvas.create_window(150, 20 + i * 25, anchor='n', window=cb))  # Centered at x=150

# Calendar widget
calendar = Calendar(root, selectmode='day',
                    year=date.today().year,
                    month=date.today().month,
                    day=date.today().day)
calendar_id = canvas.create_window(165, 140, anchor='n', window=calendar)

# # Result label
# result_label = tk.Label(root, text="", wraplength=250)
# canvas.create_window(20, 310, anchor='nw', window=result_label)

# Submit button
submit_btn = tk.Button(root, text="Submit", command=show_selections)
submit_id = canvas.create_window(150, 400, anchor='n', window=submit_btn)

# --- Tabla de verificación ---
columns = ("spec","file","status","note")
tree = ttk.Treeview(root, columns=columns, show="headings", height=12)
for col, txt, w in [
    ("spec","Spec",70),
    ("file","Archivo (relativo a INPUTS)",540),
    ("status","Estado",110),
    ("note","Nota",220),
]:
    tree.heading(col, text=txt)
    tree.column(col, width=w, stretch=True)

tree_id = canvas.create_window(150, 450, anchor='n', window=tree)

# Estilos por estado
def _cfg_tags():
    tree.tag_configure("OK", background="#d9fdd3")          # verde suave
    tree.tag_configure("WARN", background="#fff4cc")        # ámbar
    tree.tag_configure("ERROR", background="#ffd6d6")       # rojo suave
    tree.tag_configure("OPT_MISSING", background="#e6f0ff") # azul claro (informativo)
_cfg_tags()

def tree_insert_row(spec, path_abs, status, note):
    rel = os.path.relpath(path_abs, start=path) if os.path.isabs(path_abs) else path_abs
    tree.insert("", "end", values=(spec, rel, status, note), tags=(status,))


def run_artdeco_simulation(v_date: datetime):
    """
    Ejecuta el modelo ARTDECO si los inputs han sido verificados correctamente.
    """
    try:
        date_str = v_date.strftime("%Y%m%d%H")
        msg = f"Ejecutando ARTDECO para el caso {date_str}...\n\n(Requiere que execute_ARTDECO.py esté configurado)"
        messagebox.showinfo("ARTDECO Simulation", msg)

        # Aquí puedes ejecutar tu script principal (ajústalo según tu entorno)
        os.system("python3 execute_ARTDECO.py")

    except Exception as e:
        messagebox.showerror("Error en simulación ARTDECO", str(e))



canvas.bind("<Configure>", resize_bg)

# Start app
root.mainloop()