import os
import ast
import json
import queue
import sys
import threading
from pathlib import Path
import numpy as np
import tkinter as tk
from datetime import datetime, date
from tkinter import ttk, messagebox
from tkcalendar import Calendar
from PIL import Image, ImageTk
import subprocess

# ----------------------------------------------------------------------
# Módulos propios ARTDECO
# ----------------------------------------------------------------------
from atmosphere_artdeco import atmosphere_artdeco
from main_kdis_disort_artdeco import main_kdis_disort_artdeco
from surface_artdeco import surface_artdeco
from geometrics_artdeco import geometrics_artdeco
from prop_rad_cirrus_artdeco import prop_rad_cirrus_artdeco
from prop_rad_aer_artdeco import prop_rad_aer_artdeco
from particles_artdeco import particles_artdeco
from mplnet import get_mplnet_available_dates


# ----------------------------------------------------------------------
# CONFIG (NO ASUMO TU DOCKER: esto debe cuadrar con tu compose/run)
# ----------------------------------------------------------------------
# Donde tu GUI genera INPUTS (en tu máquina o dentro del contenedor)
APP_ROOT = Path(__file__).resolve().parent
path = str(APP_ROOT / "INPUTS")

# Archivo de fechas que leerá execute_ARTDECO.py
# Recomendación: que esté en el mismo directorio que la GUI o donde lo vea el contenedor (montado).
DATES_FILE_LOCAL = str(APP_ROOT / "dates_ARTDECO.txt")

# Cómo vas a ejecutar el ejecutor:
# - Si la GUI corre dentro del contenedor: EXEC_MODE="local" y llama python3 execute_ARTDECO.py directamente.
# - Si la GUI corre fuera del contenedor: EXEC_MODE="docker" y ejecuta un docker run que tenga montados INPUTS y OUTPUTS.
EXEC_MODE = "local"  # "local" o "docker"

# Si EXEC_MODE="local"
EXECUTOR_SCRIPT = str(APP_ROOT / "execute_ARTDECO.py")

# Si EXEC_MODE="docker" (ajusta a tu realidad)
DOCKER_IMAGE = "app1:latest"
DOCKER_CONTAINER_INPUTS = "/APP/INPUTS"
DOCKER_CONTAINER_OUTPUTS = "/APP/OUTPUTS"
DOCKER_CONTAINER_DATES = "/APP/dates_ARTDECO.txt"  # ruta dentro del contenedor
DOCKER_HOST_OUTPUTS_DIR = str(APP_ROOT / "OUTPUTS")  # carpeta local para outputs (montada)

# Rangos espectrales por spec (micras)
SW_MIN_WVL = 0.350
SW_MAX_WVL = 0.408

LW_MIN_WVL = 4.000
LW_MAX_WVL = 50.000

lat_place = 41.38
lon_place = 2.11
BACKGROUND_PATH = str(APP_ROOT / "006_Tibidabo.png")
LOGO_PATH = str(APP_ROOT / "EETAC.png")

# Variables globales para el botón de simulación
sim_btn = None
sim_btn_id = None
mplnet_available_dates = None
mplnet_availability_pending = False


# ----------------------------------------------------------------------
# Utilidades: rutas, verificación, dates file
# ----------------------------------------------------------------------
def build_scene_code(bool_cld: bool, bool_aer: bool) -> str:
    if bool_cld and bool_aer:
        return "GAC"
    if bool_cld:
        return "CLD"
    if bool_aer:
        return "AER"
    return "GAS"


def case_config_dir(base_inputs_path: str, *, bool_sw: bool, bool_lw: bool,
                    v_date: datetime, code: str) -> str:
    """
    Convención:
      INPUTS/<CODE>/<SW|LW>/<SW|LW>_YYYYMMDDHH/config
    """
    ymdh = v_date.strftime("%Y%m%d%H")
    if bool_sw and not bool_lw:
        return os.path.join(base_inputs_path, code, "SW", f"SW_{ymdh}", "config")
    if bool_lw and not bool_sw:
        return os.path.join(base_inputs_path, code, "LW", f"LW_{ymdh}", "config")
    raise ValueError("case_config_dir espera un único espectro (SW o LW).")


def _non_empty_file(p: str) -> bool:
    try:
        return os.path.isfile(p) and os.path.getsize(p) > 0
    except Exception:
        return False


def expected_files_for(spec: str, base_config_dir: str, *, cld: bool, aer: bool) -> tuple[list[str], list[str]]:
    """
    Devuelve (requeridos, opcionales) como rutas absolutas.
    Los nombres deben coincidir con las referencias del caso generado.
    """
    req_names = [
        "main.py", "disort.py", "kdis.py",
        "atmosphere.py", "geometrics.py", "surface.py",
    ]
    if spec == "SW":
        req_names += [f"surfalb_{Path(base_config_dir).parent.name[3:]}_sw.dat"]

    if cld or aer:
        req_names += ["particles.py"]

        particles_file = Path(base_config_dir) / "particles.py"
        if particles_file.is_file():
            for node in ast.parse(particles_file.read_text(encoding="utf-8")).body:
                if isinstance(node, ast.Assign) and any(
                    isinstance(target, ast.Name) and target.id == "Particle_option" for target in node.targets
                ):
                    for particle in ast.literal_eval(node.value):
                        prefix = "betal" if particle[1] else "opt"
                        optical_name = f"{prefix}_{particle[0]}.dat"
                        local_file = Path(base_config_dir) / optical_name
                        library_file = APP_ROOT / "ARTDECO-1.2.0" / "lib" / prefix / optical_name
                        if spec == "LW" and particle[0] == "aerosol_lw" and not _non_empty_file(str(local_file)):
                            req_names.append(str(library_file))
                        else:
                            req_names.append(optical_name)
                    break
    # El radiosondeo es opcional: el motor usa la referencia estándar existente
    # si no se ha generado un perfil para esta fecha.
    dated_atmosphere = f"atm_{Path(base_config_dir).parent.name[3:]}_{spec.lower()}_ppmv.dat"
    opt_names = [dated_atmosphere]
    atmosphere_file = Path(base_config_dir) / "atmosphere.py"
    profile = None
    if atmosphere_file.is_file():
        for node in ast.parse(atmosphere_file.read_text(encoding="utf-8")).body:
            if isinstance(node, ast.Assign) and any(
                isinstance(target, ast.Name) and target.id == "Atmospheric_profile" for target in node.targets
            ):
                profile = ast.literal_eval(node.value)
                break
    declared_profile = Path(base_config_dir) / f"atm_{profile}.dat" if profile else None
    if declared_profile is None or not _non_empty_file(str(declared_profile)):
        req_names.append(str(APP_ROOT / "ARTDECO-1.2.0" / "lib" / "atm" / "reference" / "atm_afgl_us62.dat"))
    elif declared_profile.name != dated_atmosphere:
        req_names.append(declared_profile.name)

    req = [os.path.join(base_config_dir, n) for n in req_names]
    opt = [os.path.join(base_config_dir, n) for n in opt_names]
    return req, opt


def verify_one_spec(base_inputs_path: str, spec: str, v_date: datetime, *, cld: bool, aer: bool, code: str):
    if spec not in ("SW", "LW"):
        raise ValueError("spec debe ser 'SW' o 'LW'")

    cfg_dir = case_config_dir(
        base_inputs_path,
        bool_sw=(spec == "SW"),
        bool_lw=(spec == "LW"),
        v_date=v_date,
        code=code
    )

    result = {
        "spec": spec,
        "config_dir": cfg_dir,
        "dir_exists": os.path.isdir(cfg_dir),
        "files": [],
        "summary": {"ok": 0, "warn": 0, "error": 0, "opt_missing": 0}
    }

    req, opt = expected_files_for(spec, cfg_dir, cld=cld, aer=aer)

    if not result["dir_exists"]:
        for p in req:
            result["files"].append({"path": p, "status": "ERROR", "required": True, "note": "No existe la carpeta del caso"})
            result["summary"]["error"] += 1
        for p in opt:
            result["files"].append({"path": p, "status": "ERROR", "required": False, "note": "No existe la carpeta del caso"})
            result["summary"]["error"] += 1
        return result

    for p in req:
        if _non_empty_file(p):
            result["files"].append({"path": p, "status": "OK", "required": True, "note": ""})
            result["summary"]["ok"] += 1
        else:
            result["files"].append({"path": p, "status": "ERROR", "required": True, "note": "Falta o está vacío"})
            result["summary"]["error"] += 1

    for p in opt:
        if _non_empty_file(p):
            result["files"].append({"path": p, "status": "OK", "required": False, "note": ""})
            result["summary"]["ok"] += 1
        else:
            result["files"].append({"path": p, "status": "OPT_MISSING", "required": False, "note": "Opcional no presente"})
            result["summary"]["opt_missing"] += 1

    return result


def verify_all_specs(base_inputs_path: str, v_date: datetime, *, bool_sw: bool, bool_lw: bool, bool_cld: bool, bool_aer: bool):
    code = build_scene_code(bool_cld, bool_aer)
    specs = []
    if bool_sw:
        specs.append("SW")
    if bool_lw:
        specs.append("LW")

    all_results = []
    for spec in specs:
        all_results.append(verify_one_spec(base_inputs_path, spec, v_date, cld=bool_cld, aer=bool_aer, code=code))
    return all_results


def write_dates_artdeco_file(code: str, dates: list[str], dst_file: str):
    """
    Escribe dates_ARTDECO.txt en el formato del manual:
      CODE
      NCASES
      YYYYMMDDHH
      ...
    """
    os.makedirs(os.path.dirname(dst_file) or ".", exist_ok=True)
    with open(dst_file, "w", encoding="utf-8") as f:
        f.write(f"{code}\n")
        f.write(f"{len(dates)}\n")
        for d in dates:
            f.write(f"{d}\n")


# ----------------------------------------------------------------------
# GUI: callbacks
# ----------------------------------------------------------------------
def refresh_mplnet_availability():
    """Consulta los últimos cinco años sin bloquear el bucle gráfico de Tkinter."""
    global mplnet_availability_pending
    if mplnet_availability_pending:
        return
    mplnet_availability_pending = True
    availability_button.config(state="disabled")
    availability_status.set("Consultando los últimos 5 años de MPLNET…")
    replies = queue.Queue()

    def query():
        try:
            replies.put((get_mplnet_available_dates(refresh=True), None))
        except Exception as exc:
            replies.put((None, str(exc)))

    def display():
        global mplnet_available_dates, mplnet_availability_pending
        try:
            dates, error = replies.get_nowait()
        except queue.Empty:
            root.after(100, display)
            return
        mplnet_availability_pending = False
        availability_button.config(state="normal")
        mplnet_available_dates = dates
        available_date_select.config(values=tuple(day.isoformat() for day in sorted(dates or (), reverse=True)))
        calendar.calevent_remove(tag="mplnet")
        if error:
            availability_status.set("No se pudo consultar MPLNET. Pulsa Consultar para reintentar.")
            available_date_select.set("")
            return
        for day in dates:
            calendar.calevent_create(day, "Datos MPLNET disponibles", "mplnet")
        availability_status.set(f"MPLNET: {len(dates)} días con datos en los últimos 5 años.")
        if dates:
            selected = calendar.selection_get()
            if selected not in dates:
                selected = max(dates)
                calendar.selection_set(selected)
            available_date_select.set(selected.isoformat())
        else:
            available_date_select.set("")

    threading.Thread(target=query, daemon=True).start()
    root.after(100, display)


def tree_insert_row(spec, path_abs, status, note):
    rel = os.path.relpath(path_abs, start=path) if os.path.isabs(path_abs) else path_abs
    tree.insert("", "end", values=(spec, rel, status, note), tags=(status,))




def run_artdeco_simulation(v_date: datetime, spec: str, bool_cld: bool, bool_aer: bool):
    """
    Ejecuta ARTDECO para UNA sola spec (SW o LW) y enseña SOLO los logs de ARTDECO
    (leyéndolos desde /APP/OUTPUTS/<CODE>/<SPEC>/<SPEC>_<DATE>/log).

    - Captura stdout/stderr del ejecutor para no spamear la UI con prints [PRE], etc.
    - Pasa ARTDECO_SPECS=SW o LW para que execute_ARTDECO.py ejecute solo ese espectro.
    """
    def _read_artdeco_logs(code: str, spec_u: str, ymdh: str, max_chars: int = 250_000) -> str:
        log_dir = os.path.join(DOCKER_HOST_OUTPUTS_DIR, code, spec_u, f"{spec_u}_{ymdh}", "log")
        if not os.path.isdir(log_dir):
            return f"[INFO] No existe directorio de logs: {log_dir}\n"

        # lee todos los ficheros dentro de log/ (recursivo)
        files = []
        for rootdir, _, filenames in os.walk(log_dir):
            for fn in filenames:
                files.append(os.path.join(rootdir, fn))
        files.sort()

        if not files:
            return f"[INFO] Directorio log vacío: {log_dir}\n"

        out = [f"== LOGDIR: {log_dir} ==\n"]
        total = 0
        for f in files:
            try:
                with open(f, "r", encoding="utf-8", errors="ignore") as fh:
                    data = fh.read()
            except Exception as e:
                data = f"[ERROR] No pude leer {f}: {e}\n"

            chunk = f"\n--- {os.path.basename(f)} ---\n{data}"
            total += len(chunk)
            if total > max_chars:
                remaining = max_chars - sum(len(item) for item in out)
                out.append("\n[INFO] Se muestra el final del log; el archivo completo está en la carpeta indicada.\n")
                out.append(chunk[-remaining:] if remaining > 0 else "")
                break
            out.append(chunk)

        return "".join(out)

    def _show_logs_window(title: str, content: str):
        top = tk.Toplevel(root)
        top.title(title)
        top.geometry("900x600")

        frm = ttk.Frame(top)
        frm.pack(fill="both", expand=True)

        yscroll = ttk.Scrollbar(frm, orient="vertical")
        yscroll.pack(side="right", fill="y")

        txt = tk.Text(frm, wrap="word", yscrollcommand=yscroll.set)
        txt.pack(side="left", fill="both", expand=True)
        yscroll.config(command=txt.yview)

        txt.insert("1.0", content)
        txt.config(state="disabled")

    try:
        spec = spec.upper().strip()
        if spec not in ("SW", "LW"):
            raise ValueError("spec debe ser 'SW' o 'LW'")

        code = build_scene_code(bool_cld, bool_aer)
        ymdh = v_date.strftime("%Y%m%d%H")
        if bool_aer and v_date.date() not in get_mplnet_available_dates():
            raise ValueError(f"MPLNET no tiene datos disponibles para {v_date:%Y-%m-%d} en los últimos 5 años.")

        # 1) dates file (un caso)
        write_dates_artdeco_file(code, [ymdh], DATES_FILE_LOCAL)

        # 2) Ejecutar (solo esa spec)
        if EXEC_MODE == "local":
            if not os.path.isfile(EXECUTOR_SCRIPT):
                raise FileNotFoundError(f"No existe el ejecutor: {EXECUTOR_SCRIPT}")

            env = os.environ.copy()
            env["ARTDECO_DATES_FILE"] = DATES_FILE_LOCAL
            env["ARTDECO_SPECS"] = spec  # <- clave: solo SW o solo LW
            env["ARTDECO_APP_ROOT"] = str(APP_ROOT)

            # Capturamos output para NO enseñar logs tuyos (prints [PRE], etc.)
            p = subprocess.run(
                [sys.executable, EXECUTOR_SCRIPT],
                cwd=str(APP_ROOT),
                env=env,
                text=True,
                capture_output=True
            )

            if p.returncode != 0:
                raise RuntimeError(
                    f"ARTDECO falló (returncode={p.returncode})\n\n"
                    f"STDOUT:\n{p.stdout}\n\nSTDERR:\n{p.stderr}"
                )

        elif EXEC_MODE == "docker":
            os.makedirs(DOCKER_HOST_OUTPUTS_DIR, exist_ok=True)

            cmd = [
                "docker", "run", "--rm",
                "-v", f"{path}:{DOCKER_CONTAINER_INPUTS}",
                "-v", f"{DOCKER_HOST_OUTPUTS_DIR}:{DOCKER_CONTAINER_OUTPUTS}",
                "-v", f"{DATES_FILE_LOCAL}:{DOCKER_CONTAINER_DATES}",
                "-e", f"ARTDECO_DATES_FILE={DOCKER_CONTAINER_DATES}",
                "-e", f"ARTDECO_SPECS={spec}",  # <- clave
                DOCKER_IMAGE,
                "python3", "/APP/execute_ARTDECO.py"
            ]

            p = subprocess.run(cmd, text=True, capture_output=True)
            if p.returncode != 0:
                raise RuntimeError(
                    f"ARTDECO (docker) falló (returncode={p.returncode})\n\n"
                    f"STDOUT:\n{p.stdout}\n\nSTDERR:\n{p.stderr}"
                )
        else:
            raise ValueError(f"EXEC_MODE inválido: {EXEC_MODE}")

        # 3) Mostrar logs reales de ARTDECO desde /APP/OUTPUTS/.../log
        logs_txt = _read_artdeco_logs(code, spec, ymdh)
        _show_logs_window(f"ARTDECO logs {code}/{spec}/{ymdh}", logs_txt)

        messagebox.showinfo("ARTDECO", f"✅ Ejecución finalizada: {code}/{spec}/{ymdh}")

    except Exception as e:
        messagebox.showerror("ARTDECO - Error", str(e))

def show_selections():
    global sim_btn_id, sim_btn
    submit_btn.config(state="disabled")
    if sim_btn_id is not None:
        canvas.delete(sim_btn_id)
        sim_btn_id = None
    if sim_btn is not None:
        sim_btn.destroy()
        sim_btn = None
    try:
        # 1) Estados
        bool_cld = bool_cld_check.get()
        bool_aer = bool_aer_check.get()
        bool_sw = bool_sw_check.get()
        bool_lw = bool_lw_check.get()

        if not bool_sw and not bool_lw:
            raise ValueError("Debes seleccionar al menos SW o LW.")

        # 2) Fecha
        selected_date = calendar.selection_get()
        v_date = datetime.combine(selected_date, datetime.min.time()).replace(hour=12)
        data_aeronet_prof = data_aeronet_interpn = aerosol_metadata = None
        if bool_aer:
            if mplnet_availability_pending:
                raise ValueError("La consulta de MPLNET sigue en curso. Espera a que termine para elegir un día disponible.")
            if selected_date not in get_mplnet_available_dates():
                raise ValueError(
                    f"No hay datos MPLNET para {selected_date.isoformat()} en los últimos 5 años. "
                    "Elige uno de los días disponibles."
                )
            data_aeronet_prof, data_aeronet_interpn, aerosol_metadata = prop_rad_aer_artdeco(
                path, v_date, return_metadata=True, include_sw_optics=bool_sw
            )
            if bool_sw and aerosol_metadata.get("surface_albedo_440_675_870_1020") is None:
                raise ValueError("La inversión AERONET elegida no contiene un albedo superficial válido para SW.")

        # 3) Generación inputs (.py/.dat)
        #    Importante: SW y LW pueden tener rangos distintos -> generamos por spec.

        # Atmosfera / geometría no dependen del rango espectral (en tu pipeline actual),
        # así que se pueden generar en una sola pasada con los flags que el usuario marcó.
        atmosphere_artdeco(path, v_date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place)
        geometrics_artdeco(path, v_date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place)

        # SW
        if bool_sw:
            main_kdis_disort_artdeco(
                path,
                SW_MIN_WVL, SW_MAX_WVL,
                v_date,
                bool_cld, bool_aer,
                True, False
            )
            surface_artdeco(
                path,
                SW_MIN_WVL, SW_MAX_WVL,
                v_date,
                bool_cld, bool_aer,
                True, False,
                lat_place, lon_place,
                aeronet_albedo=(aerosol_metadata or {}).get("surface_albedo_440_675_870_1020")
            )

        # LW
        if bool_lw:
            main_kdis_disort_artdeco(
                path,
                LW_MIN_WVL, LW_MAX_WVL,
                v_date,
                bool_cld, bool_aer,
                False, True
            )
            surface_artdeco(
                path,
                LW_MIN_WVL, LW_MAX_WVL,
                v_date,
                bool_cld, bool_aer,
                False, True,
                lat_place, lon_place
            )



        # 4) Props radiativas
        v_cbh = [1.0]  # km
        v_cth = [2.0]  # km
        k = 0

        y_nrb = np.linspace(0, 20, 100)
        t_par_z = [np.linspace(250, 270, 100)]
        a_par_z = [np.linspace(0.01, 0.05, 100)]

        m_ext_cld = m_asy_cld = m_ssa_cld = m_sc_cld = m_abs_cld = v_iwc_cld = None

        if bool_cld:
            m_ext_cld, m_asy_cld, m_ssa_cld, m_sc_cld, m_abs_cld, v_iwc_cld = prop_rad_cirrus_artdeco(
                path,
                (v_cbh[k], v_cth[k]),
                y_nrb,
                t_par_z[0],
                a_par_z[0] * 1e-3
            )

        # 5) Cell arrays
        prop_cld = [None] * 4
        if bool_cld:
            prop_cld[0] = (v_cbh[k], v_cth[k])
            prop_cld[1] = m_ext_cld
            prop_cld[2] = m_asy_cld
            prop_cld[3] = m_ssa_cld

        prop_aer = [None] * 2
        if bool_aer:
            prop_aer[0] = data_aeronet_prof
            prop_aer[1] = data_aeronet_interpn

        # 6) Partículas
        particles_artdeco(path, v_date, bool_cld, bool_aer, bool_sw, bool_lw, prop_cld, prop_aer)
        if aerosol_metadata is not None:
            # Se archiva junto al caso sin crear un archivo de código adicional.
            provenance = json.dumps(aerosol_metadata, ensure_ascii=False, indent=2, default=str)
            for enabled, band in ((bool_sw, "SW"), (bool_lw, "LW")):
                if enabled:
                    configuration = Path(case_config_dir(
                        path, bool_sw=(band == "SW"), bool_lw=(band == "LW"),
                        v_date=v_date, code=build_scene_code(bool_cld, bool_aer))) / "particles.py"
                    with configuration.open("a", encoding="utf-8") as output:
                        output.write("\n# Procedencia de las observaciones AERONET/MPLNET (UTC):\n")
                        output.writelines(f"# {line}\n" for line in provenance.splitlines())

        # 7) Verificación
        results = verify_all_specs(path, v_date, bool_sw=bool_sw, bool_lw=bool_lw, bool_cld=bool_cld, bool_aer=bool_aer)

        tree.delete(*tree.get_children())

        total_ok = total_warn = total_err = total_optmiss = 0

        for r in results:
            spec = r["spec"]
            if not r["dir_exists"]:
                tree_insert_row(spec, r["config_dir"], "ERROR", "No existe la carpeta del caso")
                total_err += 1

            for f in r["files"]:
                tree_insert_row(spec, f["path"], f["status"], f["note"])
                status = f["status"]
                if status == "OK":
                    total_ok += 1
                elif status == "WARN":
                    total_warn += 1
                elif status == "ERROR":
                    total_err += 1
                elif status == "OPT_MISSING":
                    total_optmiss += 1

        msg = (
            f"Resumen verificación:\n"
            f"  OK: {total_ok}\n"
            f"  WARN (faltan/0B, carpeta presente): {total_warn}\n"
            f"  ERROR (carpeta caso ausente o crítica): {total_err}\n"
            f"  Opcionales ausentes: {total_optmiss}"
        )

        if total_err or total_warn:
            messagebox.showwarning("ARTDECO - Verificación", msg)
        else:
            messagebox.showinfo("ARTDECO - Verificación", msg)

        # 8) Botones de simulación: ahora son 2 (SW y LW) y aparecen solo si el usuario los selecciona
        try:
            canvas.delete(sim_btn_id)
        except Exception:
            pass

        if total_err:
            messagebox.showerror(
                "ARTDECO - Simulación no posible",
                "No se puede ejecutar la simulación porque hay ERRORES.\n\n"
                "Revisa la tabla (status = ERROR)."
            )
            return

        # Creamos un frame con botones, para insertar en el canvas como un único widget
        btn_frame = tk.Frame(root)
        sim_btn = btn_frame

        ymdh_txt = v_date.strftime("%Y%m%d%H")
        nice_date = v_date.strftime("%d/%m/%Y %H:00")

        if bool_sw:
            tk.Button(
                btn_frame,
                text=f"Ejecutar ARTDECO SW ({nice_date})",
                bg="#4CAF50",
                fg="white",
                font=("Arial", 11, "bold"),
                command=lambda d=v_date, cld=bool_cld, aer=bool_aer: run_artdeco_simulation(d, "SW", cld, aer)
            ).pack(side="left", padx=6, pady=4)

        if bool_lw:
            tk.Button(
                btn_frame,
                text=f"Ejecutar ARTDECO LW ({nice_date})",
                bg="#2196F3",
                fg="white",
                font=("Arial", 11, "bold"),
                command=lambda d=v_date, cld=bool_cld, aer=bool_aer: run_artdeco_simulation(d, "LW", cld, aer)
            ).pack(side="left", padx=6, pady=4)

        tree_bounds = canvas.bbox(tree_id)
        sim_btn_id = canvas.create_window(canvas.winfo_width() // 2, (tree_bounds[3] if tree_bounds else 720) + 15,
                                          anchor="n", window=btn_frame)

        if total_warn:
            messagebox.showinfo(
                "ARTDECO - Simulación con avisos",
                f"Hay {total_warn} WARN, pero no ERRORES.\n\n"
                f"Puedes lanzar la simulación (SW/LW) para {nice_date}."
            )
        else:
            messagebox.showinfo(
                "ARTDECO - Simulación lista",
                f"Todo correcto.\nPuedes lanzar la simulación (SW/LW) para {nice_date}."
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

    resized_bg = bg_image.resize((new_width, new_height), Image.Resampling.LANCZOS)
    bg_photo = ImageTk.PhotoImage(resized_bg)
    canvas.itemconfig(bg_image_id, image=bg_photo)

    canvas.coords(logo_image_id, new_width - 10, 10)

    start_y = 30
    spacing = 25
    for i, cb_id in enumerate(checkbox_ids):
        canvas.coords(cb_id, x_center, start_y + i * spacing)

    total_cb_height = start_y + len(checkbox_ids) * spacing
    canvas.coords(calendar_id, x_center, total_cb_height + 20)

    bbox = canvas.bbox(calendar_id)
    if bbox:
        _, _, _, calendar_bottom = bbox
        canvas.coords(availability_id, x_center, calendar_bottom + 12)
        availability_bounds = canvas.bbox(availability_id)
        availability_bottom = availability_bounds[3] if availability_bounds else calendar_bottom + 90
        canvas.coords(submit_id, x_center, availability_bottom + 15)
        canvas.coords(tree_id, x_center, availability_bottom + 55)
        if sim_btn_id is not None:
            tree_bounds = canvas.bbox(tree_id)
            canvas.coords(sim_btn_id, x_center, tree_bounds[3] + 15)


# ----------------------------------------------------------------------
# GUI setup
# ----------------------------------------------------------------------
if __name__ == "__main__":
    root = tk.Tk()
    root.title("ARTDECO")
    root.minsize(800, 800)

    canvas = tk.Canvas(root, width=500, height=500)
    canvas.pack(fill="both", expand=True)

    # Fondo y logo
    bg_image = Image.open(BACKGROUND_PATH).resize((500, 500), Image.Resampling.LANCZOS)
    logo_image = Image.open(LOGO_PATH).resize((150, 150), Image.Resampling.LANCZOS)

    bg_photo = ImageTk.PhotoImage(bg_image)
    logo_photo = ImageTk.PhotoImage(logo_image)

    bg_image_id = canvas.create_image(0, 0, anchor="nw", image=bg_photo)
    logo_image_id = canvas.create_image(0, 0, anchor="ne", image=logo_photo)

    root.bg_photo = bg_photo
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
        tk.Checkbutton(root, text="LW", variable=bool_lw_check),
    ]

    checkbox_ids = []
    for i, cb in enumerate(checkboxes):
        checkbox_ids.append(canvas.create_window(150, 20 + i * 25, anchor="n", window=cb))

    # Calendario
    calendar = Calendar(
        root,
        selectmode="day",
        year=date.today().year,
        month=date.today().month,
        day=date.today().day,
        date_pattern="yyyy-mm-dd"
    )
    calendar_id = canvas.create_window(165, 140, anchor="n", window=calendar)
    calendar.tag_config("mplnet", background="#d9fdd3", foreground="black")

    # Consulta de cinco años y selección de días con datos, independiente de los otros casos.
    availability_frame = ttk.Frame(root)
    availability_status = tk.StringVar(value="MPLNET: consulta pendiente.")
    ttk.Label(availability_frame, textvariable=availability_status).pack()
    availability_controls = ttk.Frame(availability_frame)
    availability_controls.pack(pady=4)
    available_date_select = ttk.Combobox(availability_controls, state="readonly", width=12)
    available_date_select.pack(side="left", padx=5)
    available_date_select.bind("<<ComboboxSelected>>", lambda event: calendar.selection_set(
        datetime.strptime(available_date_select.get(), "%Y-%m-%d").date()))
    availability_button = ttk.Button(availability_controls, text="Consultar MPLNET", command=refresh_mplnet_availability)
    availability_button.pack(side="left", padx=5)
    availability_id = canvas.create_window(150, 390, anchor="n", window=availability_frame)

    # Botón Submit
    submit_btn = tk.Button(root, text="Preparar inputs", command=show_selections)
    submit_id = canvas.create_window(150, 400, anchor="n", window=submit_btn)

    # Tabla
    columns = ("spec", "file", "status", "note")
    tree = ttk.Treeview(root, columns=columns, show="headings", height=12)

    for col, txt, w in [
        ("spec", "Spec", 70),
        ("file", "Archivo (relativo a INPUTS)", 540),
        ("status", "Estado", 110),
        ("note", "Nota", 220),
    ]:
        tree.heading(col, text=txt)
        tree.column(col, width=w, stretch=True)

    tree_id = canvas.create_window(150, 450, anchor="n", window=tree)

    # Tags
    tree.tag_configure("OK", background="#d9fdd3")
    tree.tag_configure("WARN", background="#fff4cc")
    tree.tag_configure("ERROR", background="#ffd6d6")
    tree.tag_configure("OPT_MISSING", background="#e6f0ff")

    canvas.bind("<Configure>", resize_bg)
    root.after(100, refresh_mplnet_availability)

    root.mainloop()
