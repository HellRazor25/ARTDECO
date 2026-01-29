#!/usr/bin/env python3
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Optional, Tuple

# --- CONFIGURACIÓN BÁSICA (ajusta rutas si lo necesitas) ---

INPUTS_ROOT = Path("/APP/INPUTS")
ARTDECO_ROOT = Path("/APP/ARTDECO-1.2.0")
ARTDECO_RUNNER = ARTDECO_ROOT / "Artdeco.py"
ARTDECO_OUTPUTS_ROOT = ARTDECO_ROOT / "OUTPUTS"
OUTPUTS_MOUNT = Path("/APP/OUTPUTS")
DATES_FILE = Path("/APP/dates_ARTDECO.txt")


# -----------------------------
# Helpers de pre-flight
# -----------------------------
def ensure_reference_opt_files(config_dir: Path, artdeco_workdir: Path, spec: str) -> None:
    """
    Copia:
      config/opt_*.dat  ->  ARTDECO/lib/opt/opt_*.dat

    Y además:
    - Si el caso tiene partículas (detectadas en config/particles.py),
      ARTDECO espera un fichero por partícula con nombre:
        opt_<particle_name>.dat
      Ej: particle = 2025050112_1_cld_lw  -> opt_2025050112_1_cld_lw.dat

    - Si solo existe un opt "case" (p.ej. opt_<date>_cld_case_lw.dat),
      se duplica para cada partícula faltante con el nombre requerido.
    """
    spec_l = spec.lower()
    dst_dir = artdeco_workdir / "lib" / "opt"
    dst_dir.mkdir(parents=True, exist_ok=True)

    # 0) Limpieza: evita contaminación SW/LW para este spec
    for old in dst_dir.glob(f"opt_*_{spec_l}.dat"):
        if old.is_file():
            old.unlink(missing_ok=True)

    # 1) Copia directa de opt_*.dat desde config al lib/opt
    opt_files = sorted(config_dir.glob("opt_*.dat"))
    if not opt_files:
        # sin opt files -> ARTDECO fallará si hay partículas, pero lo dejamos que lo diga ARTDECO
        return

    for src in opt_files:
        if src.stat().st_size == 0:
            continue
        shutil.copy2(src, dst_dir / src.name)

    # 2) Detectar partículas desde particles.py (si existe)
    particles_py = config_dir / "particles.py"
    if not particles_py.is_file():
        return

    try:
        txt = particles_py.read_text(encoding="utf-8", errors="ignore")
    except Exception:
        return

    # Extrae nombres de partículas:
    #  A) Formato con fecha: 2025050112_1_cld_lw, 2025050112_2_aer_lw, etc.
    #  B) Formato genérico: aerosol_lw, aerosol_sw, cloud_lw, cloud_sw, etc.
    particle_names = set()

    # A) con fecha
    particle_names.update(
        re.findall(
            r"\b(\d{10}_\d+_(?:cld|aer)_" + re.escape(spec_l) + r")\b",
            txt
        )
    )

    # B) genéricas (lo mínimo para cubrir tu caso actual: aerosol_lw / aerosol_sw)
    # Si quieres ampliar en el futuro, añade más prefijos aquí.
    particle_names.update(
        re.findall(
            r"\b(aerosol_" + re.escape(spec_l) + r")\b",
            txt
        )
    )

    particle_names = sorted(particle_names)
    if not particle_names:
        return


    # 3) Elegir un "opt base" para duplicar:
    #    Preferimos uno que contenga "_case_" (tu formato actual), si no, el primero que haya.
    base_opt = None
    for f in opt_files:
        if "_case_" in f.name:
            base_opt = f
            break
    if base_opt is None:
        base_opt = opt_files[0]

    # 4) Crear copias faltantes con el nombre requerido por partícula
    for pname in particle_names:
        needed_name = f"opt_{pname}.dat"
        needed_path = dst_dir / needed_name
        if needed_path.is_file() and needed_path.stat().st_size > 0:
            continue  # ya existe

        # Duplicamos el base opt al nombre requerido
        if base_opt.is_file() and base_opt.stat().st_size > 0:
            shutil.copy2(base_opt, needed_path)



def _safe_stat(p: Path) -> str:
    try:
        return f"size={p.stat().st_size} bytes"
    except Exception:
        return "size=?"

def clean_disort_cache(artdeco_workdir: Path) -> None:
    """
    Evita el clásico: ImportError: bad magic number in 'disort'
    limpiando .pyc y __pycache__ relacionados con disort en rutas típicas.
    """
    candidates = [
        artdeco_workdir / "disort.pyc",
        artdeco_workdir / "input" / "disort.pyc",
    ]
    for c in candidates:
        if c.is_file():
            print(f"[PRE] Borrando {c}")
            c.unlink(missing_ok=True)

    # Borra disort*.pyc dentro de __pycache__ (si existe)
    for cache_dir in [artdeco_workdir / "__pycache__", artdeco_workdir / "input" / "__pycache__"]:
        if cache_dir.is_dir():
            for f in cache_dir.glob("disort*"):
                if f.is_file():
                    print(f"[PRE] Borrando {f}")
                    f.unlink(missing_ok=True)


def ensure_reference_disort_py(artdeco_workdir: Path) -> None:
    """
    Copia la plantilla disort.py al directorio ./input para que ARTDECO pueda importarla.
    """
    src = artdeco_workdir / "src" / "python" / "disort.py"
    dst_dir = artdeco_workdir / "input"
    dst_dir.mkdir(parents=True, exist_ok=True)
    dst = dst_dir / "disort.py"

    print(f"[PRE] DISORT src expected: {src} (exists={src.is_file()})")
    if src.is_file():
        print(f"[PRE] DISORT src {_safe_stat(src)}")

    if (not src.is_file()) or src.stat().st_size == 0:
        print(f"[PRE][ERROR] No existe o vacío: {src}")
        return

    shutil.copy2(src, dst)
    print(f"[PRE] Copiado -> {dst} ({_safe_stat(dst)})")

def ensure_reference_surface_sw(config_dir: Path, artdeco_workdir: Path, date_str: str) -> None:
    """
    Para SW, ARTDECO va a buscar (según surface.py / ArtdecoClass.py):
        ./lib/surface/surfalb_<Surface_nature>.dat

    En tu generación, Surface_nature = "<YYYYMMDDHH>_sw"
    y el fichero que generas en config es:
        surfalb_<YYYYMMDDHH>_sw.dat

    Así que copiamos exactamente ese nombre.
    """
    dst_dir = artdeco_workdir / "lib" / "surface"
    dst_dir.mkdir(parents=True, exist_ok=True)

    # Nombre correcto esperado por ARTDECO (coincide con Surface_nature del caso)
    kind = f"{date_str}_sw"
    dst_name = f"surfalb_{kind}.dat"
    dst = dst_dir / dst_name

    candidates = [
        config_dir / dst_name,           # lo que generas ahora (surfalb_YYYYMMDDHH_sw.dat)
        config_dir / "surfalb_case.dat", # fallback antiguo
        config_dir / f"surfalb_sw_{date_str}.dat",  # fallback por si existe el naming invertido
    ]

    src = next((p for p in candidates if p.is_file() and p.stat().st_size > 0), None)
    if not src:
        print(f"[PRE][ERROR] SW surfalb no encontrado en {config_dir}. Busqué: {[str(p) for p in candidates]}")
        return

    print(f"[PRE] SURF(SW) src: {src} (size={src.stat().st_size} bytes)")
    shutil.copy2(src, dst)
    print(f"[PRE] Copiado -> {dst} (size={dst.stat().st_size} bytes)")


def ensure_reference_atm_profile(config_dir: Path, artdeco_workdir: Path, date_str: str, spec: str) -> None:
    """
    Copia:
      config/atm_<date>_<spec>_ppmv.dat  ->  ARTDECO/lib/atm/reference/atm_<date>_<spec>_ppmv.dat
    """
    spec_l = spec.lower()
    profile = f"{date_str}_{spec_l}_ppmv"
    filename = f"atm_{profile}.dat"

    src = config_dir / filename
    dst_dir = artdeco_workdir / "lib" / "atm" / "reference"
    dst = dst_dir / filename

    print(f"[PRE] ATM src expected: {src} (exists={src.is_file()})")
    if src.is_file():
        print(f"[PRE] ATM src { _safe_stat(src) }")

    dst_dir.mkdir(parents=True, exist_ok=True)

    if (not src.is_file()) or src.stat().st_size == 0:
        print(f"[PRE][ERROR] No existe o vacío: {src}")
        return

    # Limpieza: evita que ARTDECO reutilice un "current" previo incompatible
    current_atm = artdeco_workdir / "lib" / "atm" / "atm_current_atm_ppmv.dat"
    if current_atm.is_file():
        print(f"[PRE] ATM limpiando current: {current_atm} ({_safe_stat(current_atm)})")
        current_atm.unlink(missing_ok=True)

    # Limpia el reference del mismo caso si existía
    if dst.is_file():
        print(f"[PRE] ATM limpiando reference: {dst} ({_safe_stat(dst)})")
        dst.unlink(missing_ok=True)

    shutil.copy2(src, dst)
    print(f"[PRE] Copiado -> {dst} ({_safe_stat(dst)})")

def parse_surface_parameters(surface_py: Path) -> Optional[Tuple[str, str]]:
    """
    Intenta extraer:
      Surface_parameters = ["lambert","X", ...]  o  ('lambert','X', ...)
    Devuelve (family, kind) en minúsculas, o None si no puede.
    """
    if not surface_py.is_file():
        return None

    txt = surface_py.read_text(encoding="utf-8", errors="ignore")

    # Busca asignación tipo lista/tupla con dos primeros strings
    m = re.search(
        r"Surface_parameters\s*=\s*[\[\(]\s*['\"]([^'\"]+)['\"]\s*,\s*['\"]([^'\"]+)['\"]",
        txt
    )
    if not m:
        return None

    fam = m.group(1).strip().lower()
    kind = m.group(2).strip().lower()
    return fam, kind

def ensure_reference_surface_if_needed(config_dir: Path, artdeco_workdir: Path, spec: str) -> None:
    """
    - En SW: si surface.py indica que necesita fichero (lambert + kind!=cste) copia surfalb_<kind>.dat
             o (brdf + kind!=ocean) copia surfbrdf_<kind>.dat
    - En LW: NO copia nada (según manual, el fichero de albedo solo existe en SW). :contentReference[oaicite:2]{index=2}
    """
    spec = spec.upper()
    if spec != "SW":
        return  # <- clave: LW no necesita surfalb_*.dat

    # Limpieza: evita contaminación entre casos SW
    dst_dir = artdeco_workdir / "lib" / "surface"
    dst_dir.mkdir(parents=True, exist_ok=True)
    for old in list(dst_dir.glob("surfalb_*_sw.dat")) + list(dst_dir.glob("surfbrdf_*_sw.dat")):
        if old.is_file():
            print(f"[PRE] SURF limpiando destino: {old} ({_safe_stat(old)})")
            old.unlink(missing_ok=True)

    surface_py = config_dir / "surface.py"
    parsed = parse_surface_parameters(surface_py)
    if not parsed:
        print(f"[PRE][WARN] No pude parsear Surface_parameters en {surface_py}. No copio surface libs.")
        return

    fam, kind = parsed

    if fam == "lambert":
        if kind == "cste":
            return  # no fichero requerido
        needed = f"surfalb_{kind}.dat"

    elif fam == "brdf":
        if kind == "ocean":
            return  # ocean BRDF no exige fichero según el check mostrado
        needed = f"surfbrdf_{kind}.dat"
    else:
        print(f"[PRE][WARN] Surface family desconocida '{fam}' en {surface_py}.")
        return

    # fuentes típicas (tu automatización puede llamarlo distinto)
    candidates = [
        config_dir / needed,
        config_dir / "surfalb_case.dat",  # algunos pipelines lo llaman así
        config_dir / "surfalb.dat",
    ]

    src = next((p for p in candidates if p.is_file() and p.stat().st_size > 0), None)
    if not src:
        print(f"[PRE][ERROR] No encuentro fichero de surface requerido ({needed}) en {config_dir}. Busqué: {[str(p) for p in candidates]}")
        return

    dst = dst_dir / needed
    print(f"[PRE] SURF src: {src} ({_safe_stat(src)})")
    shutil.copy2(src, dst)
    print(f"[PRE] Copiado -> {dst} ({_safe_stat(dst)})")


def clean_case_artdeco_state(artdeco_workdir: Path, code: str, spec: str, date_str: str) -> None:
    """
    Limpia inputs/outputs generados por ARTDECO para evitar reutilización entre SW y LW
    y entre ejecuciones del mismo caso.
    """
    spec_u = spec.upper()

    # 1) Limpia input del caso dentro del workdir ARTDECO (evita que reutilice un *_artdeco_in.dat viejo)
    in_case_dir = artdeco_workdir / "input" / code / spec_u / f"{spec_u}_{date_str}"
    in_case_file = artdeco_workdir / "input" / code / spec_u / f"{spec_u}_{date_str}_artdeco_in.dat"

    if in_case_file.is_file():
        print(f"[PRE] INPUT limpiando fichero caso: {in_case_file} ({_safe_stat(in_case_file)})")
        in_case_file.unlink(missing_ok=True)

    if in_case_dir.is_dir():
        print(f"[PRE] INPUT limpiando carpeta caso: {in_case_dir}")
        shutil.rmtree(in_case_dir, ignore_errors=True)

    # 2) Limpia outputs del caso (ARTDECO escribe en /out/<code>/<spec>/<spec>_<date>/)
    out_case_dir = artdeco_workdir / "out" / code / spec_u / f"{spec_u}_{date_str}"
    if out_case_dir.is_dir():
        print(f"[PRE] OUT limpiando carpeta caso: {out_case_dir}")
        shutil.rmtree(out_case_dir, ignore_errors=True)


def read_dates_file(dates_file: Path):
    """
    dates_ARTDECO.txt:
        CODE
        NCASES
        YYYYMMDDHH
        ...
    """
    if not dates_file.is_file():
        raise FileNotFoundError(f"No existe {dates_file}")

    lines = [ln.strip() for ln in dates_file.read_text().splitlines() if ln.strip()]
    if len(lines) < 2:
        raise ValueError("dates_ARTDECO.txt tiene menos de 2 líneas útiles.")

    code = lines[0].upper()
    try:
        n_cases = int(lines[1])
    except ValueError:
        raise ValueError("Segunda línea de dates_ARTDECO.txt debe ser un entero (número de casos).")

    dates = lines[2:]
    if len(dates) != n_cases:
        raise ValueError(f"Número de fechas ({len(dates)}) distinto de NCASES declarado ({n_cases}).")

    return code, dates

def build_config_dir(code: str, spec: str, date_str: str) -> Path:
    spec = spec.upper()
    if spec not in ("SW", "LW"):
        raise ValueError("spec debe ser 'SW' o 'LW'")
    return INPUTS_ROOT / code / spec / f"{spec}_{date_str}" / "config"

def run_artdeco_for_case(config_dir: Path, date_str: str, spec: str) -> None:
    if not config_dir.is_dir():
        raise FileNotFoundError(f"La carpeta de configuración no existe: {config_dir}")

    workdir = ARTDECO_ROOT
    (workdir / "input").mkdir(parents=True, exist_ok=True)

    # Deriva code desde el path del config: /APP/INPUTS/<CODE>/<SPEC>/<SPEC>_<DATE>/config
    code = config_dir.parents[2].name.upper()
    spec = spec.upper()

    clean_case_artdeco_state(workdir, code, spec, date_str)

    clean_disort_cache(workdir)
    ensure_reference_disort_py(workdir)

    ensure_reference_atm_profile(config_dir, workdir, date_str, spec)
    ensure_reference_opt_files(config_dir, workdir, spec)

    if spec.upper() == "SW":
        ensure_reference_surface_sw(config_dir, workdir, date_str)


    cmd = ["python3", str(ARTDECO_RUNNER), "execute", str(config_dir)]
    subprocess.run(cmd, check=True, cwd=str(workdir))


def move_outputs(code: str, spec: str, date_str: str):
    spec = spec.upper()
    code = code.upper()

    # Origen real: /APP/ARTDECO-1.2.0/out/<CODE>/<SPEC>/<SPEC>_<DATE>/
    src_dir = ARTDECO_ROOT / "out" / code / spec / f"{spec}_{date_str}"
    if not src_dir.is_dir():
        print(f"[WARN] No existe carpeta de outputs de ARTDECO para {spec}: {src_dir}")
        return

    dst_dir = OUTPUTS_MOUNT / code / spec / f"{spec}_{date_str}"

    # Limpia destino para evitar mezclar outputs viejos con nuevos
    if dst_dir.is_dir():
        shutil.rmtree(dst_dir, ignore_errors=True)

    dst_dir.parent.mkdir(parents=True, exist_ok=True)

    # Copia TODO el árbol (incluye subcarpetas como log/)
    shutil.copytree(src_dir, dst_dir)

    # Limpia origen del caso (deja /out limpio)
    shutil.rmtree(src_dir, ignore_errors=True)


def main():
    # Permite que la GUI fuerce ejecutar solo SW o solo LW:
    #   ARTDECO_SPECS=SW
    #   ARTDECO_SPECS=LW
    # Si no se define, ejecuta ambos (comportamiento antiguo).
    specs_env = os.getenv("ARTDECO_SPECS", "SW,LW")
    raw = [s.strip().upper() for s in re.split(r"[,\s]+", specs_env) if s.strip()]
    specs = [s for s in raw if s in ("SW", "LW")]
    if not specs:
        specs = ["SW", "LW"]

    code, dates = read_dates_file(DATES_FILE)

    print(f"Código de escena: {code}")
    print(f"Nº de casos: {len(dates)}")
    print("Fechas:", ", ".join(dates))
    print("Specs:", ", ".join(specs))

    for date_str in dates:
        print("\n--------------------------------------")
        print(f"Procesando caso {date_str}")
        print("--------------------------------------\n")

        for spec in specs:
            config_dir = build_config_dir(code, spec, date_str)

            if not config_dir.is_dir():
                print(f"[INFO] No existe configuración para {spec} en {config_dir}, se omite.")
                continue

            try:
                run_artdeco_for_case(config_dir, date_str, spec)
                move_outputs(code, spec, date_str)
            except subprocess.CalledProcessError as e:
                print(f"[ERROR] Falló ARTDECO en {code}/{spec}/{date_str}: {e}")
                continue
            except Exception as e:
                print(f"[ERROR] Error inesperado en {code}/{spec}/{date_str}: {e}")
                continue

    print("\n✅ Batch terminado (con posibles errores por caso; revisa logs).")


if __name__ == "__main__":
    main()
