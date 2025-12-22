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
    Para SW, ARTDECO va a buscar (según tu surface.py actual):
        ./lib/surface/surfalb_sw_<date_str>.dat

    Así que copiamos desde el config del caso hacia lib/surface con ese nombre exacto.
    """
    dst_dir = artdeco_workdir / "lib" / "surface"
    dst_dir.mkdir(parents=True, exist_ok=True)

    dst_name = f"surfalb_sw_{date_str}.dat"
    dst = dst_dir / dst_name

    candidates = [
        config_dir / dst_name,          # lo que tú generas ahora
        config_dir / "surfalb_case.dat" # fallback (manual SW)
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

    surface_py = config_dir / "surface.py"
    parsed = parse_surface_parameters(surface_py)
    if not parsed:
        print(f"[PRE][WARN] No pude parsear Surface_parameters en {surface_py}. No copio surface libs.")
        return

    fam, kind = parsed

    dst_dir = artdeco_workdir / "lib" / "surface"
    dst_dir.mkdir(parents=True, exist_ok=True)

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

    clean_disort_cache(workdir)
    ensure_reference_disort_py(workdir)

    ensure_reference_atm_profile(config_dir, workdir, date_str, spec)

    if spec.upper() == "SW":
        ensure_reference_surface_if_needed(config_dir, workdir, spec)

    cmd = ["python3", str(ARTDECO_RUNNER), "execute", str(config_dir)]
    subprocess.run(cmd, check=True, cwd=str(workdir))



def move_outputs(code: str, spec: str, date_str: str):
    spec = spec.upper()

    # Por si ARTDECO no crea la carpeta, la dejamos lista (no molesta)
    (ARTDECO_OUTPUTS_ROOT / spec).mkdir(parents=True, exist_ok=True)

    src_dir = ARTDECO_OUTPUTS_ROOT / spec
    if not src_dir.is_dir():
        print(f"[WARN] No existe carpeta de outputs de ARTDECO para {spec}: {src_dir}")
        return

    dst_dir = OUTPUTS_MOUNT / code / spec / f"{spec}_{date_str}"
    dst_dir.mkdir(parents=True, exist_ok=True)

    files = list(src_dir.glob("*"))
    if not files:
        print(f"[WARN] No hay archivos de salida que mover en {src_dir}")
        return

    print(f"Moviendo salidas de {src_dir} -> {dst_dir}")
    for f in files:
        dst = dst_dir / f.name
        print(f"  {f.name} -> {dst}")
        shutil.move(str(f), str(dst))

def main():
    code, dates = read_dates_file(DATES_FILE)
    print(f"Código de escena: {code}")
    print(f"Nº de casos: {len(dates)}")
    print("Fechas:", ", ".join(dates))

    for date_str in dates:
        print("\n--------------------------------------")
        print(f"Procesando caso {date_str}")
        print("--------------------------------------\n")

        for spec in ("SW", "LW"):
            config_dir = build_config_dir(code, spec, date_str)

            if not config_dir.is_dir():
                print(f"[INFO] No existe configuración para {spec} en {config_dir}, se omite.")
                continue

            try:
                run_artdeco_for_case(config_dir, date_str, spec)
                move_outputs(code, spec, date_str)
            except subprocess.CalledProcessError as e:
                print(f"[ERROR] Falló ARTDECO en {code}/{spec}/{date_str}: {e}")
                # seguimos con el siguiente (no abortar todo el batch)
                continue
            except Exception as e:
                print(f"[ERROR] Error inesperado en {code}/{spec}/{date_str}: {e}")
                continue

    print("\n✅ Batch terminado (con posibles errores por caso; revisa logs).")

if __name__ == "__main__":
    main()
