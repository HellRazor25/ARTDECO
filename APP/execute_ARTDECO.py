#!/usr/bin/env python3
import ast
import math
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional, Tuple

# --- CONFIGURACIÓN BÁSICA (ajusta rutas si lo necesitas) ---

APP_ROOT = Path(os.getenv("ARTDECO_APP_ROOT", str(Path(__file__).resolve().parent))).resolve()
INPUTS_ROOT = APP_ROOT / "INPUTS"
ARTDECO_ROOT = APP_ROOT / "ARTDECO-1.2.0"
ARTDECO_RUNNER = ARTDECO_ROOT / "Artdeco.py"
ARTDECO_OUTPUTS_ROOT = ARTDECO_ROOT / "OUTPUTS"
OUTPUTS_MOUNT = APP_ROOT / "OUTPUTS"
DATES_FILE = Path(os.getenv("ARTDECO_DATES_FILE", str(APP_ROOT / "dates_ARTDECO.txt"))).resolve()


# -----------------------------
# Helpers de pre-flight
# -----------------------------
def ensure_reference_opt_files(config_dir: Path, artdeco_workdir: Path, spec: str) -> None:
    """Copia la óptica exacta de cada partícula y rechaza propiedades inválidas.

    Dos capas pueden compartir un nombre óptico si así lo declara Particle_option.
    Un fichero de nube nunca sustituye un aerosol ni otra nube por coincidencia
    de sufijos. Los casos deben regenerarse si les faltan referencias.
    """
    if not case_main_value(config_dir, "With_particles", True):
        return
    particles = case_main_value(config_dir, "Particle_option", None, "particles.py")
    if not isinstance(particles, (list, tuple)) or not particles:
        raise ValueError(f"Particle_option vacío o no literal: {config_dir / 'particles.py'}")

    files = {}
    for particle in particles:
        if not isinstance(particle, (list, tuple)) or len(particle) < 6:
            raise ValueError(f"Definición de partícula incompleta: {particle!r}")
        name = particle[0]
        if not isinstance(name, str) or Path(name).name != name or not name:
            raise ValueError(f"Nombre de partícula inválido: {name!r}")
        tau = float(particle[4])
        if not math.isfinite(tau) or tau < 0:
            raise ValueError(f"Profundidad óptica negativa o no finita para {name}: {tau}")
        if any(not math.isfinite(float(value)) for value in particle[6:]):
            raise ValueError(f"Geometría de partícula no finita: {name}")
        prefix = "betal" if particle[1] else "opt"
        src = config_dir / f"{prefix}_{name}.dat"
        dst = artdeco_workdir / "lib" / prefix / src.name
        if not src.is_file() or src.stat().st_size == 0:
            if spec.upper() == "LW" and name == "aerosol_lw" and dst.is_file() and dst.stat().st_size:
                src = dst
            else:
                raise FileNotFoundError(f"Falta la óptica referenciada por {name}: {src}. "
                                        "Para aerosoles LW proporciona opt_aerosol_lw.dat original; "
                                        "para óptica por capa regenera los inputs.")
        files[src] = dst

        # Los ficheros H-G generados tienen una fila de cinco columnas por lambda.
        if particle[3] and not particle[1]:
            lines = src.read_text(encoding="utf-8").splitlines()
            marker = next((i for i, line in enumerate(lines)
                           if "number of wavelengths" in line.lower()), None)
            if marker is None:
                raise ValueError(f"Falta el número de longitudes de onda: {src}")
            content = [line.strip() for line in lines[marker + 1:]
                       if line.strip() and not line.lstrip().startswith("#")]
            count = int(content[0])
            rows = [list(map(float, line.split())) for line in content[1:]]
            if count < 2 or len(rows) != count or any(len(row) != 5 for row in rows):
                raise ValueError(f"Tabla óptica H-G incompleta: {src}")
            last_lambda = 0.0
            for wavelength, nteta, extinction, ssa, asymmetry in rows:
                if not all(math.isfinite(value) for value in (wavelength, nteta, extinction, ssa, asymmetry)):
                    raise ValueError(f"NaN/Inf en la óptica: {src}")
                if wavelength <= last_lambda or nteta < 2 or extinction <= 0:
                    raise ValueError(f"Longitud de onda, muestreo o extinción inválida: {src}")
                if not 0 <= ssa <= 1 or not -1 < asymmetry < 1:
                    raise ValueError(f"SSA/g fuera del rango físico: {src}")
                last_lambda = wavelength
            if not rows[0][0] <= 0.55 <= rows[-1][0]:
                raise ValueError(f"La óptica no cubre 550 nm, referencia de la opacidad: {src}")

    for src, dst in files.items():
        dst.parent.mkdir(parents=True, exist_ok=True)
        if src.resolve() != dst.resolve():
            shutil.copy2(src, dst)
        print(f"[PRE] Óptica referenciada: {src.name}")



def _safe_stat(p: Path) -> str:
    try:
        return f"size={p.stat().st_size} bytes"
    except Exception:
        return "size=?"

def clean_config_cache(artdeco_workdir: Path, config_dir: Optional[Path] = None) -> None:
    """Evita importar bytecode de otro caso con igual tamaño y segundo de copia.

    El driver sustituye input/*.py, pero Python puede reutilizar sus .pyc.
    Incluye módulos de casos anteriores y otros solvers, sin borrar la caché
    de los módulos del motor que viven en src/python.
    """
    modules = {"main", "mono", "kdis", "disort", "doad", "mcrad1d",
               "atmosphere", "geometrics", "surface", "particles"}
    for source_dir in (artdeco_workdir / "input", config_dir):
        if source_dir is not None and source_dir.is_dir():
            modules.update(source.stem for source in source_dir.glob("*.py"))
    for directory in (artdeco_workdir, artdeco_workdir / "input"):
        candidates = [directory / f"{name}{suffix}"
                      for name in modules for suffix in (".pyc", ".pyo")]
        cache_dir = directory / "__pycache__"
        if cache_dir.is_dir():
            candidates.extend(cache for cache in cache_dir.glob("*.pyc")
                              if cache.name.split(".", 1)[0] in modules)
        for cache in candidates:
            if cache.is_file():
                print(f"[PRE] Borrando {cache}")
                cache.unlink(missing_ok=True)


def clean_disort_cache(artdeco_workdir: Path) -> None:
    """Compatibilidad con callers anteriores; limpia toda la configuración."""
    clean_config_cache(artdeco_workdir)


def ensure_reference_disort_py(artdeco_workdir: Path) -> None:
    """
    Copia la plantilla disort.py al directorio ./input para que ARTDECO pueda importarla.
    """
    candidates = [
        artdeco_workdir / "config" / "reference" / "disort.py",
        artdeco_workdir / "src" / "python" / "disort.py",
    ]
    src = next((p for p in candidates if p.is_file() and p.stat().st_size > 0), None)
    if src is None:
        raise FileNotFoundError(f"No existe una plantilla DISORT válida: {candidates}")
    dst_dir = artdeco_workdir / "input"
    dst_dir.mkdir(parents=True, exist_ok=True)
    dst = dst_dir / "disort.py"

    print(f"[PRE] DISORT src: {src} ({_safe_stat(src)})")

    shutil.copy2(src, dst)
    print(f"[PRE] Copiado -> {dst} ({_safe_stat(dst)})")

def ensure_reference_surface_sw(config_dir: Path, artdeco_workdir: Path, date_str: str) -> None:
    """Copia la superficie SW que indica surface.py."""
    ensure_reference_surface_if_needed(config_dir, artdeco_workdir, "SW")


def ensure_reference_atm_profile(config_dir: Path, artdeco_workdir: Path, date_str: str, spec: str) -> None:
    """Usa el radiosondeo del caso o la atmósfera estándar ya incluida.

    La referencia afgl_us62 contiene densidades moleculares, por eso su selector
    Atmosphere_in_ppmv debe ser False. Nunca se recupera un radiosondeo de otra
    ejecución al faltar el fichero de la fecha.
    """
    if not case_main_value(config_dir, "With_atmosphere", True):
        return
    profile = case_main_value(config_dir, "Atmospheric_profile", None, "atmosphere.py")
    if not isinstance(profile, str) or Path(profile).name != profile:
        raise ValueError(f"Atmospheric_profile inválido: {config_dir / 'atmosphere.py'}")
    filename = f"atm_{profile}.dat"
    src = config_dir / filename
    dst = artdeco_workdir / "lib" / "atm" / "reference" / filename
    if not src.is_file() or src.stat().st_size == 0:
        standard_profile = "afgl_us62"
        standard_file = artdeco_workdir / "lib" / "atm" / "reference" / f"atm_{standard_profile}.dat"
        if not standard_file.is_file() or not standard_file.stat().st_size:
            raise FileNotFoundError(f"Falta el radiosondeo {src} y la atmósfera estándar {standard_file}")
        atmosphere_py = config_dir / "atmosphere.py"
        text = atmosphere_py.read_text(encoding="utf-8")
        for name, value in (("Atmospheric_profile", repr(standard_profile)), ("Atmosphere_in_ppmv", "False")):
            pattern = rf"(?m)^{name}\s*=.*$"
            if re.search(pattern, text):
                text = re.sub(pattern, lambda match: f"{name} = {value}", text)
            else:
                text += f"\n{name} = {value}\n"
        if profile != standard_profile:
            text += (f"\n# Perfil atmosférico fechado opcional ausente: {filename}\n"
                     "# Se lee atm_afgl_us62.dat existente en densidades cm^-3.\n")
        atmosphere_py.write_text(text, encoding="utf-8")
        (artdeco_workdir / "lib" / "atm" / "atm_current_atm_ppmv.dat").unlink(missing_ok=True)
        print(f"[PRE] ATM: sin perfil de radiosondeo; se usa {standard_file} (densidades moleculares).")
        return
    dst.parent.mkdir(parents=True, exist_ok=True)
    (artdeco_workdir / "lib" / "atm" / "atm_current_atm_ppmv.dat").unlink(missing_ok=True)
    shutil.copy2(src, dst)
    print(f"[PRE] ATM: {src} ({_safe_stat(src)})")


def parse_surface_parameters(surface_py: Path) -> Optional[Tuple[str, str]]:
    """Lee Surface_parameters literal sin ejecutar la configuración."""
    parameters = case_main_value(surface_py.parent, "Surface_parameters", None, surface_py.name)
    if parameters is None and surface_py.is_file():
        # Las plantillas ARTDECO declaran la lista dentro de BasicParameters().
        tree = ast.parse(surface_py.read_text(encoding="utf-8"))
        for function in tree.body:
            if isinstance(function, ast.FunctionDef) and function.name == "BasicParameters":
                for node in function.body:
                    if isinstance(node, ast.Assign) and any(
                            isinstance(target, ast.Name) and target.id == "Surface_parameters"
                            for target in node.targets):
                        try:
                            parameters = ast.literal_eval(node.value)
                        except ValueError:
                            # Plantilla de referencia: [Surface_type, Surface_nature].
                            parameters = [case_main_value(surface_py.parent, "Surface_type", None, surface_py.name),
                                          case_main_value(surface_py.parent, "Surface_nature", None, surface_py.name)]
    if not isinstance(parameters, (list, tuple)) or len(parameters) < 2:
        return None
    if not all(isinstance(value, str) for value in parameters[:2]):
        return None
    return str(parameters[0]).lower(), str(parameters[1])


def ensure_reference_surface_if_needed(config_dir: Path, artdeco_workdir: Path, spec: str) -> None:
    """Copia la referencia Lambert/BRDF exacta; LW no requiere albedo SW."""
    if spec.upper() != "SW":
        return
    if case_main_value(config_dir, "RTE_solver", "disort") == "none":
        return
    parsed = parse_surface_parameters(config_dir / "surface.py")
    if parsed is None:
        raise ValueError(f"No puedo leer Surface_parameters: {config_dir / 'surface.py'}")
    family, kind = parsed
    if (family, kind) in (("lambert", "cste"), ("brdf", "ocean")):
        return
    if family not in ("lambert", "brdf") or Path(kind).name != kind:
        raise ValueError(f"Surface_parameters inválido: {(family, kind)!r}")
    prefix = "surfalb" if family == "lambert" else "surfbrdf"
    src = config_dir / f"{prefix}_{kind}.dat"
    if not src.is_file() or src.stat().st_size == 0:
        raise FileNotFoundError(f"Falta la superficie referenciada: {src}")
    dst = artdeco_workdir / "lib" / "surface" / src.name
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)
    print(f"[PRE] SURF: {src} ({_safe_stat(src)})")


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
    if code not in ("GAC", "AER", "CLD", "GAS"):
        raise ValueError("Código de escena debe ser GAC, AER, CLD o GAS.")
    try:
        n_cases = int(lines[1])
    except ValueError:
        raise ValueError("Segunda línea de dates_ARTDECO.txt debe ser un entero (número de casos).")

    dates = lines[2:]
    if n_cases < 1:
        raise ValueError("Debe haber al menos un caso para ejecutar.")
    if len(dates) != n_cases:
        raise ValueError(f"Número de fechas ({len(dates)}) distinto de NCASES declarado ({n_cases}).")
    for date_str in dates:
        if not re.fullmatch(r"\d{10}", date_str):
            raise ValueError(f"Fecha debe tener formato YYYYMMDDHH: {date_str!r}")
        datetime.strptime(date_str, "%Y%m%d%H")
    if len(set(dates)) != len(dates):
        raise ValueError("Las fechas del lote no deben repetirse.")

    return code, dates

def build_config_dir(code: str, spec: str, date_str: str) -> Path:
    spec = spec.upper()
    if spec not in ("SW", "LW"):
        raise ValueError("spec debe ser 'SW' o 'LW'")
    return INPUTS_ROOT / code / spec / f"{spec}_{date_str}" / "config"

def case_main_value(config_dir: Path, name: str, default, filename: str = "main.py"):
    """Lee valores literales de una configuración sin importarla ni ejecutarla."""
    main_py = config_dir / filename
    if main_py.is_file():
        for node in ast.parse(main_py.read_text(encoding="utf-8")).body:
            if isinstance(node, ast.Assign) and any(
                isinstance(target, ast.Name) and target.id == name
                for target in node.targets
            ):
                return ast.literal_eval(node.value)
    return default


def _fortran_float(token: str) -> float:
    """Acepta exponentes E/D y exponentes Fortran que omiten la letra E."""
    normalized = token.replace("D", "E").replace("d", "e")
    if re.fullmatch(r"[+-]?(?:\d+\.\d*|\.\d+)[+-]\d{2,}", normalized):
        normalized = re.sub(r"([+-]\d{2,})$", r"e\1", normalized)
    return float(normalized)


def validate_ascii_output(path: Path, min_columns: int = 2) -> None:
    """Comprueba datos numéricos; ignora comentarios y etiquetas de los modelos."""
    data_rows = 0
    with path.open(encoding="utf-8") as stream:
        for line_number, line in enumerate(stream, start=1):
            tokens = line.partition("#")[0].split()
            if not tokens:
                continue
            try:
                values = [_fortran_float(token) for token in tokens
                          if not re.fullmatch(r"\*+", token)]
            except ValueError:
                # Betal y propiedades ópticas contienen etiquetas como "dm".
                continue
            # Los campos desbordados se escriben como asteriscos en Fortran.
            if len(values) != len(tokens):
                raise RuntimeError(f"Desbordamiento numérico en {path}:{line_number}")
            if not all(math.isfinite(value) for value in values):
                raise RuntimeError(f"NaN/Inf en los resultados {path}:{line_number}")
            if len(values) >= min_columns:
                data_rows += 1
    if not data_rows:
        raise RuntimeError(f"ARTDECO no generó filas de resultados en {path}")


def validate_case_outputs(config_dir: Path, output_dir: Path) -> None:
    """Valida las tablas ASCII que ARTDECO conserva en todos los formatos.

    WRITE_DATA escribe flujos diferentes en mono/kdis y omite heating/warming
    cuando hay filtros instrumentales. Con RTE_solver=none los cálculos de
    óptica pueden actualizar la biblioteca sin escribir una tabla en out/.
    Se revisan solo resultados directos, nunca los inputs archivados en config/.
    """
    if not output_dir.is_dir():
        raise RuntimeError(f"ARTDECO no generó su directorio de resultados: {output_dir}")
    solver = case_main_value(config_dir, "RTE_solver", "disort")
    mode = case_main_value(config_dir, "Mode", "kdis")
    required = {}
    if solver != "none":
        if mode == "mono":
            required["Flux"] = 5
        else:
            required.update({"Incoming_radiation_flux": 2, "Kdis_bands_flux": 5})
            filters = case_main_value(config_dir, "Instrumental_filters_list", [], "kdis.py")
            if filters:
                required.update({f"Integrated_flux_{name}": 5 for name in filters})
            else:
                required.update({"Integrated_flux": 5, "Warming_rate": 3,
                                 "Net_radiative_heating_rate": 3})
        if solver == "disort" and case_main_value(config_dir, "Compute_radiance", False, "disort.py"):
            required["Upward_radiance"] = 6
            if case_main_value(config_dir, "Print_downward_radiance", False, "disort.py"):
                required["Downward_radiance"] = 6
    expected = {f"ARTDECO_{name}.dat": columns for name, columns in required.items()}
    for filename in expected:
        if not (output_dir / filename).is_file():
            raise RuntimeError(f"ARTDECO no generó el resultado requerido: {output_dir / filename}")
    for path in sorted(output_dir.glob("*.dat")):
        validate_ascii_output(path, expected.get(path.name, 2))


def run_artdeco_for_case(config_dir: Path, date_str: str, spec: str) -> None:
    workdir = ARTDECO_ROOT
    code = config_dir.parents[2].name.upper()
    spec = spec.upper()
    if not config_dir.is_dir():
        raise FileNotFoundError(f"La carpeta de configuración no existe: {config_dir}")

    if code in ("GAC", "AER"):
        from mplnet import get_mplnet_available_dates, validate_local_mplnet_file
        target_day = datetime.strptime(date_str, "%Y%m%d%H").date()
        local_file = os.getenv("ARTDECO_MPLNET_FILE")
        if local_file is not None:
            if not local_file.strip():
                raise ValueError("ARTDECO_MPLNET_FILE debe indicar un NetCDF local válido.")
            source = validate_local_mplnet_file(local_file, target_day)
            print(f"[PRE] MPLNET: archivo local verificado para {target_day}: {source}")
        else:
            available = get_mplnet_available_dates(
                site="Barcelona", version="V3", level="L1", product="AER", var="extinction")
            if target_day not in available:
                raise ValueError(f"MPLNET Barcelona no tiene extinction disponible para {date_str[:8]} "
                                 "en los últimos 5 años consultados; selecciona un día del calendario disponible.")
            print(f"[PRE] MPLNET: disponibilidad confirmada para {date_str[:8]}")

    expected_case = f"{code}/{spec}/{spec}_{date_str}"
    for key in ("Prefix_of_input_files", "Output_directory"):
        if case_main_value(config_dir, key, expected_case) != expected_case:
            raise ValueError(f"{key} debe coincidir con el caso {expected_case}: {config_dir / 'main.py'}")

    clean_case_artdeco_state(workdir, code, spec, date_str)

    # El driver usa open()/os.mkdir() sin crear los padres del caso.
    (workdir / "input" / code / spec).mkdir(parents=True, exist_ok=True)
    (workdir / "out" / code / spec).mkdir(parents=True, exist_ok=True)
    clean_config_cache(workdir, config_dir)
    if case_main_value(config_dir, "RTE_solver", "disort") == "disort":
        ensure_reference_disort_py(workdir)
    ensure_reference_atm_profile(config_dir, workdir, date_str, spec)
    ensure_reference_opt_files(config_dir, workdir, spec)
    if spec == "SW":
        ensure_reference_surface_sw(config_dir, workdir, date_str)

    cmd = [sys.executable, str(ARTDECO_RUNNER), "execute", str(config_dir)]
    result = subprocess.run(cmd, cwd=str(workdir), stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    runner_log = workdir / "execute_ARTDECO.log"
    runner_log.write_text(result.stdout or "", encoding="utf-8")
    if result.stdout:
        print(result.stdout, end="")
    result.check_returncode()

    # Fortran STOP puede devolver 0 aunque ARTDECO haya abortado.
    log_path = workdir / str(case_main_value(config_dir, "Log_file", "logfile.txt"))
    if not log_path.is_file():
        raise RuntimeError(f"ARTDECO no generó su log: {log_path}")
    log_text = log_path.read_text(encoding="utf-8", errors="replace")
    fatal = re.search(r"\bERROR\b|\bFATAL\b|Fortran runtime error|\bNaN\b", log_text,
                      flags=re.IGNORECASE)
    if fatal:
        raise RuntimeError(f"ARTDECO informa un error en {log_path}")
    if case_main_value(config_dir, "Verbose", True) and "Exit ARTDECO OK" not in log_text:
        raise RuntimeError(f"ARTDECO terminó sin confirmar 'Exit ARTDECO OK': {log_path}")
    validate_case_outputs(config_dir, workdir / "out" / expected_case)


def move_outputs(code: str, spec: str, date_str: str, log_path: Path,
                 config_dir: Optional[Path] = None, started_at: Optional[float] = None):
    """Exporta logs y configuración incluso al fallar; archiva cada ejecución."""
    spec = spec.upper()
    code = code.upper()
    src_dir = ARTDECO_ROOT / "out" / code / spec / f"{spec}_{date_str}"
    dst_dir = OUTPUTS_MOUNT / code / spec / f"{spec}_{date_str}"
    archive_root = OUTPUTS_MOUNT / code / spec / "runs" / f"{spec}_{date_str}"
    archive_root.mkdir(parents=True, exist_ok=True)
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    if dst_dir.is_dir():
        # Conserva también la última salida generada antes de disponer de historial.
        if not any(archive_root.iterdir()):
            shutil.copytree(dst_dir, archive_root / f"previous_{run_id}")
        shutil.rmtree(dst_dir)
    dst_dir.parent.mkdir(parents=True, exist_ok=True)
    fresh_output = src_dir.is_dir() and (started_at is None or src_dir.stat().st_mtime >= started_at)
    if fresh_output:
        shutil.copytree(src_dir, dst_dir)
    # Conserva también opt_*.dat, atm_*.dat y surfalb_*.dat para reproducir el caso.
    if config_dir is not None and config_dir.is_dir():
        shutil.copytree(config_dir, dst_dir / "config", dirs_exist_ok=True)
        # Conserva las referencias compartidas que no se generan por fecha.
        # La copia permite comprobar exactamente qué estándar/óptica se leyó.
        shared_files = []
        try:
            profile = case_main_value(config_dir, "Atmospheric_profile", None, "atmosphere.py")
            particles = case_main_value(config_dir, "Particle_option", [], "particles.py")
        except (SyntaxError, ValueError, TypeError):
            # Una configuración mal formada también debe conservar sus logs.
            profile, particles = None, []
        if profile == "afgl_us62":
            shared_files.append(ARTDECO_ROOT / "lib" / "atm" / "reference" / "atm_afgl_us62.dat")
        if isinstance(particles, (list, tuple)) and any(
            isinstance(particle, (list, tuple)) and particle and particle[0] == "aerosol_lw"
            for particle in particles
        ) and not (config_dir / "opt_aerosol_lw.dat").is_file():
            shared_files.append(ARTDECO_ROOT / "lib" / "opt" / "opt_aerosol_lw.dat")
        for source in shared_files:
            if source.is_file():
                reference_dir = dst_dir / "config" / "reference"
                reference_dir.mkdir(exist_ok=True)
                shutil.copy2(source, reference_dir / source.name)
    log_dir = dst_dir / "log"
    log_dir.mkdir(parents=True, exist_ok=True)
    if log_path.is_file() and (started_at is None or log_path.stat().st_mtime >= started_at):
        shutil.copy2(log_path, log_dir / log_path.name)
    runner_log = ARTDECO_ROOT / "execute_ARTDECO.log"
    if runner_log.is_file():
        shutil.copy2(runner_log, log_dir / "runner.log")
    shutil.copytree(dst_dir, archive_root / run_id)
    print(f"[LOG] Ejecución conservada en {archive_root / run_id}")
    if fresh_output:
        shutil.rmtree(src_dir)


def main():
    # Permite que la GUI fuerce ejecutar solo SW o solo LW:
    #   ARTDECO_SPECS=SW
    #   ARTDECO_SPECS=LW
    # Sin selección explícita, ejecuta las configuraciones que existen.
    specs_explicit = "ARTDECO_SPECS" in os.environ
    specs_env = os.getenv("ARTDECO_SPECS", "SW,LW")
    raw = [s.strip().upper() for s in re.split(r"[,\s]+", specs_env) if s.strip()]
    if not raw or any(s not in ("SW", "LW") for s in raw):
        raise ValueError("ARTDECO_SPECS debe contener SW, LW o SW,LW.")
    specs = list(dict.fromkeys(raw))

    code, dates = read_dates_file(DATES_FILE)

    print(f"Código de escena: {code}")
    print(f"Nº de casos: {len(dates)}")
    print("Fechas:", ", ".join(dates))
    print("Specs:", ", ".join(specs))

    failed_cases = 0
    for date_str in dates:
        print(f"\nProcesando caso {date_str}")
        if not specs_explicit and not any(build_config_dir(code, spec, date_str).is_dir() for spec in specs):
            failed_cases += 1
            print(f"[ERROR] No existen inputs para {code}/{date_str}.")
        for spec in specs:
            config_dir = build_config_dir(code, spec, date_str)
            if not specs_explicit and not config_dir.is_dir():
                continue
            started_at = datetime.now(timezone.utc).timestamp()
            log_path = ARTDECO_ROOT / "logfile.txt"
            runner_log = ARTDECO_ROOT / "execute_ARTDECO.log"
            runner_log.unlink(missing_ok=True)
            try:
                log_name = case_main_value(config_dir, "Log_file", "logfile.txt")
                if not isinstance(log_name, str) or Path(log_name).name != log_name or not log_name:
                    raise ValueError("Log_file debe ser un nombre de archivo sin directorios.")
                log_path = ARTDECO_ROOT / log_name
                log_path.unlink(missing_ok=True)
                run_artdeco_for_case(config_dir, date_str, spec)
            except Exception as e:
                failed_cases += 1
                message = f"[ERROR] Falló ARTDECO en {code}/{spec}/{date_str}: {e}"
                print(message)
                runner_log.parent.mkdir(parents=True, exist_ok=True)
                with runner_log.open("a", encoding="utf-8") as output:
                    output.write(message + "\n")
            finally:
                try:
                    move_outputs(code, spec, date_str, log_path, config_dir, started_at)
                except Exception as e:
                    failed_cases += 1
                    print(f"[ERROR] No se pudieron exportar los logs de {code}/{spec}/{date_str}: {e}")

    print(f"\nBatch terminado. Casos/operaciones fallidos: {failed_cases}.")
    return 1 if failed_cases else 0


if __name__ == "__main__":
    sys.exit(main())
