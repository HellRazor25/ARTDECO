#!/usr/bin/env python3
import ast
import hashlib
import uuid
import json
import tempfile
import signal
import math
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path, PureWindowsPath
from typing import Optional, Tuple

# --- CONFIGURACIÓN BÁSICA (ajusta rutas si lo necesitas) ---

APP_ROOT = Path(
    os.getenv("ARTDECO_APP_ROOT", str(Path(__file__).resolve().parent))
).resolve()
INPUTS_ROOT = APP_ROOT / "INPUTS"
ARTDECO_ROOT = APP_ROOT / "ARTDECO-1.2.0"
ARTDECO_RUNNER = ARTDECO_ROOT / "Artdeco.py"
ARTDECO_OUTPUTS_ROOT = ARTDECO_ROOT / "OUTPUTS"
OUTPUTS_MOUNT = Path(os.getenv("ARTDECO_OUTPUTS_DIR", str(APP_ROOT / "OUTPUTS"))).resolve()
DATES_FILE = Path(
    os.getenv("ARTDECO_DATES_FILE", str(APP_ROOT / "dates_ARTDECO.txt"))
).resolve()


# -----------------------------
# Helpers de pre-flight
# -----------------------------
def ensure_reference_opt_files(
    config_dir: Path,
    artdeco_workdir: Path,
    spec: str,
    *,
    validate_only=False,
    bounds=None,
) -> None:
    """Copia la óptica exacta de cada partícula y rechaza propiedades inválidas.

    Dos capas pueden compartir un nombre óptico si así lo declara Particle_option.
    Un fichero de nube nunca sustituye un aerosol ni otra nube por coincidencia
    de sufijos. Los casos deben regenerarse si les faltan referencias.
    """
    if not case_main_value(config_dir, "With_particles", True):
        return
    particles = case_main_value(config_dir, "Particle_option", None, "particles.py")
    if not isinstance(particles, (list, tuple)) or not particles:
        raise ValueError(
            f"Particle_option vacío o no literal: {config_dir / 'particles.py'}"
        )

    files = {}
    for particle in particles:
        if not isinstance(particle, (list, tuple)) or len(particle) < 6:
            raise ValueError(f"Definición de partícula incompleta: {particle!r}")
        name = particle[0]
        if not isinstance(name, str) or Path(name).name != name or not name:
            raise ValueError(f"Nombre de partícula inválido: {name!r}")
        tau = float(particle[4])
        if not math.isfinite(tau) or tau < 0:
            raise ValueError(
                f"Profundidad óptica negativa o no finita para {name}: {tau}"
            )
        if any(not math.isfinite(float(value)) for value in particle[6:]):
            raise ValueError(f"Geometría de partícula no finita: {name}")
        prefix = "betal" if particle[1] else "opt"
        src = config_dir / f"{prefix}_{name}.dat"
        dst = artdeco_workdir / "lib" / prefix / src.name
        if not src.is_file() or src.stat().st_size == 0:
            if (
                spec.upper() == "LW"
                and name == "aerosol_lw"
                and dst.is_file()
                and dst.stat().st_size
            ):
                src = dst
            else:
                raise FileNotFoundError(
                    f"Falta la óptica referenciada por {name}: {src}. "
                    "Para aerosoles LW proporciona opt_aerosol_lw.dat original; "
                    "para óptica por capa regenera los inputs."
                )
        files[src] = dst

        # Los ficheros H-G generados tienen una fila de cinco columnas por lambda.
        if particle[3] and not particle[1]:
            lines = src.read_text(encoding="utf-8").splitlines()
            marker = next(
                (
                    i
                    for i, line in enumerate(lines)
                    if "number of wavelengths" in line.lower()
                ),
                None,
            )
            if marker is None:
                raise ValueError(f"Falta el número de longitudes de onda: {src}")
            content = [
                line.strip()
                for line in lines[marker + 1 :]
                if line.strip() and not line.lstrip().startswith("#")
            ]
            count = int(content[0])
            rows = [list(map(float, line.split())) for line in content[1:]]
            if count < 2 or len(rows) != count or any(len(row) != 5 for row in rows):
                raise ValueError(f"Tabla óptica H-G incompleta: {src}")
            last_lambda = 0.0
            for wavelength, nteta, extinction, ssa, asymmetry in rows:
                if not all(
                    math.isfinite(value)
                    for value in (wavelength, nteta, extinction, ssa, asymmetry)
                ):
                    raise ValueError(f"NaN/Inf en la óptica: {src}")
                if wavelength <= last_lambda or nteta < 2 or extinction <= 0:
                    raise ValueError(
                        f"Longitud de onda, muestreo o extinción inválida: {src}"
                    )
                if not 0 <= ssa <= 1 or not -1 < asymmetry < 1:
                    raise ValueError(f"SSA/g fuera del rango físico: {src}")
                last_lambda = wavelength
            if not rows[0][0] <= 0.55 <= rows[-1][0]:
                raise ValueError(
                    f"La óptica no cubre 550 nm, referencia de la opacidad: {src}"
                )

            if bounds:
                lo, hi = bounds
                if spec == "LW" and name != "aerosol_lw":
                    # Centres of the actual LW k-dis bands, not the integration edges.
                    grid = [
                        float(v)
                        for v in (INPUTS_ROOT / "resources/lambda_ARTDECO_LW.txt")
                        .read_text()
                        .split()
                    ]
                    sample = [v for v in grid if lo <= v <= hi]
                    check(
                        sample
                        and all(
                            any(math.isclose(v, r[0], rel_tol=5e-7) for r in rows)
                            for v in sample
                        ),
                        f"Faltan centros de banda LW: {src}",
                    )
                    lo, hi = sample[0], sample[-1] * (1 - 5e-7)
                check(
                    rows[0][0] <= lo and rows[-1][0] >= hi,
                    f"Sin cobertura espectral: {src}",
                )
    if validate_only:
        return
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


def clean_config_cache(
    artdeco_workdir: Path, config_dir: Optional[Path] = None
) -> None:
    """Evita importar bytecode de otro caso con igual tamaño y segundo de copia.

    El driver sustituye input/*.py, pero Python puede reutilizar sus .pyc.
    Incluye módulos de casos anteriores y otros solvers, sin borrar la caché
    de los módulos del motor que viven en src/python.
    """
    modules = {
        "main",
        "mono",
        "kdis",
        "disort",
        "doad",
        "mcrad1d",
        "atmosphere",
        "geometrics",
        "surface",
        "particles",
    }
    for source_dir in (artdeco_workdir / "input", config_dir):
        if source_dir is not None and source_dir.is_dir():
            modules.update(source.stem for source in source_dir.glob("*.py"))
    for directory in (artdeco_workdir, artdeco_workdir / "input"):
        candidates = [
            directory / f"{name}{suffix}"
            for name in modules
            for suffix in (".pyc", ".pyo")
        ]
        cache_dir = directory / "__pycache__"
        if cache_dir.is_dir():
            candidates.extend(
                cache
                for cache in cache_dir.glob("*.pyc")
                if cache.name.split(".", 1)[0] in modules
            )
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


def ensure_reference_surface_sw(
    config_dir: Path, artdeco_workdir: Path, date_str: str
) -> None:
    """Copia la superficie SW que indica surface.py."""
    ensure_reference_surface_if_needed(config_dir, artdeco_workdir, "SW")


def ensure_reference_atm_profile(
    config_dir: Path, artdeco_workdir: Path, date_str: str, spec: str
) -> None:
    """Usa el radiosondeo del caso o la atmósfera estándar ya incluida.

    La referencia afgl_us62 contiene densidades moleculares, por eso su selector
    Atmosphere_in_ppmv debe ser False. Nunca se recupera un radiosondeo de otra
    ejecución al faltar el fichero de la fecha.
    """
    if not case_main_value(config_dir, "With_atmosphere", True):
        return
    profile = case_main_value(config_dir, "Atmospheric_profile", None, "atmosphere.py")
    if not isinstance(profile, str) or Path(profile).name != profile:
        raise ValueError(
            f"Atmospheric_profile inválido: {config_dir / 'atmosphere.py'}"
        )
    filename = f"atm_{profile}.dat"
    src = config_dir / filename
    dst = artdeco_workdir / "lib" / "atm" / "reference" / filename
    if not src.is_file() or src.stat().st_size == 0:
        if profile != "afgl_us62":
            raise FileNotFoundError(f"Falta el perfil preparado: {src}")
        standard_profile = "afgl_us62"
        standard_file = (
            artdeco_workdir
            / "lib"
            / "atm"
            / "reference"
            / f"atm_{standard_profile}.dat"
        )
        if not standard_file.is_file() or not standard_file.stat().st_size:
            raise FileNotFoundError(
                f"Falta el radiosondeo {src} y la atmósfera estándar {standard_file}"
            )
        atmosphere_py = config_dir / "atmosphere.py"
        text = atmosphere_py.read_text(encoding="utf-8")
        for name, value in (
            ("Atmospheric_profile", repr(standard_profile)),
            ("Atmosphere_in_ppmv", "False"),
        ):
            pattern = rf"(?m)^{name}\s*=.*$"
            if re.search(pattern, text):
                text = re.sub(pattern, lambda match: f"{name} = {value}", text)
            else:
                text += f"\n{name} = {value}\n"
        if profile != standard_profile:
            text += (
                f"\n# Perfil atmosférico fechado opcional ausente: {filename}\n"
                "# Se lee atm_afgl_us62.dat existente en densidades cm^-3.\n"
            )
        atmosphere_py.write_text(text, encoding="utf-8")
        (artdeco_workdir / "lib" / "atm" / "atm_current_atm_ppmv.dat").unlink(
            missing_ok=True
        )
        print(
            f"[PRE] ATM: sin perfil de radiosondeo; se usa {standard_file} (densidades moleculares)."
        )
        return
    dst.parent.mkdir(parents=True, exist_ok=True)
    (artdeco_workdir / "lib" / "atm" / "atm_current_atm_ppmv.dat").unlink(
        missing_ok=True
    )
    shutil.copy2(src, dst)
    print(f"[PRE] ATM: {src} ({_safe_stat(src)})")


def parse_surface_parameters(surface_py: Path) -> Optional[Tuple[str, str]]:
    """Lee Surface_parameters literal sin ejecutar la configuración."""
    parameters = case_main_value(
        surface_py.parent, "Surface_parameters", None, surface_py.name
    )
    if parameters is None and surface_py.is_file():
        # Las plantillas ARTDECO declaran la lista dentro de BasicParameters().
        tree = ast.parse(surface_py.read_text(encoding="utf-8"))
        for function in tree.body:
            if (
                isinstance(function, ast.FunctionDef)
                and function.name == "BasicParameters"
            ):
                for node in function.body:
                    if isinstance(node, ast.Assign) and any(
                        isinstance(target, ast.Name)
                        and target.id == "Surface_parameters"
                        for target in node.targets
                    ):
                        try:
                            parameters = ast.literal_eval(node.value)
                        except ValueError:
                            # Plantilla de referencia: [Surface_type, Surface_nature].
                            parameters = [
                                case_main_value(
                                    surface_py.parent,
                                    "Surface_type",
                                    None,
                                    surface_py.name,
                                ),
                                case_main_value(
                                    surface_py.parent,
                                    "Surface_nature",
                                    None,
                                    surface_py.name,
                                ),
                            ]
    if not isinstance(parameters, (list, tuple)) or len(parameters) < 2:
        return None
    if not all(isinstance(value, str) for value in parameters[:2]):
        return None
    return str(parameters[0]).lower(), str(parameters[1])


def ensure_reference_surface_if_needed(
    config_dir: Path, artdeco_workdir: Path, spec: str
) -> None:
    """Copia la referencia Lambert/BRDF exacta; LW no requiere albedo SW."""
    if spec.upper() != "SW":
        return
    if case_main_value(config_dir, "RTE_solver", "disort") == "none":
        return
    parsed = parse_surface_parameters(config_dir / "surface.py")
    if parsed is None:
        raise ValueError(
            f"No puedo leer Surface_parameters: {config_dir / 'surface.py'}"
        )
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


def clean_case_artdeco_state(
    artdeco_workdir: Path, code: str, spec: str, date_str: str
) -> None:
    """
    Limpia inputs/outputs generados por ARTDECO para evitar reutilización entre SW y LW
    y entre ejecuciones del mismo caso.
    """
    spec_u = spec.upper()

    # 1) Limpia input del caso dentro del workdir ARTDECO (evita que reutilice un *_artdeco_in.dat viejo)
    in_case_dir = artdeco_workdir / "input" / code / spec_u / f"{spec_u}_{date_str}"
    in_case_file = (
        artdeco_workdir
        / "input"
        / code
        / spec_u
        / f"{spec_u}_{date_str}_artdeco_in.dat"
    )

    if in_case_file.is_file():
        print(
            f"[PRE] INPUT limpiando fichero caso: {in_case_file} ({_safe_stat(in_case_file)})"
        )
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
        raise ValueError(
            "Segunda línea de dates_ARTDECO.txt debe ser un entero (número de casos)."
        )

    dates = lines[2:]
    if n_cases < 1:
        raise ValueError("Debe haber al menos un caso para ejecutar.")
    if len(dates) != n_cases:
        raise ValueError(
            f"Número de fechas ({len(dates)}) distinto de NCASES declarado ({n_cases})."
        )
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
                values = [
                    _fortran_float(token)
                    for token in tokens
                    if not re.fullmatch(r"\*+", token)
                ]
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
    if path.name in (
        "ARTDECO_Integrated_flux.dat",
        "ARTDECO_Warming_rate.dat",
        "ARTDECO_Net_radiative_heating_rate.dat",
        "ARTDECO_Kdis_bands_flux.dat",
    ):
        raw = path.read_text()
        counts = re.findall(
            r"(?im)^#\s*number of (?:wavelengths|solar zenith angles|sampled altitudes|sampled layers)\s*:?\s*\n\s*(\d+)",
            raw,
        )
        if counts and data_rows != math.prod(map(int, counts)):
            raise RuntimeError(f"Tabla truncada o dimensiones incompatibles: {path}")
    if path.name == "ARTDECO_Incoming_radiation_flux.dat":
        raw = path.read_text()
        count = re.search(r"(?i)number of wavelengths\s*:?\s*(\d+)", raw)
        if count and sum(
            len(line.split()) == 2 and not line.lstrip().startswith("#")
            for line in raw.splitlines()
        ) != int(count[1]):
            raise RuntimeError(f"Espectro de entrada truncado: {path}")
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
        raise RuntimeError(
            f"ARTDECO no generó su directorio de resultados: {output_dir}"
        )
    solver = case_main_value(config_dir, "RTE_solver", "disort")
    mode = case_main_value(config_dir, "Mode", "kdis")
    required = {}
    if solver != "none":
        if mode == "mono":
            required["Flux"] = 5
        else:
            required.update({"Incoming_radiation_flux": 2, "Kdis_bands_flux": 5})
            filters = case_main_value(
                config_dir, "Instrumental_filters_list", [], "kdis.py"
            )
            if filters:
                required.update({f"Integrated_flux_{name}": 5 for name in filters})
            else:
                required.update(
                    {
                        "Integrated_flux": 5,
                        "Warming_rate": 3,
                        "Net_radiative_heating_rate": 3,
                    }
                )
        if solver == "disort" and case_main_value(
            config_dir, "Compute_radiance", False, "disort.py"
        ):
            required["Upward_radiance"] = 6
            if case_main_value(
                config_dir, "Print_downward_radiance", False, "disort.py"
            ):
                required["Downward_radiance"] = 6
    expected = {f"ARTDECO_{name}.dat": columns for name, columns in required.items()}
    for filename in expected:
        if not (output_dir / filename).is_file():
            raise RuntimeError(
                f"ARTDECO no generó el resultado requerido: {output_dir / filename}"
            )
    for path in sorted(output_dir.glob("*.dat")):
        validate_ascii_output(path, expected.get(path.name, 2))


CONFIG = "atmosphere disort geometrics kdis main particles surface".split()
IMMUTABLE_TABLES = frozenset({"baum", "solrad"})


def requirements(scene, band):
    if scene not in ("GAS", "CLD", "AER", "GAC") or band not in ("SW", "LW"):
        raise ValueError("Escena o banda desconocida")
    return dict(
        config=[name + ".py" for name in CONFIG],
        albedo=band == "SW",
        cloud=scene in ("CLD", "GAC"),
        aerosol=scene in ("AER", "GAC"),
        aerosol_reference=scene in ("AER", "GAC") and band == "LW",
    )


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inventory(folder):
    return {
        p.relative_to(folder).as_posix(): digest(p)
        for p in sorted(folder.rglob("*"))
        if p.is_file() and p.suffix != ".pyc"
    }


def check(condition, message):
    if not condition:
        raise ValueError(message)


def preflight(config, code, spec, stamp, engine, report):
    rules = requirements(code, spec)
    report.update(requirements=rules, checks=[], errors=[], warnings=[], fallbacks=[])
    for name in rules["config"]:
        try:
            file = config / name
            tree = ast.parse(file.read_text(encoding="utf-8"), filename=str(file))
            check(
                any(isinstance(n, ast.Assign) for n in tree.body),
                f"{name}: sin parametros",
            )
            compile(tree, str(file), "exec")
            report["checks"].append(name)
        except (OSError, SyntaxError, ValueError) as exc:
            report["errors"].append(str(exc))
    check(not report["errors"], "; ".join(report["errors"]))

    def value(key, module="main"):
        return case_main_value(config, key, None, module + ".py")

    case = f"{code}/{spec}/{spec}_{stamp}"
    check(
        config.name == "config" and config.parent.as_posix().endswith("/" + case),
        "Ruta de caso incorrecta",
    )
    check(
        all(value(k) == case for k in ("Prefix_of_input_files", "Output_directory")),
        "Fecha, escena o banda incompatible",
    )
    check(
        value("Mode") == "kdis"
        and value("RTE_solver") == "disort"
        and value("With_atmosphere") is True,
        "Se requiere kdis/DISORT con atmosfera",
    )
    check(value("Log_file") == "logfile.txt", "Log_file debe ser logfile.txt")
    lo, hi = (value("Wavelength_" + k, "kdis") for k in ("start", "end"))
    check(
        value("Wavelength_unit", "kdis") == "mum"
        and 0 < lo < hi
        and math.isfinite(hi)
        and value("K_distribution_parameterization", "kdis") == f"game{spec.lower()}_1"
        and (hi <= 4 if spec == "SW" else lo >= 4),
        "Banda o unidades kdis incompatibles",
    )
    n = value("N_stream", "disort")
    check(type(n) is int and n > 0 and n % 2 == 0, "N_stream invalido")
    report["parameters"] = dict(
        range_um=[lo, hi],
        streams=n,
        solar_angle=value("Solar_zenith_angle_list", "geometrics"),
    )
    temp = value("Surface_temperature", "surface")
    check(0 < temp and math.isfinite(temp), "Temperatura superficial invalida")
    surface = parse_surface_parameters(config / "surface.py")
    if rules["albedo"]:
        check(
            surface == ("lambert", stamp + "_sw"),
            "Se requiere albedo AERONET del caso SW",
        )
        file = config / f"surfalb_{stamp}_sw.dat"
        lines = [
            line.split()
            for line in file.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        ]
        rows = [list(map(float, row)) for row in lines[1:]]
        check(
            len(rows) >= 2
            and lines[0] == [str(len(rows))]
            and all(
                len(r) == 2 and math.isfinite(r[0]) and r[0] > 0 and 0 <= r[1] <= 1
                for r in rows
            )
            and all(a[0] < b[0] for a, b in zip(rows, rows[1:]))
            and rows[0][0] <= lo
            and rows[-1][0] >= hi,
            "Albedo SW incompleto, fuera de rango o sin cobertura",
        )
    else:
        check(
            surface == ("lambert", "cste")
            and 0 <= value("Surface_albedo", "surface") <= 1,
            "Superficie LW invalida",
        )
    report["checks"].append("surface")
    profile = value("Atmospheric_profile", "atmosphere")
    check(
        profile in ("afgl_us62", f"{stamp}_{spec.lower()}_ppmv"),
        "Perfil de otra fecha o banda",
    )
    atm = config / f"atm_{profile}.dat"
    standard = profile == "afgl_us62"  # Solo para reproducir configuraciones antiguas.
    if standard:
        atm = engine / "lib/atm/reference/atm_afgl_us62.dat"
        report["fallbacks"].append("AFGL US62: sin sondeo personalizado valido")
        check(
            not (config / "atm_afgl_us62.dat").exists(), "No sustituya AFGL en config"
        )
    else:
        check(
            value("Atmosphere_in_ppmv", "atmosphere") is True,
            "Perfil personalizado requiere ppmv",
        )
    lines = [
        line.split()
        for line in atm.read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    rows = [list(map(float, row)) for row in lines[4:]]
    check(
        len(rows) >= 2
        and lines[0] == [str(len(rows))]
        and lines[1] == ["2"]
        and [r[0].lower() for r in lines[2:4]] == ["h2o", "o3"]
        and all(
            len(r) == (6 if standard else 5)
            and all(map(math.isfinite, r))
            and min(r[1:3]) > 0
            and min(r[3:]) >= 0
            and (r[3] > 0 if standard else max(r[3:]) < 1e6)
            for r in rows
        )
        and all(a[0] > b[0] and a[1] < b[1] for a, b in zip(rows, rows[1:])),
        "Perfil atmosferico incompatible",
    )
    report["atmosphere_sha256"] = digest(atm)
    options = value("Particle_option", "particles")
    check(
        isinstance(options, list) and value("With_particles") is bool(options),
        "With_particles incompatible",
    )
    seen = {"cld": set(), "aer": set()}
    for row in options:
        check(
            len(row) == 7
            and row[1:4] == [False, True, True]
            and row[5] == "layer"
            and 0 < row[4] < math.inf
            and 0 <= row[6] < rows[0][0],
            "Capa, altura o profundidad optica invalida",
        )
        kind = "aer" if row[0] == "aerosol_lw" or "_aer_" in row[0] else "cld"
        check(row[6] not in seen[kind], "Capa repetida")
        seen[kind].add(row[6])
        expected = (
            "aerosol_lw"
            if kind == "aer" and spec == "LW"
            else f"{stamp}_{len(seen[kind])}_{kind}_{spec.lower()}"
        )
        check(row[0] == expected, f"Optica de capa incorrecta: se esperaba {expected}")
    check(
        bool(seen["cld"]) == rules["cloud"] and bool(seen["aer"]) == rules["aerosol"],
        "Particulas no corresponden a la escena",
    )
    if options:
        check(
            value("Number_of_betal", "particles") >= n, "Faltan coeficientes Legendre"
        )
        ensure_reference_opt_files(
            config, engine, spec, validate_only=True, bounds=(lo, hi)
        )
    report["checks"].append("layers")
    if rules["aerosol_reference"]:
        reference = config / "opt_aerosol_lw.dat"
        check(reference.is_file(), "Archive la referencia de aerosol LW en config")
        report["aerosol_reference_sha256"] = digest(reference)
    source = config / "sources.json"
    check(source.is_file(), "Falta sources.json: regenere el caso con datos observados")
    data = json.loads(
        source.read_text(encoding="utf-8"),
        parse_constant=lambda token: check(False, "NaN/Inf en procedencia"),
    )
    report["sources"] = data
    check(
        data["case"] == case
        and data["inputs"]
        == {k: v for k, v in inventory(config).items() if k != "sources.json"},
        "Inputs cambiados desde la preparacion",
    )
    check(data["coordinates"] == [41.38, 2.11], "Estacion no compatible con Barcelona")
    atmosphere = data["atmosphere"]
    if standard:
        check(atmosphere["kind"] == "standard" and atmosphere["sha256"] == digest(atm),
              "AFGL distinto del utilizado en la preparacion")
    elif atmosphere["kind"] == "standard":
        from atmosphere_artdeco import STANDARD_PROFILE
        check(atmosphere.get("in_ppmv") is True
              and atmosphere.get("atmospheric_profile") == profile
              and atmosphere["sha256"] == digest(INPUTS_ROOT / "resources" / STANDARD_PROFILE),
              "El perfil CGD no coincide con la referencia de Cristina")
        report["fallbacks"].append(STANDARD_PROFILE + ": " + atmosphere["reason"])
    else:
        check(atmosphere["kind"] == "sounding", "Perfil y procedencia incompatibles")
    if rules["cloud"]:
        check(
            data["cloud"]["kind"] == "observed",
            "Se necesita un perfil de nube observado",
        )
    if rules["aerosol"]:
        aerosol = data["aerosol"]
        check(not aerosol["historical_replay"], "Aerosol fuera de fecha")
        if "mplnet_absence" in aerosol:
            from cgd_pbl import POLICY, validate_absence
            validate_absence(aerosol["mplnet_absence"], stamp)
            check(aerosol.get("profile_fallback") == POLICY and aerosol.get("top_km")==1.5,
                  "Perfil sin respaldo CGD documentado")
            taur = sum(r[4] for r in options if r[0]=="aerosol_lw" or "_aer_" in r[0])
            check(math.isclose(taur,aerosol["aod550"],rel_tol=1e-8), "AOD de PBL no conservada")
        else:
            check(aerosol["mplnet_center_utc"][:10] == datetime.strptime(stamp,"%Y%m%d%H").date().isoformat(),
                  "Aerosol fuera de fecha")
        if aerosol.get("profile_fallback"):
            message = "MPLNET CGD: " + aerosol["profile_fallback"]
            if message not in report["fallbacks"]:
                report["fallbacks"].append(message)
    if rules["albedo"]:
        check(
            data["surface"]["AERONET_surface"]["observations_utc"],
            "Sin observaciones de albedo",
        )
    if data["surface"]["NOAA20"]["status"] == "FALLBACK_USED":
        report["fallbacks"].append("NOAA20: referencia CGD 301.15 K / 0.0157")
    report["warnings"].extend(data.get("warnings", []))
    check(
        len(report["parameters"]["solar_angle"]) == 1
        and all(0 <= angle <= 180 for angle in report["parameters"]["solar_angle"]),
        "Geometria solar invalida",
    )
    if spec == "LW":
        report["warnings"].append(
            "LW: discrepancia historica CGD sin resolver; uso diagnostico, no validado"
        )
    report["checks"].append("provenance")


def run_artdeco_for_case(
    config_dir: Path, date_str: str, spec: str, *, engine=None
) -> None:
    # Do not let a direct library call mutate the distributed engine.
    if engine is None and ARTDECO_ROOT == APP_ROOT/"ARTDECO-1.2.0":
        code=config_dir.parents[2].name.upper()
        manifest=run_one(code,spec.upper(),date_str,replay=config_dir)
        result=json.loads(manifest.read_bytes())
        if not result["status"].startswith("SUCCESS"):
            raise RuntimeError(f"{manifest}: {result['errors']}")
        return
    workdir = engine or ARTDECO_ROOT
    code = config_dir.parents[2].name.upper()
    spec = spec.upper()
    if not config_dir.is_dir():
        raise FileNotFoundError(f"La carpeta de configuración no existe: {config_dir}")

    if engine is None and code in ("GAC", "AER"):
        from mplnet import get_mplnet_available_dates, validate_local_mplnet_file

        target_day = datetime.strptime(date_str, "%Y%m%d%H").date()
        local_file = os.getenv("ARTDECO_MPLNET_FILE")
        if local_file is not None:
            if not local_file.strip():
                raise ValueError(
                    "ARTDECO_MPLNET_FILE debe indicar un NetCDF local válido."
                )
            source = validate_local_mplnet_file(local_file, target_day)
            print(f"[PRE] MPLNET: archivo local verificado para {target_day}: {source}")
        else:
            available = get_mplnet_available_dates(
                site="Barcelona",
                version="V3",
                level="L1",
                product="AER",
                var="extinction",
            )
            if target_day not in available:
                raise ValueError(
                    f"MPLNET Barcelona no tiene extinction disponible para {date_str[:8]} "
                    "en los últimos 5 años consultados; selecciona un día del calendario disponible."
                )
            print(f"[PRE] MPLNET: disponibilidad confirmada para {date_str[:8]}")

    expected_case = f"{code}/{spec}/{spec}_{date_str}"
    for key in ("Prefix_of_input_files", "Output_directory"):
        if case_main_value(config_dir, key, expected_case) != expected_case:
            raise ValueError(
                f"{key} debe coincidir con el caso {expected_case}: {config_dir / 'main.py'}"
            )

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

    cmd = [
        sys.executable,
        str(workdir / "Artdeco.py" if engine else ARTDECO_RUNNER),
        "execute",
        str(config_dir),
    ]
    runner_log = workdir / "execute_ARTDECO.log"
    timeout = int(os.getenv("ARTDECO_TIMEOUT", "900"))
    check(timeout > 0, "ARTDECO_TIMEOUT debe ser positivo")
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("EARTHDATA_", "ARTDECO_UPC_", "ARTDECO_CAMS_TOKEN", "CDSAPI_KEY"))}
    with runner_log.open("wb") as stream:
        with subprocess.Popen(
            cmd,
            cwd=workdir,
            stdout=stream,
            stderr=subprocess.STDOUT,
            env=env,
            start_new_session=os.name == "posix",
        ) as process:
            try:
                rc = process.wait(timeout=timeout)
            except (subprocess.TimeoutExpired, KeyboardInterrupt):
                if os.name == "posix":
                    os.killpg(process.pid, signal.SIGKILL)
                else:
                    process.kill()
                raise
            if rc:
                raise subprocess.CalledProcessError(rc, cmd)

    # Fortran STOP puede devolver 0 aunque ARTDECO haya abortado.
    log_path = workdir / str(case_main_value(config_dir, "Log_file", "logfile.txt"))
    if not log_path.is_file():
        raise RuntimeError(f"ARTDECO no generó su log: {log_path}")
    log_text = log_path.read_text(encoding="utf-8", errors="replace")
    fatal = re.search(
        r"\bERROR\b|\bFATAL\b|Fortran runtime error|\bNaN\b|failed to converge|"
        r"not converged|no convergence|convergence failure|did not converge|non[- ]?convergence",
        log_text,
        flags=re.IGNORECASE,
    )
    if fatal:
        raise RuntimeError(f"ARTDECO informa un error en {log_path}")
    if (
        case_main_value(config_dir, "Verbose", True)
        and "Exit ARTDECO OK" not in log_text
    ):
        raise RuntimeError(
            f"ARTDECO terminó sin confirmar 'Exit ARTDECO OK': {log_path}"
        )
    validate_case_outputs(config_dir, workdir / "out" / expected_case)


def save(path, data):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(
        json.dumps(data, ensure_ascii=False, indent=2, default=str, allow_nan=False),
        encoding="utf-8",
    )
    temporary.replace(path)


def host_output_path(path: Path) -> str:
    """Ruta para el usuario; el motor siempre escribe en el montaje local."""
    host = os.getenv("ARTDECO_HOST_OUTPUTS")
    if not host:
        return str(path)
    root = PureWindowsPath(host) if PureWindowsPath(host).is_absolute() else Path(host)
    return str(root / path.relative_to(OUTPUTS_MOUNT))


def run_one(code, spec, stamp, *, prepare=False, validate_only=False, replay=None):
    rules = requirements(code, spec)
    check(re.fullmatch(r"[0-9]{10}", stamp), "Fecha requerida YYYYMMDDHH")
    date = datetime.strptime(stamp, "%Y%m%d%H")
    case = f"{code}/{spec}/{spec}_{stamp}"
    run_id = uuid.uuid4().hex
    archive = OUTPUTS_MOUNT / code / spec / "runs" / f"{spec}_{stamp}" / run_id
    archive.mkdir(parents=True)
    manifest = archive / "run_manifest.json"
    cfg = archive / "inputs" / case / "config"
    report = dict(
        scientific_validation="UNVERIFIED",
        id=run_id,
        started=datetime.now(timezone.utc),
        scene=code,
        band=spec,
        target_utc=date.isoformat() + "Z",
        coordinates=[41.38, 2.11],
        requirements=rules,
        artdeco="1.2.0",
        code_sha256={f.name: digest(f) for f in APP_ROOT.glob("*.py") if f.name not in {"ceres_login.py", "earthdata_local.py"}},
        states=[],
        errors=[],
        warnings=[],
        fallbacks=[],
        sources={},
        results={},
    )

    def state(status):
        report["status"] = status
        report["states"].append(dict(status=status, utc=datetime.now(timezone.utc)))
        save(manifest, report)
        descriptions = {
            "PENDING": "Caso registrado. Se prepara un directorio independiente.",
            "VALIDATING": "Comprobando entradas, cobertura y configuración.",
            "READY": "Entradas validadas. El caso está listo para simular.",
            "RUNNING": "Ejecutando el modelo radiativo ARTDECO.",
            "SUCCESS": "Simulación completada y resultados verificados.",
            "SUCCESS_WITH_WARNINGS": "Simulación completada con avisos. Revisa el informe.",
            "SUCCESS_WITH_FALLBACK": "Simulación completada con datos de respaldo.",
            "FAILED": "La simulación falló. Revisa el error anterior.",
            "BLOCKED": "Validación fallida. No se ha ejecutado el modelo.",
            "CANCELLED": "Ejecución cancelada.",
        }
        print(f"[{status}] {descriptions.get(status, status)}", flush=True)
        print(f"{case}: {status} {manifest}", flush=True)

    state("PENDING")
    try:
        state("VALIDATING")
        if prepare:
            from preparation import generate

            generate(INPUTS_ROOT, cfg, date, code, spec, report)
        else:
            original = Path(replay) if replay else build_config_dir(code, spec, stamp)
            shutil.copytree(
                original, cfg, ignore=shutil.ignore_patterns("__pycache__", "*.pyc")
            )
        if replay:
            report["replay_from"]=str(original.resolve())
        report["inputs"] = inventory(cfg)
        preflight(cfg, code, spec, stamp, ARTDECO_ROOT, report)
        binary = ARTDECO_ROOT / "src/artdeco"
        check(
            binary.is_file() and ARTDECO_RUNNER.is_file(),
            "Faltan src/artdeco o Artdeco.py",
        )
        report["solver_sha256"] = digest(binary)
        report["driver_sha256"] = digest(ARTDECO_RUNNER)
        if not validate_only:
            check(
                os.name == "posix" and os.access(binary, os.X_OK),
                "Ejecute en Linux/WSL con permiso de ejecucion en src/artdeco",
            )
        report["runtime_checked"] = not validate_only
        if not validate_only and sys.platform.startswith("linux") and shutil.which("ldd"):
            linkage=subprocess.run(["ldd",str(binary)],capture_output=True,text=True,timeout=15)
            check(linkage.returncode==0 and "not found" not in linkage.stdout,
                  "Dependencias ausentes: "+linkage.stdout+linkage.stderr)
        state("READY")
        if validate_only:
            return manifest
        with tempfile.TemporaryDirectory(prefix="artdeco-") as tmp:
            engine = Path(tmp) / "ARTDECO-1.2.0"

            # kdis abre ficheros de trabajo: compartirlo puede causar EOF en paralelo.
            shared = IMMUTABLE_TABLES if os.getenv("ARTDECO_SHARE_TABLES") == "1" else set()

            def ignore(folder, names):
                if Path(folder) == ARTDECO_ROOT / "lib":
                    return shared
                if Path(folder) == ARTDECO_ROOT:
                    return {"out", "input", "logfile.txt", "execute_ARTDECO.log"}
                return {"__pycache__"}

            shutil.copytree(ARTDECO_ROOT, engine, ignore=ignore)
            for table in shared:
                (engine / "lib" / table).symlink_to((ARTDECO_ROOT / "lib" / table).resolve(), target_is_directory=True)
            (engine / "input").mkdir()
            (engine / "out").mkdir()
            work = Path(tmp) / case / "config"
            shutil.copytree(cfg, work)
            check(inventory(work)==report["inputs"],"La configuracion cambio durante la copia")
            check(digest(engine/"src/artdeco")==report["solver_sha256"],"El binario cambio durante la copia")
            state("RUNNING")
            try:
                run_artdeco_for_case(work, stamp, spec, engine=engine)
                result = engine / "out" / case
                check(any(result.glob("ARTDECO_*.dat")), "No se produjeron resultados")
                # La enumeración de una carpeta recién creada en un bind
                # mount puede llegar tarde. Verificar cada copia por nombre.
                expected_files = inventory(result)
                shutil.copytree(result, archive / "results")
                for name, checksum in expected_files.items():
                    check(digest(archive / "results" / name) == checksum,
                          f"Resultado archivado incompleto: {name}")
                report["results"] = expected_files
                log = (engine / "logfile.txt").read_text(errors="replace")
                warning_count = len(re.findall(r"\bWARNING\b", log, re.I))
                if warning_count:
                    report["warnings"].append(
                        f"ARTDECO: {warning_count} avisos; consulte logfile.txt"
                    )
                flux = result / "ARTDECO_Integrated_flux.dat"
                if flux.is_file():
                    rows = [
                        list(map(_fortran_float, line.split()))
                        for line in flux.read_text().splitlines()
                        if not line.lstrip().startswith("#") and len(line.split()) == 5
                    ]
                    check(
                        len(rows) > 1
                        and all(a[0] > b[0] for a, b in zip(rows, rows[1:])),
                        "Malla de flujo incompleta o no decreciente",
                    )
                    report["flux_W_m2"] = {
                        k: dict(z_km=r[0], down=r[2], up=r[3], direct=r[4])
                        for k, r in (("TOA", rows[0]), ("BOA", rows[-1]))
                    }
            finally:
                for name in ("logfile.txt", "execute_ARTDECO.log"):
                    if (engine / name).is_file():
                        shutil.copy2(engine / name, archive / name)
                shutil.copytree(work, archive / "effective_config")
        state(
            "SUCCESS_WITH_FALLBACK"
            if report["fallbacks"]
            else "SUCCESS_WITH_WARNINGS"
            if report["warnings"]
            else "SUCCESS"
        )
    except KeyboardInterrupt:
        state("CANCELLED")
        raise
    except Exception as exc:
        report["errors"].append(f"{type(exc).__name__}: {exc}")
        report["results"]={}
        report.pop("flux_W_m2",None)
        print(report["errors"][-1], file=sys.stderr)
        state("BLOCKED" if report["status"] == "VALIDATING" else "FAILED")
    finally:
        report["finished"] = datetime.now(timezone.utc)
        if cfg.exists():
            report["inputs"] = inventory(cfg)
        save(manifest, report)
    if report["status"].startswith("SUCCESS"):
        print(f"Resultados guardados en: {host_output_path(archive / 'results')}", flush=True)
    return manifest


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

    manifests = [
        run_one(code, band, stamp)
        for stamp in dates
        for band in specs
        if specs_explicit
        or build_config_dir(code, band, stamp).is_dir()
        or not any(build_config_dir(code, b, stamp).is_dir() for b in specs)
    ]
    return summarize(manifests)


def summarize(manifests):
    states = [json.loads(p.read_text(encoding="utf-8"))["status"] for p in manifests]
    successes = sum(s.startswith("SUCCESS") or s == "READY" for s in states)
    overall = "PARTIAL_SUCCESS" if 0 < successes < len(states) else ", ".join(states)
    if len(states) > 1:
        batch = manifests[0].parent / f"batch_{uuid.uuid4().hex}.json"
        save(
            batch,
            dict(
                status=overall,
                cases=[
                    dict(status=status, manifest=str(path))
                    for status, path in zip(states, manifests)
                ],
            ),
        )
        print(f"Informe de lote: {batch}")
    print(overall)
    return int(not states or successes != len(states))


if __name__ == "__main__":
    if len(sys.argv) == 1:
        sys.exit(main())
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("scene", choices=["GAS", "AER", "CLD", "GAC"])
    parser.add_argument("stamp")
    parser.add_argument("bands", nargs="+", choices=["SW", "LW"])
    parser.add_argument("--validate-only", action="store_true")
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.replay and len(args.bands) != 1:
        parser.error("--replay requiere una banda")
    sys.exit(
        summarize(
            [
                run_one(
                    args.scene,
                    b,
                    args.stamp,
                    prepare=not args.replay,
                    validate_only=args.validate_only,
                    replay=args.replay,
                )
                for b in args.bands
            ]
        )
    )
