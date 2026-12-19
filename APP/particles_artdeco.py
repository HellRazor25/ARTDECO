# particles_artdeco.py  –– versión corregida
from __future__ import annotations

import shutil
from pathlib import Path
from datetime import datetime
from typing import Sequence, Tuple, Union, List

import numpy as np


# Tipos “equivalentes” a los cell‑array de MATLAB
GeoProps            = np.ndarray                # [cbh, cth, phase, delta]
CldMatrix           = np.ndarray                # m_ext | m_asy | m_ssa  (heights×λ)
AeronetProf         = np.ndarray                # (Nz, 3)  [v_weight, v_aod_550, v_ext_550]
AeronetInterp       = np.ndarray                # (4, M)   λ | AOD | SSA | ASY
CloudProperties     = Tuple[GeoProps, CldMatrix, CldMatrix, CldMatrix]
AerosolProperties   = Tuple[AeronetProf, Union[AeronetInterp, None]]


# ──────────────────────────────────────────────────────────────────────────────
# UTILIDADES
# ──────────────────────────────────────────────────────────────────────────────
def _validate_optics(ext, ssa, asy, label):
    if not all(np.all(np.isfinite(v)) for v in (ext, ssa, asy)):
        raise ValueError(f"Propiedades ópticas no finitas en {label}.")
    if np.any(ext < 0) or np.any((ssa < 0) | (ssa > 1)) or np.any(np.abs(asy) >= 1):
        raise ValueError(f"Propiedades ópticas fuera de rango físico en {label}.")


def _read_column(path: Path) -> np.ndarray:
    """Lee un fichero de una sola columna de floats (espaciado libre)."""
    # ‣ FIX 1 : evitar el TypeError → usar keyword dtype o, más simple, np.loadtxt
    return np.loadtxt(path, dtype=float)


def _read_template(path: Path) -> List[str]:
    """Lee un archivo de plantilla y devuelve sus líneas (incluye saltos NL)."""
    return path.read_text(encoding="utf-8").splitlines()


def _write_text(path: Path, lines: Sequence[str]) -> None:
    """Escribe un archivo línea a línea añadiendo '\n'."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


# ──────────────────────────────────────────────────────────────────────────────
# FUNCIÓN PRINCIPAL
# ──────────────────────────────────────────────────────────────────────────────
def particles_artdeco(
    base_path: str | Path,
    date: datetime,
    bool_cld: bool,
    bool_aer: bool,
    bool_sw: bool,
    bool_lw: bool,
    prop_cld: Union[CloudProperties, None],
    prop_aer: Union[AerosolProperties, None],
    *,
    aerosol_lw_file: Union[str, Path, None] = None,
) -> None:
    """
    Escribe las partículas de GAC, CLD y AER para las bandas solicitadas.

    ``base_path`` es INPUTS y ``date`` es la fecha UTC del caso. Nube:
    ``prop_cld=(geometría[base, techo] en km, extinción en m⁻¹, g, SSA)``;
    las matrices tienen filas de capas LW y columnas SW seguidas de LW.
    Aerosol: ``prop_aer=(perfil, espectro)``; perfil SW de tres columnas
    [peso, AOD550 por capa, extinción550 en m⁻¹], espectro [λ, AOD, SSA, g].
    En una ejecución solo LW el espectro puede ser None: basta el AOD550.

    Cada capa activa de nube genera opt_FECHA_N_cld_sw/lw.dat. Aerosoles
    generan opt_FECHA_N_aer_sw.dat solo en SW; en LW se reutiliza el fichero
    existente opt_aerosol_lw.dat y no se calculan nuevas propiedades ópticas.
    ``aerosol_lw_file`` permite indicar ese fichero; por defecto se busca en
    config del caso, INPUTS, INPUTS/resources y ARTDECO-1.2.0/lib/opt.
    Su contenido se conserva y se copia al config LW para hacer el caso
    reproducible. El AOD550 se redistribuye por intersecciones de las mallas
    SW/LW; la suma de la columna se conserva, incluso con capas vacías.
    """
    base_path = Path(base_path)
    if not (bool_sw or bool_lw):
        raise ValueError("Debe seleccionarse SW, LW o ambas bandas.")

    # ------------------------------------------------------------------ #
    # 1. Tipo de escena (GAC / CLD / AER / GAS)
    # ------------------------------------------------------------------ #
    if bool_cld and bool_aer:
        str_type = "GAC"
    elif bool_cld and not bool_aer:
        str_type = "CLD"
    elif not bool_cld and bool_aer:
        str_type = "AER"
    else:
        str_type = "GAS"

    # ------------------------------------------------------------------ #
    # 2. Leer ficheros de niveles y longitudes de onda
    # ------------------------------------------------------------------ #
    z_artdeco_sw = _read_column(base_path / "resources/z_p_ARTDECO_SW.txt")
    z_artdeco_lw = _read_column(base_path / "resources/z_p_ARTDECO_LW.txt")
    λ_sw         = _read_column(base_path / "resources/lambda_ARTDECO_SW.txt")
    λ_lw         = _read_column(base_path / "resources/lambda_ARTDECO_LW.txt")

    # ------------------------------------------------------------------ #
    # 3. Cargar plantilla de particles.py
    # ------------------------------------------------------------------ #
    template_particles = _read_template(base_path / "templates/particles.py")

    # ------------------------------------------------------------------ #
    # 4. Desempacar propiedades
    # ------------------------------------------------------------------ #
    geo = m_ext = m_asy = m_ssa = None
    aer_prof = aer_interp = None

    if bool_cld and prop_cld:
        geo, m_ext, m_asy, m_ssa = prop_cld
        # ‣ FIX 2 : asegurar dtype=float para evitar “setting an array element…”
        geo = np.asarray(geo, dtype=float).ravel()
        if geo.size < 2:
            raise ValueError("La geometría de nube debe incluir cbh y cth.")
        cbh, cth = float(geo[0]), float(geo[1])
        m_ext = np.asarray(m_ext, dtype=float)
        m_asy = np.asarray(m_asy, dtype=float)
        m_ssa = np.asarray(m_ssa, dtype=float)
        if geo.size < 2 or not (np.isfinite(cbh) and np.isfinite(cth) and 0 <= cbh < cth):
            raise ValueError("prop_cld debe contener [geometría(cbh, cth), extinción, asimetría, SSA].")
        if m_ext.ndim != 2 or m_ext.shape != m_asy.shape or m_ext.shape != m_ssa.shape:
            raise ValueError("Las matrices de nube deben tener la misma forma (capas, espectro).")
        _validate_optics(m_ext, m_ssa, m_asy, "nube")
    elif bool_cld:
        raise ValueError("Se solicitó nube sin prop_cld.")

    if bool_aer and prop_aer:
        aer_prof, aer_interp = prop_aer
        aer_prof   = np.asarray(aer_prof,   dtype=float)
        if aer_prof.shape != (z_artdeco_sw.size, 3):
            raise ValueError("El perfil de aerosol debe tener una fila por límite SW y tres columnas.")
        if not np.all(np.isfinite(aer_prof)) or np.any(aer_prof < 0):
            raise ValueError("Perfil de aerosoles con valores negativos o no finitos.")
        if bool_sw:
            aer_interp = np.asarray(aer_interp, dtype=float)
            if aer_interp.shape != (4, λ_sw.size) or not np.allclose(aer_interp[0], λ_sw):
                raise ValueError("El espectro de aerosol SW debe contener [λ, AOD, SSA, g] en la malla SW.")
            _validate_optics(aer_interp[1], aer_interp[2], aer_interp[3], "aerosol SW")
    elif bool_aer:
        raise ValueError("Se solicitó aerosol sin prop_aer.")

    # ------------------------------------------------------------------ #
    # 5. Preparativos comunes
    # ------------------------------------------------------------------ #
    fmt_date       = date.strftime("%Y%m%d%H")
    reference_idx = np.flatnonzero(np.isclose(λ_sw, 0.55))
    if reference_idx.size != 1:
        raise ValueError("lambda_ARTDECO_SW debe incluir exactamente una longitud 0.55 µm.")
    reference_idx = int(reference_idx[0])
    if bool_aer and bool_sw and np.any(aer_prof[:, 1] > 0) and aer_interp[1, reference_idx] <= 0:
        raise ValueError("Los aerosoles presentes requieren AOD550 positivo.")
    if np.any(np.diff(z_artdeco_sw) <= 0) or z_artdeco_sw[0] <= 0:
        raise ValueError("Los límites de capas SW deben ser positivos y crecientes.")
    # SW atmosphere starts at z_SW[0]; each row denotes [z_SW[i], z_SW[i+1]].
    # The last boundary has no layer and cannot carry an optical depth.
    aerosol_lower = z_artdeco_sw
    aerosol_upper = np.r_[z_artdeco_sw[1:], z_artdeco_sw[-1]]
    if bool_aer and aer_prof[-1, 1] != 0:
        raise ValueError("La última altura SW es un límite superior sin capa; AOD debe ser cero.")
    if bool_lw and (not np.all(np.isfinite(z_artdeco_lw)) or z_artdeco_lw[0] < 0
                    or np.any(np.diff(z_artdeco_lw) <= 0)):
        raise ValueError("Los límites de capas LW deben ser no negativos y crecientes.")

    def _particle_config(rows: list[str]) -> list[str]:
        """Sustituye solo la tabla; cualquier número de capas conserva el solver."""
        first = next(i for i, line in enumerate(template_particles)
                     if line.strip().startswith("Particle_option = ["))
        last = next(i for i in range(first + 1, len(template_particles))
                    if template_particles[i].strip() == "]")
        return template_particles[:first + 1] + rows + ["            ]"] + template_particles[last + 1:]

    # ------------------------------------------------------------------ #
    # 6. Cálculo COD 550 nm por capa de nube (si procede)
    # ------------------------------------------------------------------ #
    v_cod_550: np.ndarray | None = None            # se crea sólo si hay nube
    layers_cld: np.ndarray | None = None

    if bool_cld:
        ncloud = m_ext.shape[0]
        expected_spectrum = λ_sw.size + (λ_lw.size if bool_lw else 0)
        if z_artdeco_lw.size < ncloud + 1 or m_ext.shape[1] < expected_spectrum:
            raise ValueError("Faltan límites de capas o longitudes de onda para las matrices de nube.")
        cloud_edges = z_artdeco_lw[:ncloud + 1]
        if np.any(np.diff(cloud_edges) <= 0) or cbh < cloud_edges[0] or cth > cloud_edges[-1]:
            raise ValueError("Geometría de nube fuera de los límites verticales disponibles.")
        # Intersección de cada capa con [cbh, cth]; funciona también para una sola capa.
        thickness_m = np.maximum(0.0, np.minimum(cloud_edges[1:], cth)
                                 - np.maximum(cloud_edges[:-1], cbh)) * 1e3
        v_cod_550 = m_ext[:, reference_idx] * thickness_m
        layers_cld = np.flatnonzero(v_cod_550 > 0)

    # ------------------------------------------------------------------ #
    # 7. Capas de aerosol con AOD ≠ 0
    # ------------------------------------------------------------------ #
    if bool_aer:
        indices_aer_sw = np.flatnonzero(aer_prof[:, 1] > 0)
        layers_aer_sw = aerosol_lower[indices_aer_sw]

    # La óptica LW es un recurso preexistente, nunca un espectro SW extrapolado.
    lw_aerosol_source = None
    if bool_lw and bool_aer:
        dir_lw = base_path / str_type / "LW" / f"LW_{fmt_date}" / "config"
        if aerosol_lw_file is not None:
            candidates = [Path(aerosol_lw_file)]
        else:
            candidates = [dir_lw / "opt_aerosol_lw.dat", base_path / "opt_aerosol_lw.dat",
                          base_path / "resources/opt_aerosol_lw.dat",
                          base_path.parent / "ARTDECO-1.2.0/lib/opt/opt_aerosol_lw.dat"]
        lw_aerosol_source = next((file for file in candidates if file.is_file()), None)
        if lw_aerosol_source is None:
            raise FileNotFoundError("AER/GAC LW requiere el fichero existente opt_aerosol_lw.dat. "
                                    "Colócalo en INPUTS/resources o indica aerosol_lw_file; "
                                    "no se generará un espectro LW alternativo.")
        optical_lines = lw_aerosol_source.read_text(encoding="utf-8").splitlines()
        try:
            n_wavelengths = int(optical_lines[10].strip())
            lw_table = np.asarray([list(map(float, line.split()))
                                   for line in optical_lines[11:11 + n_wavelengths]], dtype=float)
        except (ValueError, IndexError) as exc:
            raise ValueError(f"Tabla óptica LW no reconocida: {lw_aerosol_source}") from exc
        if (n_wavelengths < 2 or lw_table.shape != (n_wavelengths, 5)
                or np.any(~np.isfinite(lw_table)) or np.any(np.diff(lw_table[:, 0]) <= 0)
                or np.any(lw_table[:, 0] <= 0) or np.any(lw_table[:, 1] < 2)):
            raise ValueError("opt_aerosol_lw.dat debe ser la tabla HG existente de cinco columnas, finita y creciente.")
        _validate_optics(lw_table[:, 2], lw_table[:, 3], lw_table[:, 4], "opt_aerosol_lw.dat")
        reference = np.flatnonzero(np.isclose(lw_table[:, 0], 0.55))
        if (reference.size != 1 or lw_table[reference[0], 2] <= 0
                or lw_table[0, 0] > λ_lw[0] or lw_table[-1, 0] < λ_lw[-1] - 1e-5):
            raise ValueError("opt_aerosol_lw.dat requiere referencia550 positiva y cobertura de la malla LW.")
        # Cada fila SW representa una capa uniforme. El solapamiento reparte
        # su AOD entre las capas LW sin seleccionar por número de fila activa.
        overlap = np.maximum(0.0, np.minimum(z_artdeco_lw[1:, None], aerosol_upper[None, :])
                             - np.maximum(z_artdeco_lw[:-1, None], aerosol_lower[None, :]))
        fractions = np.divide(overlap, aerosol_upper - aerosol_lower,
                              out=np.zeros_like(overlap), where=aerosol_upper > aerosol_lower)
        aod_lw = fractions @ aer_prof[:, 1]
        if not np.isclose(aod_lw.sum(), aer_prof[:, 1].sum(), rtol=1e-10, atol=1e-12):
            raise ValueError("La malla LW no contiene todo el perfil de aerosoles SW.")

    # ================================================================== #
    #                       GENERACIÓN DE ARCHIVOS
    # ================================================================== #
    tmp_sw: list[str] | None = None
    tmp_lw: list[str] | None = None

    # ------------- PARTICLES SW -------------
    if bool_sw:
        rows_sw = []
        if bool_aer:
            for idx, (layer_index, z) in enumerate(zip(indices_aer_sw, layers_aer_sw), start=1):
                rows_sw.append(
                    f'   ["{fmt_date}_{idx}_aer_sw", False, True, True, '
                    f'{aer_prof[layer_index, 1]:.8e}, "layer", {z:.3f}],',
                )

        if bool_cld:
            for idx, z in enumerate(layers_cld, start=1):
                rows_sw.append(
                    f'   ["{fmt_date}_{idx}_cld_sw", False, True, True, '
                    f'{v_cod_550[z]:.8e}, "layer", {cloud_edges[z]:.3f}],',
                )
        tmp_sw = _particle_config(rows_sw)

    # ------------- PARTICLES LW -------------
    if bool_lw:
        rows_lw = []
        if bool_aer:
            for idx in np.flatnonzero(aod_lw > 0):
                rows_lw.append(
                    f'   ["aerosol_lw", False, True, True, {aod_lw[idx]:.8e}, '
                    f'"layer", {z_artdeco_lw[idx]:.3f}],'
                )

        if bool_cld:
            for idx, z in enumerate(layers_cld, start=1):
                rows_lw.append(
                    f'   ["{fmt_date}_{idx}_cld_lw", False, True, True, '
                    f'{v_cod_550[z]:.8e}, "layer", {cloud_edges[z]:.3f}],',
                )
        tmp_lw = _particle_config(rows_lw)

    # ------------------------------------------------------------------ #
    # 8. Escribir archivos particles.py
    # ------------------------------------------------------------------ #
    if bool_sw and tmp_sw:
        dir_sw = base_path / "" / str_type / "SW" / f"SW_{fmt_date}" / "config"
        _write_text(dir_sw / "particles.py", tmp_sw)

    if bool_lw and tmp_lw:
        dir_lw = base_path / str_type / "LW" / f"LW_{fmt_date}" / "config"
        _write_text(dir_lw / "particles.py", tmp_lw)
        if lw_aerosol_source is not None:
            destination = dir_lw / "opt_aerosol_lw.dat"
            if lw_aerosol_source.resolve() != destination.resolve():
                shutil.copyfile(lw_aerosol_source, destination)

    # ------------------------------------------------------------------ #
    # 9. Plantilla común de archivos ópticos (*opt_X.dat*)
    # ------------------------------------------------------------------ #
    if not bool_cld and not (bool_aer and bool_sw):
        return
    opt_template_lines = _read_template(base_path / "opt_X.dat")

    def _write_opt(
        directory: Path,
        file_name: str,
        wavelengths: np.ndarray,
        ext: np.ndarray,
        ssa_: np.ndarray,
        asy_: np.ndarray,
    ) -> None:
        wavelengths = np.asarray(wavelengths, dtype=float)
        ext, ssa_, asy_ = [np.asarray(v, dtype=float)[:len(wavelengths)] for v in (ext, ssa_, asy_)]
        if any(v.shape != wavelengths.shape for v in (ext, ssa_, asy_)):
            raise ValueError("Las columnas ópticas deben tener la misma longitud que el espectro.")
        _validate_optics(ext, ssa_, asy_, file_name)
        lines      = opt_template_lines[:11]
        lines[10]  = str(len(wavelengths))          # línea 11 en MATLAB → idx 10
        for i, wav in enumerate(wavelengths, start=1):
            lines.append(
                f"    {wav:.6e}    190     {ext[i-1]:.6e}     "
                f"{ssa_[i-1]:.6e}    {asy_[i-1]:.6e}"
            )
        _write_text(directory / file_name, lines)

    # ------------------------------------------------------------------ #
    # 10. Archivos ópticos SW
    # ------------------------------------------------------------------ #
    if bool_sw:
        dir_sw = base_path / str_type / "SW" / f"SW_{fmt_date}" / "config"

        # nube
        if bool_cld:
            for idx, z in enumerate(layers_cld, start=1):
                _write_opt(
                    dir_sw,
                    f"opt_{fmt_date}_{idx}_cld_sw.dat",
                    λ_sw,
                    m_ext[z],
                    m_ssa[z],
                    m_asy[z],
                )

        # aerosol
        if bool_aer:
            for idx, layer_index in enumerate(indices_aer_sw, start=1):
                dz = aerosol_upper[layer_index] - aerosol_lower[layer_index]
                # ARTDECO normaliza el espectro por Cext550; conservar el AOD de la capa.
                spectral_ratio = aer_interp[1] / aer_interp[1, reference_idx]
                ext_layer = aer_prof[layer_index, 1] * spectral_ratio / (dz * 1e3)
                _write_opt(
                    dir_sw,
                    f"opt_{fmt_date}_{idx}_aer_sw.dat",
                    aer_interp[0],
                    ext_layer,
                    aer_interp[2],
                    aer_interp[3],
                )

    # ------------------------------------------------------------------ #
    # 11. Archivos ópticos LW  (sólo nube)
    # ------------------------------------------------------------------ #
    if bool_lw and bool_cld:
        dir_lw = base_path / str_type / "LW" / f"LW_{fmt_date}" / "config"

        for idx, z in enumerate(layers_cld, start=1):
            # λ_lw + canal de referencia 0.55 µm, localizado por su valor.
            wavs = np.insert(λ_lw, 0, λ_sw[reference_idx])
            ext  = np.insert(m_ext[z, λ_sw.size:], 0, m_ext[z, reference_idx])
            ssa_ = np.insert(m_ssa[z, λ_sw.size:], 0, m_ssa[z, reference_idx])
            asy_ = np.insert(m_asy[z, λ_sw.size:], 0, m_asy[z, reference_idx])

            _write_opt(
                dir_lw,
                f"opt_{fmt_date}_{idx}_cld_lw.dat",
                wavs,
                ext,
                ssa_,
                asy_,
            )
