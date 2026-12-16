#!/usr/bin/env python3
"""Build a Spanish PowerPoint presentation from analyze_six_cases.py JSON."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.util import Inches, Pt


NAVY = RGBColor(10, 22, 39)
PANEL = RGBColor(22, 39, 58)
TEAL = RGBColor(56, 207, 190)
AMBER = RGBColor(255, 196, 92)
WHITE = RGBColor(246, 249, 251)
MUTED = RGBColor(178, 194, 206)
RED = RGBColor(246, 119, 104)
FIG_COLORS = {"down": "#35c9b8", "up": "#f6bd60", "net": "#7ea6f7", "heat": "#f67768"}


def rgb(hex_value):
    return RGBColor.from_string(hex_value.strip("#"))


def shape_text(slide, x, y, w, h, text, size=16, color=WHITE, bold=False,
               align=PP_ALIGN.LEFT):
    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = box.text_frame
    tf.clear()
    tf.word_wrap = True
    tf.margin_left = Inches(0.02)
    tf.margin_right = Inches(0.02)
    tf.margin_top = Inches(0.02)
    tf.margin_bottom = Inches(0.02)
    for i, line in enumerate(str(text).split("\n")):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.text = line
        p.alignment = align
        p.space_after = Pt(5)
        for run in p.runs:
            run.font.name = "Aptos"
            run.font.size = Pt(size)
            run.font.bold = bold
            run.font.color.rgb = color
    return box


def panel(slide, x, y, w, h):
    box = slide.shapes.add_shape(1, Inches(x), Inches(y), Inches(w), Inches(h))
    box.fill.solid()
    box.fill.fore_color.rgb = PANEL
    box.line.fill.background()
    return box


def new_slide(prs, title, kicker="RESULTADOS", footer="Barcelona · 16 enero 2025 · 12:00 UTC"):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    bg = slide.background.fill
    bg.solid()
    bg.fore_color.rgb = NAVY
    shape_text(slide, 0.62, 0.35, 12.0, 0.32, kicker.upper(), 11, TEAL, True)
    shape_text(slide, 0.62, 0.77, 12.0, 0.68, title, 27, WHITE, True)
    shape_text(slide, 0.62, 7.13, 11.8, 0.22, footer, 9, MUTED)
    shape_text(slide, 12.48, 7.10, 0.35, 0.25, str(len(prs.slides)), 9, MUTED, align=PP_ALIGN.RIGHT)
    return slide


def card(slide, x, y, w, h, label, value, detail="", accent=TEAL):
    panel(slide, x, y, w, h)
    shape_text(slide, x + 0.18, y + 0.14, w - 0.36, 0.3, label.upper(), 10, MUTED, True)
    shape_text(slide, x + 0.18, y + 0.52, w - 0.36, 0.53, value, 22, accent, True)
    if detail:
        shape_text(slide, x + 0.18, y + 1.11, w - 0.36, h - 1.15, detail, 11, WHITE)


def bullets(slide, x, y, w, lines, size=15, gap=0.72):
    for i, line in enumerate(lines):
        shape_text(slide, x, y + i * gap, w, gap - 0.08, "•  " + line, size, WHITE)


def table(slide, x, y, widths, headers, data, row_height=0.54, font=12):
    total = sum(widths)
    panel(slide, x, y, total, row_height * (len(data) + 1) + 0.04)
    start = x
    for j, header in enumerate(headers):
        shape_text(slide, start + 0.13, y + 0.11, widths[j] - 0.2, row_height - 0.13,
                   header, font, TEAL, True)
        start += widths[j]
    for i, row in enumerate(data, 1):
        start = x
        for j, cell in enumerate(row):
            shape_text(slide, start + 0.13, y + i * row_height + 0.09,
                       widths[j] - 0.2, row_height - 0.12, cell, font, WHITE)
            start += widths[j]


def plt_style():
    plt.rcParams.update({"font.size": 11, "axes.titlesize": 13,
                         "axes.labelsize": 11, "figure.facecolor": "#16273a",
                         "axes.facecolor": "#16273a", "axes.edgecolor": "#9fb2c2",
                         "axes.labelcolor": "#f6f9fb", "text.color": "#f6f9fb",
                         "xtick.color": "#b2c2ce", "ytick.color": "#b2c2ce",
                         "grid.color": "#63788b", "savefig.facecolor": "#16273a"})


def plot_case_flux(case, destination):
    f = case["flux"]
    fig, ax = plt.subplots(figsize=(9.3, 5.5), dpi=150)
    z = f["altitude_km"]
    for name, values, color in (("Descendente", f["down_w_m2"], FIG_COLORS["down"]),
                                ("Ascendente", f["up_w_m2"], FIG_COLORS["up"]),
                                ("Neto hacia abajo", f["net_down_w_m2"], FIG_COLORS["net"])):
        ax.plot(values, z, label=name, color=color, linewidth=2.2)
    ax.axvline(0, color="#b2c2ce", linewidth=0.7)
    ax.set(xlabel="Flujo integrado (W m⁻²)", ylabel="Altura (km)", ylim=(0, 50))
    ax.grid(alpha=0.23)
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    fig.tight_layout()
    fig.savefig(destination)
    plt.close(fig)


def plot_case_heat(case, destination):
    h = case["heating"]
    fig, axes = plt.subplots(1, 2, figsize=(9.3, 5.5), dpi=150)
    for ax, upper, title in ((axes[0], 12, "Troposfera (0–12 km)"),
                             (axes[1], 50, "Columna completa (0–50 km)")):
        ax.plot(h["warming_k_day"], h["midpoint_km"], color=FIG_COLORS["heat"], linewidth=2.4)
        ax.axvline(0, color="#b2c2ce", linewidth=0.7)
        ax.set(xlabel="K día⁻¹", ylabel="Altura (km)", ylim=(0, upper), title=title)
        ax.grid(alpha=0.23)
    fig.tight_layout()
    fig.savefig(destination)
    plt.close(fig)


def plot_case_diagnostics(case, destination):
    """Show the heating-divergence profile and the internal k-band contributions."""
    h, spectral = case["heating"], case["spectral"]["bands"]
    fig, axes = plt.subplots(1, 2, figsize=(9.3, 5.5), dpi=150)
    axes[0].plot(h["net_rate_w_m2_m"], h["midpoint_km"],
                 color=FIG_COLORS["heat"], linewidth=2.1)
    axes[0].axvline(0, color="#b2c2ce", linewidth=0.7)
    axes[0].set(xlabel="Divergencia (W m⁻² m⁻¹)", ylabel="Altura (km)",
                ylim=(0, 50), title="Tasa radiativa neta")
    axes[0].grid(alpha=0.23)
    ordered = sorted(spectral, key=lambda b: b["wavelength_um"])
    axes[1].scatter([b["wavelength_um"] for b in ordered],
                    [b["surface_down_w_m2"] for b in ordered],
                    color=FIG_COLORS["down"], s=16, alpha=0.9)
    axes[1].set(xlabel="Longitud de onda de la banda (µm)",
                ylabel="Aporte descendente al suelo (W m⁻²)",
                title="Desglose k-distribución")
    axes[1].grid(alpha=0.23)
    fig.tight_layout()
    fig.savefig(destination)
    plt.close(fig)


def plot_deltas(index, band, destination):
    cld, aer, gac = [index[(scene, band)] for scene in ("CLD", "AER", "GAC")]
    z = gac["flux"]["altitude_km"]
    fig, ax = plt.subplots(figsize=(9.3, 5.5), dpi=150)
    for label, reference, color in (("GAC − CLD (incremento aerosol)", cld, FIG_COLORS["down"]),
                                    ("GAC − AER (incremento nube)", aer, FIG_COLORS["up"])):
        values = [a - b for a, b in zip(gac["flux"]["net_down_w_m2"],
                                      reference["flux"]["net_down_w_m2"])]
        ax.plot(values, z, label=label, color=color, linewidth=2.2)
    ax.axvline(0, color="#b2c2ce", linewidth=0.7)
    ax.set(xlabel="Diferencia de flujo neto hacia abajo (W m⁻²)", ylabel="Altura (km)", ylim=(0, 50))
    ax.grid(alpha=0.23)
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(destination)
    plt.close(fig)


def optics_rows(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    n = int(lines[10].strip())
    return [[float(v) for v in line.split()] for line in lines[11:11 + n]]


def plot_lw_optics(path, destination):
    records = optics_rows(path)
    x = [r[0] for r in records]
    ref = records[0][2]
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 4.0), dpi=150)
    for ax, values, title, color in (
        (axes[0], [r[2] / ref for r in records], "Extinción / extinción 0,55 µm", FIG_COLORS["down"]),
        (axes[1], [r[3] for r in records], "SSA", FIG_COLORS["up"]),
        (axes[2], [r[4] for r in records], "Factor g", FIG_COLORS["net"]),
    ):
        ax.plot(x, values, marker="o", markersize=2.7, color=color, linewidth=1.7)
        ax.axvspan(40, 50, color="#f67768", alpha=0.16)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("Longitud de onda (µm)")
        ax.grid(alpha=0.22)
        ax.set_xlim(0, 50)
    fig.tight_layout()
    fig.savefig(destination)
    plt.close(fig)


def surface_values(case):
    path = Path(case["config"]) / "surface.py"
    source = path.read_text(encoding="utf-8")
    values = {}
    for key in ("Surface_temperature", "Surface_albedo", "Surface_emissivity"):
        found = re.search(rf"(?m)^{key}\s*=\s*([-+0-9.eE]+)", source)
        if found:
            values[key] = float(found.group(1))
    return values


def short(value, ndigits=3):
    return f"{value:.{ndigits}f}"


def case_sources(case):
    band = case["band"]
    lines = ["Geometría: Barcelona (41,38° N; 2,11° E), 12:00 UTC.",
             "Atmósfera: AFGL US estándar; no es sondeo del día."]
    if case["scene"] in ("AER", "GAC"):
        lines.append("MPLNET V3/L1/AER: extinción vertical del 16/01/2025, centro 11:59:30 UTC.")
        lines.append("AERONET ALM15: inversión del 17/01/2025 09:25:44 UTC; AOD550 normalizada.")
    if case["scene"] in ("CLD", "GAC"):
        lines.append("Nube de hielo sintética: 8–10 km, temperatura AFGL y óptica de Baran.")
    if band == "SW":
        lines.append("Albedo SW de la misma inversión AERONET para los tres casos; tabla surfalb_2025011612_sw.dat.")
    else:
        lines.append("Superficie LW: media NOAA-20 de enero a las 12 UTC, 2019–2022 (340 muestras); no observación de 2025.")
        if case["scene"] in ("AER", "GAC"):
            lines.append("Aerosol LW: tabla continental/GEISA proporcionada; 40–50 µm prolongado constante.")
    return lines


def make_presentation(analysis, out, figures, selected=None, sensitivity=None):
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    plt_style()
    figures.mkdir(parents=True, exist_ok=True)
    index = {(c["scene"], c["band"]): c for c in analysis["cases"]}
    inputs = analysis["input_files"]

    heading = (f"ARTDECO: caso {selected[0]} · {selected[1]}" if selected
               else "ARTDECO: seis escenarios radiativos")
    slide = new_slide(prs, heading, "PRESENTACIÓN CIENTÍFICA",
                      "Modelo ARTDECO 1.2.0 · Fortran/DISORT · análisis reproducible")
    shape_text(slide, 0.78, 1.88, 11.7, 1.2,
               "CLD, AER y GAC  ×  onda corta (SW) y onda larga (LW)", 27, TEAL, True)
    shape_text(slide, 0.78, 3.16, 11.8, 1.1,
               "Barcelona · 16/01/2025 12:00 UTC\nEscena diagnóstica con observaciones y supuestos explícitos", 19, WHITE)
    card(slide, 0.78, 5.05, 3.7, 1.38, "Ejecuciones", "6 de 6", accent=TEAL)
    card(slide, 4.83, 5.05, 3.7, 1.38, "Tablas finitas", "30 de 30", accent=TEAL)
    card(slide, 8.88, 5.05, 3.7, 1.38, "Perfil", "31 niveles", accent=AMBER)

    slide = new_slide(prs, "Qué significa este experimento", "LECTURA CORRECTA")
    bullets(slide, 0.8, 1.75, 11.6, [
        "Se calculan flujos y calentamiento instantáneos para seis configuraciones controladas.",
        "AERONET aporta carga óptica; MPLNET aporta reparto vertical. La nube de 8–10 km es sintética.",
        "La atmósfera es AFGL estándar; el caso no reproduce íntegramente el estado meteorológico observado.",
        "ALM15 es un producto provisional y se midió 21 h 25 min después del objetivo.",
        "Los resultados finitos validan la ejecución, no la fidelidad frente a flujos radiométricos medidos.",
    ], size=18, gap=0.91)

    slide = new_slide(prs, "Matriz de escenas y bandas", "DISEÑO EXPERIMENTAL")
    table(slide, 0.78, 1.78, [1.45, 2.55, 2.55, 4.9],
          ["Escena", "SW 0,350–0,408 µm", "LW 4–50 µm", "Componentes"],
          [("CLD", "Nube", "Nube", "Gases + nube sintética"),
           ("AER", "Aerosol", "Aerosol", "Gases + aerosol AERONET/MPLNET"),
           ("GAC", "Nube + aerosol", "Nube + aerosol", "Gases + ambos componentes")], row_height=0.74, font=14)
    bullets(slide, 0.85, 5.0, 11.6, [
        "Dentro de cada banda: GAC−CLD estima el incremento del aerosol con nube; GAC−AER, el de la nube con aerosol.",
        "AER−CLD cambia dos componentes; no es un efecto aislado. No hay escenario de solo gases.",
    ], size=15, gap=0.7)

    slide = new_slide(prs, "Fuentes, modelos y procedencia", "ENTRADAS")
    table(slide, 0.69, 1.65, [2.2, 4.25, 5.45], ["Fuente", "Aporta", "Uso en estos casos"],
          [("AERONET", "AOD y propiedades espectrales", "ALM15 local; 17/01/2025 09:25:44 UTC"),
           ("MPLNET", "Extinción por altura", "V3/L1/AER; 16/01/2025 11:59:30 UTC"),
           ("AFGL US", "Perfil gaseoso y térmico", "Estándar, no radiosondeo fechado"),
           ("NOAA-20", "Temperatura y emisividad", "Media enero/12 UTC 2019–2022; n=340"),
           ("Baran", "Óptica de hielo", "Tablas aplicadas a nube sintética"),
           ("GEISA/continental", "Óptica espectral aerosol LW", "Tabla local; origen detallado no acreditado")], row_height=0.7, font=12)

    slide = new_slide(prs, "Entradas congeladas y trazabilidad", "REPRODUCIBILIDAD")
    table(slide, 0.7, 1.7, [2.65, 6.2, 2.9], ["Entrada", "Archivo", "SHA-256 (12 primeros)"],
          [("MPLNET", Path(inputs["mplnet"]["path"]).name, inputs["mplnet"]["sha256"][:12]),
           ("AERONET", Path(inputs["aeronet"]["path"]).name, inputs["aeronet"]["sha256"][:12]),
           ("Aerosol LW", Path(inputs["aerosol_lw"]["path"]).name, inputs["aerosol_lw"]["sha256"][:12])],
          row_height=0.72, font=13)
    bullets(slide, 0.85, 5.0, 11.5, [
        "Cada intento conserva configuración, referencias ópticas, logs y cinco tablas de salida.",
        "Los hashes identifican bytes exactos; no acreditan por sí mismos procedencia científica.",
    ], size=16, gap=0.75)

    slide = new_slide(prs, "Fuentes disponibles que este lote no utiliza", "DECISIONES DE ENTRADA")
    table(slide, 0.74, 1.72, [2.35, 4.45, 5.05], ["Fuente", "Motivo", "Sustitución efectiva"],
          [("Radiosondeo", "No se seleccionó un sondeo fechado para este lote.",
            "Perfil atmosférico AFGL US estándar."),
           ("CAMS O₃", "No se activó una entrada CAMS coincidente.",
            "Ozono incluido en AFGL US estándar."),
           ("NOAA-20 2025", "El NetCDF termina en 2022: no hay muestra del día.",
            "Media espacial local de enero/12 UTC (2019–2022; n=340).")],
          row_height=0.87, font=12)
    shape_text(slide, 0.84, 5.38, 11.4, 0.82,
               "Estas sustituciones son parte de la definición del experimento y limitan cualquier comparación con el cielo real de enero de 2025.",
               16, AMBER)

    slide = new_slide(prs, "Cómo se transforma el aerosol", "MÉTODO")
    bullets(slide, 0.8, 1.7, 11.7, [
        "AERONET: AOD espectral → interpolación logarítmica → AOD a 0,55 µm.",
        "MPLNET: extinción por altura → pesos positivos por capa → normalización a AOD550.",
        "SW: AOD, SSA y g por longitud de onda; los bordes fuera de canales se prolongan con supuestos.",
        "LW: la misma AOD550 por capas se combina con cocientes de extinción y SSA/g de la tabla continental.",
        "ARTDECO usa τ(λ)=τ(0,55)·Cext(λ)/Cext(0,55); la escala absoluta de Cext se cancela.",
    ], size=17, gap=0.94)

    slide = new_slide(prs, "Las siete plantillas: núcleo de configuración", "ARQUITECTURA")
    table(slide, 0.72, 1.65, [2.25, 9.7], ["Plantilla", "Finalidad"],
          [("main.py", "Escena, componentes, solver, formato y rutas."),
           ("kdis.py", "Dominio espectral y absorción gaseosa."),
           ("disort.py", "Flujos, emisión térmica, 10 streams y convergencia."),
           ("atmosphere.py", "Perfil y unidades de presión, temperatura y gases."),
           ("geometrics.py", "Geometría solar y de observación."),
           ("surface.py", "Albedo/reflectancia, temperatura y condición inferior."),
           ("particles.py", "Capas, opacidades de referencia y tablas ópticas.")], row_height=0.64, font=12)

    slide = new_slide(prs, "Archivos científicos que completan las plantillas", "CONTRATO DE DATOS")
    table(slide, 0.7, 1.67, [4.45, 7.45], ["Archivo o familia", "Por qué interviene"],
          [("kdis_gamesw_1 / kdis_gamelw_1", "Absorción de CO₂, O₃ y H₂O en cada dominio espectral."),
           ("lambda_ARTDECO_*.txt; z_p_ARTDECO_*.txt", "Mallas de longitud de onda y altura para la preparación."),
           ("lambda_Baran; sca/abs/asym_coef_Baran", "Óptica de hielo del cirro sintético CLD y GAC."),
           ("surfalb_2025011612_sw.dat", "Albedo espectral SW; el valor constante de surface.py no se usa."),
           ("opt_aerosol_lw.dat", "Cocientes de extinción, SSA y g del aerosol LW en AER/GAC.")],
          row_height=0.78, font=12)

    slide = new_slide(prs, "Archivos de salida y significado", "LECTURA DE RESULTADOS")
    table(slide, 0.7, 1.7, [5.4, 6.55], ["Archivo ARTDECO", "Magnitud"],
          [("Integrated_flux.dat", "F↓, F↑ y F neto por altura (W m⁻²)."),
           ("Incoming_radiation_flux.dat", "Espectro de entrada declarado por el motor."),
           ("Kdis_bands_flux.dat", "Desglose de flujo por bandas k-distribución."),
           ("Net_radiative_heating_rate.dat", "Divergencia radiativa por espesor (W m⁻² m⁻¹)."),
           ("Warming_rate.dat", "Tendencia térmica por capa (K día⁻¹).")], row_height=0.72, font=12)

    slide = new_slide(prs, "Controles aplicados a los seis casos", "CALIDAD NUMÉRICA")
    bullets(slide, 0.8, 1.72, 11.6, [
        "Se exige finalización de ARTDECO, cinco tablas presentes y todos los números finitos.",
        "Las 31 alturas de flujo son decrecientes y los flujos ascendentes/descendentes no son negativos.",
        "La AOD550 se conserva al distribuir aerosol en capas SW y LW.",
        "Dentro de cada banda se contrastan atmósfera, geometría, superficie y componentes compartidos.",
        "La integral del calentamiento se confronta con Fnet(TOA) − Fnet(superficie).",
    ], size=17, gap=0.95)

    if sensitivity is not None:
        other = {(c["scene"], c["band"]): c for c in sensitivity["cases"]}
        rows = []
        for scene in ("CLD", "AER", "GAC"):
            for band in ("SW", "LW"):
                first, second = index[(scene, band)], other[(scene, band)]
                flux_a, flux_b = first["flux"], second["flux"]
                rows.append((f"{scene} {band}",
                             f"{flux_b['surface_down_w_m2'] - flux_a['surface_down_w_m2']:+.5f}",
                             f"{flux_b['toa_up_w_m2'] - flux_a['toa_up_w_m2']:+.5f}",
                             f"{flux_b['surface_net_down_w_m2'] - flux_a['surface_net_down_w_m2']:+.5f}"))
        slide = new_slide(prs, "Sensibilidad angular: 10 frente a 16 streams", "CONVERGENCIA")
        table(slide, 0.8, 1.85, [2.4, 2.7, 2.7, 3.65],
              ["Caso", "Δ F↓ suelo", "Δ F↑ TOA", "Δ Fnet suelo"], rows,
              row_height=0.58, font=13)
        shape_text(slide, 0.96, 6.44, 11.4, 0.42,
                   "Diferencias 16 − 10 en W m⁻². Ensayo angular; no sustituye una convergencia de malla vertical.",
                   13, AMBER)

    for scene in ("CLD", "AER", "GAC"):
        for band in ("SW", "LW"):
            if selected and (scene, band) != selected:
                continue
            case = index[(scene, band)]
            code = f"{scene}_{band}"
            f, h, p = case["flux"], case["heating"], case["particles"]
            s = surface_values(case)
            slide = new_slide(prs, f"{scene} · {band}: configuración y fuentes", "FICHA DE CASO")
            card(slide, 0.72, 1.65, 3.7, 1.42, "Nube", f"{p['cloud_layers']} capas",
                 f"AOD550 = {p['cloud_aod550']:.5f}", accent=AMBER)
            card(slide, 4.82, 1.65, 3.7, 1.42, "Aerosol", f"{p['aerosol_layers']} capas", accent=TEAL)
            card(slide, 8.92, 1.65, 3.7, 1.42, "AOD550 aerosol", short(p["aerosol_aod550"], 5), accent=TEAL)
            panel(slide, 0.72, 3.35, 11.9, 3.25)
            bullets(slide, 0.97, 3.56, 11.35, case_sources(case), size=13.5, gap=0.45)

            flux_fig = figures / f"{code}_flujos.png"
            plot_case_flux(case, flux_fig)
            slide = new_slide(prs, f"{scene} · {band}: flujos integrados", "RESULTADO 1 / FLUJOS")
            slide.shapes.add_picture(str(flux_fig), Inches(0.66), Inches(1.58), width=Inches(8.42), height=Inches(5.25))
            card(slide, 9.35, 1.62, 3.3, 1.44, "F↓ superficie", short(f["surface_down_w_m2"]), "W m⁻²")
            card(slide, 9.35, 3.22, 3.3, 1.44, "F↑ TOA", short(f["toa_up_w_m2"]),
                 f"Fnet TOA={f['toa_net_down_w_m2']:.3f} W m⁻²", AMBER)
            card(slide, 9.35, 4.82, 3.3, 1.44, "Fnet superficie", short(f["surface_net_down_w_m2"]), "Hacia abajo · W m⁻²", rgb("7ea6f7"))

            heat_fig = figures / f"{code}_calentamiento.png"
            plot_case_heat(case, heat_fig)
            slide = new_slide(prs, f"{scene} · {band}: calentamiento vertical", "RESULTADO 2 / ENERGÍA")
            slide.shapes.add_picture(str(heat_fig), Inches(0.66), Inches(1.58), width=Inches(8.42), height=Inches(5.25))
            card(slide, 9.35, 1.62, 3.3, 1.44, "Balance atmosférico", short(f["atmospheric_absorption_w_m2"]),
                 "Fnet(TOA) − Fnet(suelo) · W m⁻²")
            card(slide, 9.35, 3.22, 3.3, 1.44, "Integral de heating", short(h["column_integral_w_m2"]), "W m⁻²", AMBER)
            low = [(abs(v), z) for v, z in zip(h["warming_k_day"], h["midpoint_km"]) if z <= 12]
            low_max, low_z = max(low)
            card(slide, 9.35, 4.82, 3.3, 1.44, "Máx. |tasa| ≤12 km", short(low_max, 4),
                 f"K día⁻¹ · z={low_z:.1f} km", RED)

            diag_fig = figures / f"{code}_bandas_y_divergencia.png"
            plot_case_diagnostics(case, diag_fig)
            slide = new_slide(prs, f"{scene} · {band}: estructura energética", "RESULTADO 3 / BANDAS")
            slide.shapes.add_picture(str(diag_fig), Inches(0.66), Inches(1.58),
                                     width=Inches(8.42), height=Inches(5.25))
            card(slide, 9.35, 1.62, 3.3, 1.44, "Bandas k", str(len(case["spectral"]["bands"])),
                 "Desglose del solver")
            card(slide, 9.35, 3.22, 3.3, 1.44, "Σ F↓ bandas", short(case["spectral"]["surface_down_sum_w_m2"]),
                 "W m⁻² · salida espectral", AMBER)
            if band == "LW":
                tail = case["spectral"]["surface_down_tail_gt40_fraction"] * 100
                detail = f"{tail:.2f} % del total LW"
            else:
                detail = "Suma SW: escala solar interna"
            card(slide, 9.35, 4.82, 3.3, 1.44, "Lectura", ">40 µm" if band == "LW" else "SW", detail,
                 rgb("7ea6f7"))

            slide = new_slide(prs, f"{scene} · {band}: interpretación y archivos", "RESULTADO 4 / DIAGNÓSTICO")
            temp = s.get("Surface_temperature")
            if band == "LW":
                emissivity = s.get("Surface_emissivity")
                surface_text = (f"LW: T={temp:.2f} K; ε={emissivity:.5f}"
                                if temp is not None and emissivity is not None else "LW: superficie no indicada")
            else:
                surface_text = "SW: albedo espectral AERONET archivado como tabla"
            interpretation = {
                ("CLD", "SW"): "La nube sintética atenúa y redistribuye el flujo UV de esta banda. GAC−CLD permite estimar el incremento aerosol bajo la misma nube.",
                ("CLD", "LW"): "La emisión térmica y la nube sintética configuran el flujo LW. El resultado depende de la atmósfera estándar y la superficie seleccionada.",
                ("AER", "SW"): "El aerosol domina la perturbación particulada en SW. AOD550 proviene de AERONET y la altura de MPLNET; SSA/g y albedo UV incluyen hipótesis de borde.",
                ("AER", "LW"): "El aerosol LW depende de una tabla continental modelada, no de una medición infrarroja del día; 40–50 µm es extensión constante.",
                ("GAC", "SW"): "Combina nube y aerosol; su diferencia frente a CLD o AER a entradas comunes es incremental, no un forzamiento climático total.",
                ("GAC", "LW"): "Combina emisión térmica, nube y aerosol LW modelado. Su interpretación exige la misma reserva sobre composición y extremo espectral.",
            }[(scene, band)]
            panel(slide, 0.72, 1.6, 11.9, 1.25)
            shape_text(slide, 0.96, 1.78, 11.4, 0.92, interpretation, 15, WHITE)
            table(slide, 0.72, 3.08, [5.45, 2.25, 4.2],
                  ["Archivo", "Números finitos", "Uso"],
                  [(name.replace("ARTDECO_", ""), str(case["files"][name]["finite_numbers"]),
                    {"ARTDECO_Integrated_flux.dat": "Perfil de flujos",
                     "ARTDECO_Incoming_radiation_flux.dat": "Espectro de entrada",
                     "ARTDECO_Kdis_bands_flux.dat": "Desglose k-distribución",
                     "ARTDECO_Net_radiative_heating_rate.dat": "Divergencia energética",
                     "ARTDECO_Warming_rate.dat": "K día⁻¹"}[name]) for name in case["files"]], row_height=0.54, font=10.5)
            shape_text(slide, 0.84, 6.49, 11.7, 0.3,
                       f"Superficie: {surface_text} · Advertencias del log: {case['warnings']} · "
                       f"Cierre flujo–heating: {h['closure_residual_w_m2']:+.4f} W m⁻²", 11, AMBER)

    for band in ("SW", "LW"):
        if selected and band != selected[1]:
            continue
        fig = figures / f"comparacion_{band}.png"
        plot_deltas(index, band, fig)
        slide = new_slide(prs, f"Comparación {band}: efectos incrementales", "ESCENAS COMPARABLES")
        slide.shapes.add_picture(str(fig), Inches(0.66), Inches(1.58), width=Inches(8.42), height=Inches(5.25))
        gac, cld, aer = [index[(sc, band)] for sc in ("GAC", "CLD", "AER")]
        for i, (label, other, color) in enumerate((("GAC − CLD", cld, TEAL), ("GAC − AER", aer, AMBER))):
            diff = gac["flux"]["surface_net_down_w_m2"] - other["flux"]["surface_net_down_w_m2"]
            card(slide, 9.35, 1.78 + i * 1.85, 3.3, 1.58,
                 label + " al suelo", f"{diff:+.3f}", "Δ Fnet↓ · W m⁻²", color)
        shape_text(slide, 9.45, 5.65, 3.15, 0.85,
                   "Diferencias instantáneas de la banda; no equivalen a forzamiento climático.", 11, MUTED)

    lw_path = Path(index[("AER", "LW")]["config"]) / "opt_aerosol_lw.dat"
    optics_fig = figures / "aerosol_LW_optica.png"
    plot_lw_optics(lw_path, optics_fig)
    slide = new_slide(prs, "Óptica aerosol LW: alcance y supuesto", "SENSIBILIDAD CIENTÍFICA")
    slide.shapes.add_picture(str(optics_fig), Inches(0.67), Inches(1.56), width=Inches(11.95), height=Inches(4.25))
    shape_text(slide, 0.88, 6.06, 11.5, 0.8,
               "La zona sombreada 40–50 µm repite el valor de 40 µm. La cabecera indica «continental/geisa», "
               "sin especificar mezcla, humedad ni protocolo; la AOD visible no valida SSA/g infrarrojos.", 13, AMBER)

    slide = new_slide(prs, "Límites de interpretación científica", "INCERTIDUMBRE")
    bullets(slide, 0.82, 1.72, 11.6, [
        "La banda SW cubre solo 0,350–0,408 µm y prolonga óptica/albedo desde 0,44 µm; no sumarla a LW como banda ancha.",
        "AERONET ALM15 es provisional y se observó 21 h 25 min después del caso; su albedo de inversión incorpora modelización de superficie.",
        "MPLNET y AERONET no son necesariamente independientes: la recuperación lidar puede usar AOD fotométrica.",
        "La nube de 8–10 km y la atmósfera AFGL son supuestos; NOAA-20 aporta una media histórica, no datos de 2025.",
        "El aerosol LW continental y la extensión 40–50 µm requieren procedencia y sensibilidad adicional.",
        "El log repite avisos de fase HG, normalización k y saltos térmicos verticales; falta convergencia de malla.",
    ], size=14.5, gap=0.82)

    slide = new_slide(prs, "Fuentes metodológicas y documentación", "REFERENCIAS")
    bullets(slide, 0.82, 1.7, 11.5, [
        "NASA AERONET V3, servicio de inversiones: aeronet.gsfc.nasa.gov/print_web_data_help_v3_inv.html",
        "NASA MPLNET, producto AER: mplnet.gsfc.nasa.gov/product-info/product_aer.html",
        "GEISA, modelos ópticos LITMS/OPAC: geisa.aeris-data.fr/litms/ · geisa.aeris-data.fr/opac/",
        "Código y datos congelados: report.json, result_checks.json y configuración archivada por caso.",
        "Manual original: Automatización_CGD/GAME___ARTDECO_manual.pdf (§4); equivalencias: docs/MEMORIA_MIGRACION_MATLAB_PYTHON.md.",
    ], size=14.5, gap=0.91)

    slide = new_slide(prs, "De MATLAB a Python: qué se migró", "MEMORIA TÉCNICA")
    bullets(slide, 0.82, 1.75, 11.4, [
        "Python coordina datos, unidades, interpolación, plantillas, verificación y archivo de resultados.",
        "El transporte radiativo permanece en el ejecutable Fortran de ARTDECO con DISORT.",
        "Los ocho scripts MATLAB originales permiten mapear funciones, bibliotecas, plantillas y fuentes de datos.",
        "Cambian referencias de 0,55 µm, conversiones de gases y rango SW; no se afirma paridad numérica histórica.",
    ], size=18, gap=1.05)

    slide = new_slide(prs, "Qué se ha demostrado y qué falta", "CONCLUSIÓN")
    card(slide, 0.74, 1.73, 5.75, 3.5, "Demostrado", "6 casos ejecutados",
         "30 tablas finitas, conservación de AOD550 y entradas comparables dentro de cada banda.", TEAL)
    card(slide, 6.84, 1.73, 5.75, 3.5, "Pendiente", "Validación externa",
         "Comparar con radiometría medida, documentar la tabla LW y ensayar sensibilidad espectral/angular.", AMBER)
    shape_text(slide, 0.9, 5.7, 11.5, 0.78,
               "Estos resultados son un experimento de modelización físicamente trazable bajo los supuestos declarados.",
               17, WHITE, True)

    out.parent.mkdir(parents=True, exist_ok=True)
    prs.save(out)
    return len(prs.slides)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--figures", type=Path)
    parser.add_argument("--sensitivity", type=Path,
                        help="Análisis de la repetición con 16 streams DISORT")
    parser.add_argument("--individual", action="store_true",
                        help="Crear además seis presentaciones individuales")
    args = parser.parse_args()
    data = json.loads(args.analysis.read_text(encoding="utf-8"))
    sensitivity = (json.loads(args.sensitivity.read_text(encoding="utf-8"))
                   if args.sensitivity else None)
    if len(data["cases"]) != 6 or data["finite_result_files"] != 30:
        raise ValueError("La presentación exige seis éxitos y 30 tablas verificadas")
    if sensitivity and (len(sensitivity["cases"]) != 6 or
                        sensitivity["finite_result_files"] != 30 or
                        sensitivity["input_files"] != data["input_files"]):
        raise ValueError("El análisis de sensibilidad no comparte los seis casos y entradas")
    figures = args.figures or args.out.parent / "figures"
    count = make_presentation(data, args.out, figures, sensitivity=sensitivity)
    print(f"Presentación: {args.out} ({count} diapositivas)")
    if args.individual:
        for scene in ("CLD", "AER", "GAC"):
            for band in ("SW", "LW"):
                destination = args.out.with_name(f"ARTDECO_{scene}_{band}_20250116.pptx")
                count = make_presentation(data, destination, figures, selected=(scene, band),
                                          sensitivity=sensitivity)
                print(f"Presentación: {destination} ({count} diapositivas)")


if __name__ == "__main__":
    main()
