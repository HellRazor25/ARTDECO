# GAS: comprobación funcional SW y LW

Barcelona (41,38 N, 2,11 E), 16 de enero de 2025, 12:00 UTC.
ARTDECO 1.2.0, DISORT, sin aerosoles ni nubes. NOAA-20 a las 11:53 UTC:
283,9402 K y emisividad 0,9821. Sin radiosondeo UPC se usó el perfil de Cristina `thermo_profil_us67.txt`
en las dos bandas (SUCCESS_WITH_FALLBACK).

| Banda | Niveles | Descendente en superficie (W/m²) | Ascendente (W/m²) |
| --- | ---: | ---: | ---: |
| SW | 50 | 473,48 | 72,63 |
| LW | 50 | 273,78 | 353,44 |

El fichero coincide byte a byte con la entrada de la automatización MATLAB (SHA-256 `418caf5cc1b342cf714cc540ae3d8e2a69082a3131be12f2ec656174d47e7bf3`). El script de Cristina usa este recurso para completar el sondeo. Al no disponer de sondeo, aquí se usa el perfil completo, de 120 a 0 km. Las fracciones molares de H₂O y O₃ se multiplican por 10⁶ para escribir ppmv. No se trata del archivo interno de 31 niveles `atm_afgl_us62.dat`.

En el contenedor, desde /APP, con los recursos de entrada disponibles (incluido el albedo AERONET estacional de Barcelona, en línea o mediante ARTDECO_AERONET_FILE):

    python execute_ARTDECO.py GAS 2025011612 SW LW
    python /scripts/check_gas.py <manifiesto_SW> <manifiesto_LW>

Usar los dos run_manifest.json impresos por el primer comando.
El segundo comprueba la integridad del flujo integrado, las tablas de
absorción, la malla vertical y los flujos diurnos. LW incluye emisión
térmica y radiación incidente (Thermal_only=False).

No es una validación contra mediciones. DISORT avisó de saltos verticales
de temperatura que pueden afectar a la precisión y ARTDECO renormalizó
pesos de absorción. Los valores son una referencia de ejecución, no
umbrales para otros perfiles o fechas.
