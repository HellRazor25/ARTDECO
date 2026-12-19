# GAS: comprobación funcional SW y LW

Barcelona (41,38 N, 2,11 E), 16 de enero de 2025, 12:00 UTC.
ARTDECO 1.2.0, DISORT, sin aerosoles ni nubes. NOAA-20 a las 11:53 UTC:
283,9402 K y emisividad 0,9821. Sin radiosondeo UPC se usó AFGL US62
en las dos bandas (SUCCESS_WITH_FALLBACK).

| Banda | Niveles | Descendente en superficie (W/m²) | Ascendente (W/m²) |
| --- | ---: | ---: | ---: |
| SW | 31 | 473,46 | 72,63 |
| LW | 31 | 273,79 | 353,44 |

En el contenedor, desde /APP, con los recursos de entrada disponibles:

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
