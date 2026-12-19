# ARTDECO | Auditoría CGD y guía operativa

**Dictamen:** se puede comprobar la integridad técnica por caso, no certificar equivalencia radiativa. No usar la regresión LW como referencia validada. Barcelona (41,38 N; 2,11 E), fecha UTC YYYYMMDDHH. No se modificaron las ecuaciones de Fortran ni la carpeta Automatización_CGD.

## Evidencia inicial y prioridades

Antes de intervenir pasaban 40 pruebas. Se contrastaron los ocho programas MATLAB (entrada, main/kdis/disort, atmósfera, superficie, geometría, partículas, aerosol y cirro), los manuales GAME___ARTDECO_manual.pdf y Technical_User_GuideV1.2.0.pdf, entradas y salidas archivadas. Comparación de contenido: coinciden 76 archivos de src incluido el ejecutable (sin objetos, módulos ni bytecode), 10 de configuración y 10 875 de 10 877 de lib. Las dos excepciones son atm_current_atm.dat y atm_current_atm_ppmv.dat, productos de ejecución. Esto no demuestra que los datos efectivos sean idénticos.

|Prioridad y hallazgo|Intervención y riesgo residual|
|---|---|
|Crítica: credenciales UPC en el historial|Retiradas del código local. El titular debe revocarlas y rotarlas; cambiar la copia local no sanea el historial ni las copias públicas.|
|Crítica: datos inventados o reutilizados y STOP de Fortran con código cero|El lote ya no crea observaciones. Se aíslan entradas, motor y resultados; se exige terminación y tablas nuevas coherentes. Esto no verifica la física.|
|Alta: ejecución compartida, dependencias de otras escenas y errores sin informe|Directorio por UUID, requisitos por caso, registro antes de preparar, límites de tiempo y evaluación independiente. Una interrupción abrupta puede dejar un estado intermedio.|
|Alta: índices espaciales CAMS invertidos, presión no monótona, superficie de otra temporada o año|Selección por dimensiones, rechazo y conservación del perfil defectuoso, selección estacional y diaria. Pueden cambiar las entradas respecto a Python anterior.|
|Alta: referencia GAC incompleta e inconsistente|Regresión separada, sin completar capas por duplicación ni ajustar coeficientes para obtener coincidencia.|

Orden aplicado: fijar referencia, eliminar sustituciones y secretos, aislar y validar, integrar interfaces, probar y contrastar el archivo histórico.

## Arquitectura y archivos intervenidos

```mermaid
flowchart TD
  GUI[Main_inputs_ARTDECO.py] --> CLI[execute_ARTDECO.py]
  Lote[run_available_cases.py] --> CLI
  CLI --> R{Escena y banda}
  R --> P[preparation.py: fuentes y generación]
  R --> S[Replay: copia registrada]
  P --> V[Validación de configuración, recursos y hashes]
  S --> V
  V -->|válido| F[Motor Linux aislado]
  F --> T[Comprobar log y tablas]
  V --> M[Manifiesto por intento]
  T --> M
  M --> B[Resumen de lote]
```

En APP, radiosoun.py, mplnet.py y prop_rad_aer_artdeco.py gestionan adquisición; atmosphere_artdeco.py, surface_artdeco.py y particles_artdeco.py integran perfiles, superficie y óptica. La GUI usa un subproceso para no bloquear Tk. scripts/regression_cgd.py separa el contraste histórico de la preparación ordinaria. tests/test_integrity.py añade controles. Dockerfile, .dockerignore y requirements.txt ajustan entorno y permisos. Los informes antiguos de seis casos no procesan automáticamente el nuevo formato.

## Matriz efectiva

Cada celda añade requisitos al núcleo común: fecha, geometría, atmósfera, temperatura superficial, tablas espectrales y siete módulos Python: atmosphere, disort, geometrics, kdis, main, particles y surface. Se comprueba sintaxis, parámetros, referencias, coherencia de capas y cobertura de recursos. El flujo cubre la configuración k-dis/DISORT del proyecto, no todas las opciones del motor.

|Escena|SW: albedo espectral estacional|LW: albedo térmico|
|---|---|---|
|GAS|Sin partículas|Sin partículas|
|CLD|Cirro observado + Baran SW|Cirro observado + Baran LW|
|AER|Perfil MPLNET + inversión AERONET + óptica SW|Perfil MPLNET + inversión AERONET + tabla óptica LW|
|GAC|Unión de CLD y AER SW|Unión de CLD y AER LW|

No se degrada GAC a otra escena. Si falta un requisito obligatorio se bloquea el caso o se informa del fallo de validación. Los demás continúan. La ausencia de una nube observada no prueba cielo despejado.

## Inventario, procedencia y alternativas

|Fuente|Criterio y límites|
|---|---|
|Sondeos UPC, WebDAV drive.tsc.upc.edu/remote.php/webdav/Lidar/upclidar_Data/Radiosoundings/ por año|Antes de 08 UTC: 00; de 08 a antes de 20: 12; después: 00 siguiente. Proveedor original no identificado. Perfil personalizado: km, mb, K y dos concentraciones en ppmv. Si no es utilizable se registra thermo_profil_us67.txt, 50 niveles, gases convertidos a ppmv, Atmosphere_in_ppmv=True. Es un estándar del motor, no una observación equivalente.|
|[CAMS europeo MONARCH](https://ads.atmosphere.copernicus.eu/datasets/cams-europe-air-quality-reanalyses), o3 en µg/m³|Se solicita ozono en 0, 50, 100, 250, 500, 750, 1000, 2000, 3000 y 5000 m sobre el suelo. Validated tiene prioridad sobre Interim. Se extrae la celda más próxima a Barcelona a las 12 UTC. La interpolación lineal de concentración seguida de ppmv = C × R × T / (48 × P en Pa) es una decisión de integración, no una prueba de equivalencia con MATLAB. Por encima de 5 km se conserva US67. Se registra la petición, el tipo, la celda, las concentraciones y el hash de la extracción mensual. [Acceso y descarga](../README.MD#calendario-de-fuentes-barcelona-12-utc).|
|CAMS_O3.nc local, go3 en kg/kg|Alternativa histórica con sondeo, 2018–2021, 2922 tiempos, 25 niveles y malla 2×2. Se respetan los nombres de ejes y la conversión existente. No se reconstruyó la petición original de descarga.|
|NOAA20.nc, [CERES SSF](https://ceres.larc.nasa.gov/data/)|Mismo día, ±0,5° y tiempo más próximo. Revisar supuesto de días desde 1970 al cambiar de archivo. Manual GAME, superficie: sin dato válido, 301,15 K y albedo LW 0,0157 (1 − emisividad). No buscar en otro año.|
|[AERONET V3](https://aeronet.gsfc.nasa.gov/cgi-bin/print_web_data_inv_v3), Barcelona, ALM15 ALL AVG=10; archivo local Barcelona_AERONET_INVERSION_L15.all, 2018–2022|Albedo SW por estación DJF/MAM/JJA/SON, diciembre cruza el año; interpolación y extremo constante por encima de 1,02 µm. Sin muestra estacional no hay sustituto arbitrario. Una muestra parcial no garantiza representatividad. Inversión aerosol: 440/675/870/1020 nm, interpolación logarítmica de AOD, extremos de SSA y g conservados.|
|[MPLNET NASA](https://mplnet.gsfc.nasa.gov/download), Barcelona, V3 L1 AER, NetCDF|Extinción positiva para la forma vertical, normalizada a AOD550. Selección temporal pendiente de revisión, abajo. Sin perfil válido no se inventa una distribución.|
|Cirro CGD: DataRe-analysis_TM/*.mat no disponible|MATLAB usa v_cbh/v_cth, temperatura de y_nrb + 273,15 y extinción × 10⁻³. La interfaz actual exige un perfil observado ya convertido. No hay conversión automática del MAT ni verificación externa de autenticidad.|
|Recursos locales|Baran 2018: lambda, sca/abs/asym_coef_Baran.txt; mallas z_p_ARTDECO y lambda_ARTDECO; lib/kdis gamesw_1 y gamelw_1, espectro solar de la biblioteca. opt_aerosol_lw.dat continental GEISA: 55 longitudes de 0,55 a 50 µm, SHA-256 908d3b746d1616cb25b4d9f35c1c10ff76dbd7ee920d031d955d0916f4f136e3 idéntico a CGD. Última fila repite coeficientes de 40 µm; procedencia anterior no acreditada.|

Para nube, indicar ARTDECO_CLOUD_FILE o APP/INPUTS/resources/cloud_YYYYMMDDHH.json. JSON UTF-8: kind igual a observed, provider no vacío, stamp_utc exacto, coordinates [41.38, 2.11], base_km y top_km, vectores height_km, temperature_K y extinction_m_inverse de igual tamaño, finitos, altura creciente que cubra la capa, temperatura positiva y extinción no negativa con señal dentro. Una capa observada puede abarcar varias capas del modelo.

## Instalación, operación y diagnóstico

Desde la raíz, Python 3.12 y entorno virtual. En Debian/Ubuntu instalar python3-venv, python3-tk, libgfortran5 y libgomp1. Conservar APP/INPUTS y APP/ARTDECO-1.2.0 completos; comprobar recursos locales no versionados antes de trasladar el proyecto.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests
python APP/execute_ARTDECO.py GAS 2018110412 SW LW --validate-only
python APP/execute_ARTDECO.py GAS 2018110412 SW
python APP/Main_inputs_ARTDECO.py
python scripts/run_available_cases.py --date 2025011612 --validate-only
python scripts/regression_cgd.py
```

En PowerShell usar py -3.12 -m venv .venv y .\.venv\Scripts\Activate.ps1. Preparar en Windows y ejecutar el binario Linux mediante WSL con las rutas convertidas a /mnt/c/… o usar Linux nativo. La GUI requiere pantalla. Para el lote se admiten --aeronet, --mplnet, --cloud y --aerosol-lw con rutas reales. Sin --validate-only se intenta ejecutar.

```bash
docker build -t artdeco-local .
docker run --rm -v "$PWD/APP/OUTPUTS:/APP/OUTPUTS" artdeco-local python3 execute_ARTDECO.py GAS 2018110412 SW --validate-only
```

El usuario del contenedor necesita escritura en el volumen; ajustar UID/GID al construir. No incorporar secretos a la imagen. En la interfaz, abrir **Acceso CERES** para Earthdata o **Acceso UPC** para el radiosondeo, introducir usuario y contraseña y pulsar **Comprobar acceso**. Se verifica la carpeta WebDAV con PROPFIND (Depth 0), no la existencia de un sondeo concreto. Solo se usan credenciales verificadas para nuevas preparaciones hasta cerrar sesión o salir. El lanzador Docker ya no lee ~/.artdeco.env. Para la CLI, inyectar ARTDECO_UPC_USER y ARTDECO_UPC_PASSWORD mediante gestor de secretos. Orígenes configurables: ARTDECO_RS_URL, ARTDECO_AERONET_URL, ARTDECO_MPLNET_URL y ARTDECO_MPLNET_CALENDAR. Entradas locales: ARTDECO_AERONET_FILE, ARTDECO_MPLNET_FILE y ARTDECO_AEROSOL_LW. Caché ARTDECO_CACHE (por defecto ~/.cache/artdeco); ante errores de red revisar credenciales, respuesta y vigencia, no renombrar datos de otra fecha. La caché no reemplaza el archivo de la ejecución.

Buscar APP/OUTPUTS/ESCENA/BANDA/runs/BANDA_FECHA/UUID/run_manifest.json. El resumen batch_*.json queda junto al primer manifiesto. Revisar fuentes, fechas, advertencias, configuración efectiva, hashes, log y results. Conservar el directorio completo, la revisión de código y la biblioteca del motor. Para repetir, pasar la carpeta config archivada, no el manifiesto:

```bash
python APP/execute_ARTDECO.py GAS 2018110412 SW --replay "$CONFIG_ARCHIVADA"
```

READY solo indica preparación. BLOCKED: revisar datos ausentes; FAILED: consultar error, hashes y log, no reutilizar salidas anteriores. Si no arranca, comprobar permiso de ejecución y ldd APP/ARTDECO-1.2.0/src/artdeco; ARTDECO_TIMEOUT controla el límite del motor en segundos (900 por defecto). SUCCESS_WITH_FALLBACK exige revisar la sustitución; ni este estado ni SUCCESS certifican validez científica. PARTIAL_SUCCESS requiere revisar cada caso y puede devolver código no nulo. TOA y BOA son techo y base atmosféricos; comparar dirección, banda y unidades antes de interpretar flujos. No confundir calentamiento en K/día con potencia por volumen.

## Pruebas y regresión

- 48 pruebas superadas tras los cambios; Ruff (F) y comprobación de espacios en el diff de código sin incidencias. No se probó la interacción gráfica, el daemon Docker no estaba disponible y no se verificaron descargas autenticadas en vivo.
- Lote 2025011612, UUID inicial e14c9dda052c4223abd242cf08f40fbb: GAS y AER READY en ambas bandas; CLD y GAC BLOCKED en ambas por falta de perfil. AERONET_20250115_20250117_ALM15.all aporta siete observaciones de albedo, no una estación completa. Inversión del 17 a las 09:25:44 y MPLNET_V3_L1_AER_20250116_MPL44263_Barcelona.nc4 del 16 a las 11:59:30 UTC.
- WSL, GAS SW 2018110412, UUID 429ace57adb0424f831e04c333fb4d5e: motor real, cinco tablas, SUCCESS_WITH_FALLBACK (AFGL). El perfil generado para 2019020112 alternaba 13,70 y 13,71 hPa entre 100 y 60 km: se rechaza, no se suaviza.
- Regresión APP/OUTPUTS/regression/00f3bb06c28c421ea0be4fa679dbfcea/GAC, 2018110412. Se usaron configuraciones archivadas de OUTPUTS y recursos de INPUTS/LIB. El log histórico indica PAC. Los ejemplos no son idénticos: temperatura SW 291,0193 frente a 301,1500 K y atmósfera LW atm_tropic100_ppmv.dat frente a 2018110412_lw_ppmv. Falta opt_2018110412_2_cld_sw.dat: SW no ejecutable.
- LW terminó con Exit ARTDECO OK pero difieren cuatro de cinco tablas; solo coincide la entrante. TOA ascendente: 333,080114860 frente a 1174,318464047; BOA descendente: 93,675845193 frente a 1296,361457680 W/m². Máximos absolutos: calentamiento 114,57403322 K/día, potencia neta 0,78413287 W/m³ y flujo descendente por banda 43,6355902 W/m². Alturas y presión coinciden en 4600 filas; 39 capas y 40 niveles. Se contrastan valores impresos sin diferencias de espacios; el margen de redondeo de malla no es una tolerancia radiativa.

## Decisiones científicas pendientes

1. Validar SW 0,350–0,408 frente a 0,2–4 µm de CGD. No ampliar automáticamente el intervalo.
2. MATLAB utiliza MPLNET L1.5, incluye el día anterior a medianoche y amplía ±30 minutos hasta 120. Python automático usa L1, mismo día y ±30 minutos; AERONET más próximo en ±24 h. Acordar nivel, ventana, promediado y cobertura estacional mínima antes de modificar el método.
3. Revisar unidades de thermo_profil_us67.txt (cabecera ppmv frente a fracción molar), extrapolación y ajuste de presión de 0,01 hPa. No corregir empíricamente la radiación LW.
4. Recuperar la capa SW y las entradas originales exactas de PAC/GAC, confirmar versión, espectro, unidades y condiciones de contorno; repetir las cinco comparaciones y fijar tolerancias por magnitud con el responsable científico. Hasta entonces mantener la validación científica como no verificada.
