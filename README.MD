# ARTDECO: preparación y ejecución de ocho casos

Consulta la [auditoría CGD y guía vigente](docs/AUDITORIA_CGD.md) para instalar, preparar, ejecutar y reproducir casos. La equivalencia científica sigue abierta. READY indica preparación, no resultados del motor.

## Calendario de fuentes (Barcelona, 12 UTC)

Ejecuta `bash docker_build.sh` en Linux o WSL con Docker y pantalla gráfica.
En **Acceso UPC** y **Acceso CERES**, cada usuario introduce sus propias credenciales y pulsa **Comprobar acceso**. La interfaz empieza sin cuentas y no escribe las claves en las plantillas. Cambiar o cerrar una sesión actualiza el calendario.

1. Elige un mes y una fuente en el desplegable o pulsa su fila. **Verde** indica un archivo local; **azul**, datos en línea o un catálogo. Un catálogo indica un candidato, no que el contenido ya haya pasado la validación. Un error de red no significa que no haya mediciones.
2. Elige cualquier fecha, aunque no tenga MPLNET. La leyenda indica qué se puede usar, qué no aplica y qué falta para la escena. El albedo de superficie SW se calcula con la media estacional; el aerosol necesita una inversión a ±24 h de las 12 UTC y el perfil MPLNET. El ozono MONARCH requiere coincidencia a las 12 UTC, con o sin sondeo. Los cirros requieren un perfil de la fecha (`cloud_AAAAMMDD12.json`); los ejemplos CGD reconstruidos se identifican como tales.
3. Pulsa **Preparar plantillas**. La leyenda pasa de la previsión a los archivos efectivos. Cada banda se valida por separado. El registro indica dónde abrir las plantillas, su procedencia y los resultados. **Ejecutar SW/LW** reutiliza la configuración preparada, no vuelve a elegir observaciones.
4. Si no hay sondeo válido se usa [thermo_profil_us67.txt](APP/INPUTS/resources/thermo_profil_us67.txt), el mismo archivo que lee Cristina en MATLAB. Sin sondeo se mantienen sus 50 niveles. Con sondeo se usa como referencia para completar el perfil. No se sustituye por un sondeo de otra fecha ni por el perfil AFGL del motor. El [caso GAS](docs/GAS_SW_LW.md) documenta la comprobación.

Las consultas públicas son mensuales. UPC necesita una sesión para listar sondeos remotos; el catálogo CERES es público, pero descargar requiere una cuenta Earthdata. Sin cuenta y sin observación local, la superficie usa los valores CGD indicados en la leyenda (301,15 K y albedo LW 0,0157). Las fuentes obligatorias sin sustituto bloquean únicamente la preparación correspondiente.

### Acceso CAMS · ozono de MONARCH

1. Pulsa **Acceso CAMS → Iniciar sesión ADS**. Introduce usuario y contraseña en [Copernicus ADS](https://ads.atmosphere.copernicus.eu/how-to-api). Si Docker no tiene navegador, abre el enlace en el anfitrión.
2. En [CAMS European air quality reanalyses → Download](https://ads.atmosphere.copernicus.eu/datasets/cams-europe-air-quality-reanalyses?tab=download), revisa y acepta la licencia para tu cuenta.
3. En ARTDECO introduce el correo y el **token personal** de ADS (solo el valor de `key`, no la contraseña web), y pulsa **Comprobar acceso**. Si ya configuraste ADS en el equipo donde se ejecuta Python, puedes pulsar **Usar .cdsapirc** en su lugar. El programa no guarda credenciales. Cerrar sesión desactiva las descargas, no borra los datos. En consola se activa con la variable de entorno `ARTDECO_CAMS_TOKEN`.
4. Selecciona **Ozono CAMS**. El calendario consulta el catálogo sin descargar observaciones. Al preparar, se prioriza **Validated** frente a **Interim** si hay diez niveles de MONARCH para ese mes. ADS entrega toda Europa y todo el mes: reserva unos **10 GB libres** para la primera descarga. Se elimina el ZIP temporal y se conservan solo los perfiles de Barcelona a las 12 UTC en `OUTPUTS/CAMS`. Se reutilizan entre fechas y bandas. Si la descarga falla se informa del error; para usar solo datos locales cierra la sesión.

El perfil regional cubre de 0 a 5000 m sobre el suelo. Se interpola la concentración en altura y se convierte de µg/m³ a ppmv con la presión y temperatura de cada nivel. Por encima se mantiene el ozono de la atmósfera estándar de Cristina. El NetCDF histórico de presiones `CAMS_O3.nc` requiere sondeo y solo se usa si no se selecciona MONARCH. La opción explícita `ARTDECO_CAMS_FILE` conserva su significado anterior y tiene prioridad.

## Archivo histórico: seis escenarios

Lo que sigue documenta el flujo anterior. Sus ejemplos, rutas, sustituciones y resultados no son criterios de aceptación para el flujo actual.

Este proyecto prepara una escena atmosférica y ejecuta **ARTDECO-1.2.0** para calcular el transporte de radiación. La interfaz está en `APP/Main_inputs_ARTDECO.py`; `APP/execute_ARTDECO.py` organiza el cálculo, conserva sus resultados y reconoce errores. Este documento explica el código propio, su conexión con el motor distribuido y las decisiones que afectan a la interpretación de los resultados.

Las correcciones están incorporadas a los archivos existentes. Las copias antiguas y los parches de `/home/fercho` sirven como antecedentes; no hace falta aplicarlos sobre esta versión. Los `.py` del programa son código; los `.py` dentro de `config/` son configuraciones generadas. Los `.dat` describen perfiles, superficies o partículas, según su referencia. Los logs son el registro de lo ocurrido en cada intento.

## Primera explicación: workflow técnico

### 1. Qué representa una ejecución

La escena incluye gases atmosféricos y, según la selección, nube, aerosol o ambos. `CLD` significa nube; `AER`, aerosol; `GAC`, gases, aerosol y nube. SW representa onda corta y LW, onda larga. Una escena y un espectro forman un caso; seleccionar SW y LW prepara dos casos separados.

Los parámetros actuales se conservan: Barcelona, latitud **41,38°**, longitud **2,11°**, fecha a las **12:00 UTC**, SW **0,350–0,408 µm** y LW **4–50 µm**. El SW configurado es una banda estrecha; no representa toda la radiación solar. El nombre `SW_2025011612` identifica 16/01/2025 a las 12 UTC. La hora del caso no se convierte a la zona horaria del ordenador.

La malla de propiedades ópticas puede ser más amplia que la banda calculada. `lambda_ARTDECO_SW.txt` tiene 11 muestras entre 0,2 y 4 µm, incluida 0,55 µm. `lambda_ARTDECO_LW.txt` tiene 115 muestras entre aproximadamente 4,016 y 47,619 µm. Los límites de `kdis.py` seleccionan las bandas del modelo; las muestras ópticas sirven para interpolar en sus longitudes de trabajo.

| Caso | Nube | Aerosol | Superficie espectral SW | Ópticas de nube | Ópticas de aerosol |
| --- | --- | --- | --- | --- | --- |
| CLD SW | Sí | No | Obligatoria, desde AERONET | `opt_DATE_#_cld_sw.dat` | Ninguna |
| AER SW | No | Sí | Obligatoria, desde AERONET | Ninguna | `opt_DATE_#_aer_sw.dat` |
| GAC SW | Sí | Sí | Obligatoria, desde AERONET | `opt_DATE_#_cld_sw.dat` | `opt_DATE_#_aer_sw.dat` |
| CLD LW | Sí | No | No se necesita `.dat` de albedo | `opt_DATE_#_cld_lw.dat` | Ninguna |
| AER LW | No | Sí | No se necesita `.dat` de albedo | Ninguna | `opt_aerosol_lw.dat` existente |
| GAC LW | Sí | Sí | No se necesita `.dat` de albedo | `opt_DATE_#_cld_lw.dat` | `opt_aerosol_lw.dat` existente |

`DATE` representa `YYYYMMDDHH` y `#`, el número de capa activa. **El perfil atmosférico fechado es opcional en los seis casos**: si falta, se usa el estándar existente que se describe más adelante. `surface.py` sigue siendo configuración necesaria en LW; la ausencia del archivo de albedo no elimina la configuración de temperatura y emisividad.

### 2. Arquitectura y recorrido de datos

```mermaid
flowchart TD
    U[Seleccionar escena, espectro y fecha UTC] --> M{Aerosol}
    M -->|Sí| D[Calendario MPLNET y archivo público confirmado]
    M -->|No| O[Consultar los recursos necesarios para el caso]
    D --> O
    O --> A[Aerosol: perfil MPLNET y propiedades AERONET]
    O --> C[Nube sintética y parametrización Baran]
    O --> T{Perfil atmosférico fechado válido}
    T -->|Sí| R[Perfil del caso en ppmv]
    T -->|No| S[Atmósfera estándar afgl_us62 existente]
    A --> I[Generar configuración y referencias exactas]
    C --> I
    R --> I
    S --> I
    O --> F[Superficie SW desde AERONET o configuración LW]
    F --> I
    I --> V[Verificar archivos, unidades y propiedades]
    V --> E[execute_ARTDECO.py]
    E --> P[Artdeco.py: configura el motor]
    P --> B[Ejecutable Fortran y DISORT]
    B --> L[Comprobar finalización y exportar resultados]
    L --> H[Último intento e historial persistente]
```

El diagrama reúne las ramas; no implica que todos los casos descarguen todos los datos. La nube se calcula cuando `bool_cld` está activado. La óptica SW del aerosol se calcula cuando corresponde; LW utiliza su óptica existente. Cada rama produce información para una configuración común, sin intercambiar arbitrariamente recursos entre nube y aerosol.

La frontera entre Python y Fortran es importante. Python reúne observaciones, transforma unidades y escribe archivos. Fortran calcula propiedades y resuelve el transporte radiativo. Una respuesta HTTP correcta no asegura una observación útil; una configuración completa no asegura convergencia; y una finalización numérica correcta no convierte una nube sintética en una observación real.

### 3. Inventario de archivos y funciones

| Archivo existente | Papel en el proyecto | Entrada y resultado principal |
| --- | --- | --- |
| [Main_inputs_ARTDECO.py](APP/Main_inputs_ARTDECO.py) | Interfaz Tkinter y coordinación | Selecciones → inputs, verificación y botones de ejecución |
| [mplnet.py](APP/mplnet.py) | Disponibilidad pública y descarga robusta | Estación/fecha/variable → fechas confirmadas o archivos NetCDF |
| [prop_rad_aer_artdeco.py](APP/prop_rad_aer_artdeco.py) | Perfil y espectro del aerosol | AERONET/MPLNET → distribución de AOD, SSA y asimetría |
| [prop_rad_cirrus_artdeco.py](APP/prop_rad_cirrus_artdeco.py) | Parametrización óptica de nube | Geometría, temperatura y extinción → matrices SW/LW |
| [particles_artdeco.py](APP/particles_artdeco.py) | Configuración por capas | Propiedades de nube/aerosol → `particles.py` y ópticas referenciadas |
| [atmosphere_artdeco.py](APP/atmosphere_artdeco.py) | Perfil meteorológico o estándar | Fecha y sondeo opcional → `atmosphere.py`, perfil y procedencia |
| [radiosoun.py](APP/radiosoun.py) | Obtención del sondeo solicitado | Fecha/hora 00 o 12 UTC → ruta del archivo validado |
| [surface_artdeco.py](APP/surface_artdeco.py) | Superficie SW/LW | Albedo AERONET y recursos NOAA → configuración de superficie |
| [geometrics_artdeco.py](APP/geometrics_artdeco.py) | Geometría solar | Fecha UTC y coordenadas → `geometrics.py` |
| [main_kdis_disort_artdeco.py](APP/main_kdis_disort_artdeco.py) | Configuración general y bandas | Selección/rango → `main.py`, `kdis.py`, `disort.py` |
| [execute_ARTDECO.py](APP/execute_ARTDECO.py) | Ejecutor de lotes | Fechas e inputs existentes → resultados, logs y código de salida |
| [aeronet_D2_prove.py](APP/aeronet_D2_prove.py) | Descargador auxiliar interactivo | Fechas introducidas → intento de descargar un ZIP AERONET |
| [ozone_D1.py](APP/ozone_D1.py) | Descargador auxiliar CAMS | Año/mes introducidos → solicitud CDS y `download.grib` |

Las funciones principales conservan la convención `path` o `base_path`: apuntan a **INPUTS**, donde están `templates/` y `resources/`. Los cuatro booleanos indican nube, aerosol, SW y LW; no contienen propiedades físicas. `date` es la fecha y hora del caso. El nombre de escena se deriva de los booleanos, evitando introducir códigos distintos en cada generador.

En la GUI, `build_scene_code()` obtiene el escenario y `case_config_dir()` construye una ruta para un espectro. `expected_files_for()`, `verify_one_spec()` y `verify_all_specs()` comprueban las referencias efectivas de los archivos generados. `write_dates_artdeco_file()` prepara el lote, `show_selections()` organiza la preparación y `run_artdeco_simulation()` llama al ejecutor. `resize_bg()` únicamente adapta la presentación.

Los helpers de lectura/escritura de los generadores preservan las plantillas y sustituyen las asignaciones necesarias. No son solvers alternativos. En el ejecutor, `case_main_value()` lee valores literales con AST, sin importar la configuración durante el preflight; `read_dates_file()` valida el lote y `build_config_dir()` localiza cada caso. Las funciones `ensure_reference_*` preparan las bibliotecas; `run_artdeco_for_case()` realiza el cálculo y `move_outputs()` conserva su diagnóstico.

### 4. Docker, dependencias y carpetas persistentes

Desde Ubuntu/WSL con Docker Desktop en marcha, integración de Docker habilitada y WSLg o X11 disponible, en la raíz del proyecto:

```bash
bash docker_build.sh
```

[docker_build.sh](docker_build.sh) comprueba el acceso a Docker y la variable `DISPLAY`, construye la imagen `app1` y abre la interfaz. No ejecuta `sudo` ni cambia grupos. WSLg puede utilizar el socket gráfico sin archivo de autorización; si X11 tiene una cookie, el lanzador la copia a un archivo temporal privado y lo monta en modo lectura. La imagen se debe reconstruir tras cambiar funciones: `COPY APP/ .` incorpora el código al construirla. [Dockerfile](Dockerfile) parte de Python 3.12, instala Tk/Xauth y bibliotecas de ejecución Fortran, incorpora `requirements.txt`, configura una cuenta con los UID/GID aportados y define como comando la interfaz.

El arranque no lanza la campaña de validación. Comprueba el estado del menú NOAA-20, selecciona una fecha y una banda y pulsa **Preparar inputs**. `READY` indica que las entradas pasaron la validación; falta pulsar **Ejecutar** para obtener flujos. El acceso UPC y los perfiles observados de cirros son independientes de Earthdata.

[requirements.txt](requirements.txt) reúne NumPy para matrices, Pandas para tablas, SciPy para interpolación, SymPy para expresiones de la nube, netCDF4 para datos científicos, Requests para HTTP, Pillow/Tkcalendar/Tk para la interfaz y CDSAPI para el auxiliar CAMS. Las dependencias del cálculo y las de presentación tienen responsabilidades distintas: un fallo al abrir una ventana no significa que el solver físico falle.

| Ruta en el contenedor | Ruta persistente Ubuntu/WSL |
| --- | --- |
| `/APP/INPUTS/GAC` | `$HOME/app1_outputs/GAC` |
| `/APP/INPUTS/AER` | `$HOME/app1_outputs/AER` |
| `/APP/INPUTS/CLD` | `$HOME/app1_outputs/CLD` |
| `/APP/OUTPUTS` | `$HOME/app1_outputs/OUTPUTS` |

Estos montajes conservan configuraciones y resultados fuera de la imagen. Los recursos generales de `INPUTS/resources` pertenecen a la imagen salvo que se monte esa carpeta expresamente. La ejecución directa usa rutas relativas a la ubicación real de `APP`, requiere las dependencias y bibliotecas disponibles y necesita entorno gráfico si se abre la GUI.

### 5. MPLNET: disponibilidad, cachés y descarga

`get_mplnet_available_dates(*, site="Barcelona", product="AER", var="extinction", version="V3", level="L1", start_date=None, end_date=None, refresh=False)` devuelve un **conjunto de fechas**. Su ventana predeterminada comprende los últimos **cinco años de calendario UTC**, incluido hoy, contemplando años bisiestos. El 05/10/2026 corresponde a **06/10/2021–05/10/2026**, ambos incluidos.

El código analiza el [calendario MPLNET de Barcelona](https://mplnet.gsfc.nasa.gov/data?s=Barcelona&v=V3&product=L1_AER) y confirma sus candidatos mediante cabeceras de descarga. Usa hasta cuatro comprobaciones simultáneas; evita descargar un perfil completo para cada día. La caché está en memoria durante 30 minutos. `refresh=True` fuerza una actualización; cerrar el proceso pierde esa caché. Un error de red o calendario ilegible genera `MPLNETAvailabilityError`; no se disfraza como calendario vacío.

```bash
python3 APP/mplnet.py --refresh
python3 APP/mplnet.py --start 20250116 --end 20250116
```

La consulta inicial de la GUI ocurre en un hilo de trabajo; una cola y `root.after()` trasladan sus resultados al hilo de Tk. Los días confirmados se marcan y aparecen en la lista. GAC y AER comprueban disponibilidad tanto en SW como en LW antes de preparar y ejecutar, también desde terminal: ambas bandas utilizan el perfil MPLNET de extinción. CLD no necesita ese perfil y no queda bloqueado por el calendario MPLNET. Una consulta de otro intervalo inspecciona datos históricos, pero no amplía automáticamente la ventana operativa predeterminada.

`download_mplnet_range(target_date, *, site=..., product=..., var="extinction", version=..., level=..., download_dir=..., unzip=True, keep_zip=True)` descarga el día objetivo y, si existe, el anterior. Este último puede acompañar al objetivo, pero nunca sustituirlo. Con `unzip=True` devuelve una lista de rutas incluso para un NetCDF individual; con `unzip=False`, el archivo recibido.

El descargador comprueba HTTP, nombre anunciado, firma NetCDF/HDF5, longitud recibida, variables, estación y fechas CF. Rechaza `MPLNET_download_fail.txt`, texto `Fail`, HTML y descargas incompletas aunque el estado HTTP sea 200. Los ZIP se revisan antes de extraerlos: nombres, fechas, tamaño total, rutas y enlaces. Trabaja en temporales y publica archivos validados mediante reemplazo; un fallo elimina los temporales. Tener un archivo diario todavía no asegura muestras útiles a la hora del caso.

### 6. Aerosol: cómo se construyen perfil y espectro

`aeronet_spectrum_artdeco(path, date, *, aeronet_file=None, max_time_delta=timedelta(days=1), allow_historical_replay=False, spectral_edge_policy="nearest", return_metadata=False, site="Barcelona", require_scattering=True)` obtiene el espectro SW. Busca observaciones locales válidas; si faltan o son antiguas, consulta AERONET alrededor de la fecha. Usa `ALL`, `AVG=10`, `ALM15=1` y salida sin HTML, conforme a la [documentación oficial de su servicio V3](https://aeronet.gsfc.nasa.gov/print_web_data_help_v3_inv.html).

Lee AOD de `AOD_Extinction-Total`, o de `AOD_Coincident_Input` cuando corresponde. SSA y asimetría proceden de sus propias columnas. **El albedo superficial no es AOD.** Selecciona la observación válida más cercana en 440, 675, 870 y 1020 nm, con separación máxima de 24 horas. Con `require_scattering=False`, la misma función lee solo AOD y devuelve las filas longitud/AOD para preparar aerosol LW; no exige SSA, `g` ni albedo superficial. La respuesta HTTP se guarda en memoria durante 15 minutos. Un CSV de 2022 no sustituye silenciosamente una observación de 2026.

AOD se interpola en escala logarítmica y prolonga usando las pendientes de Ångström de los extremos. SSA y `g` se interpolan dentro de 440–1020 nm; la política `nearest` conserva el extremo más cercano fuera de ese rango. Esto es una aproximación explícita, especialmente en el SW UV actual. `error` permite rechazar esa extensión en llamadas a la función. El replay histórico es una opción de diagnóstico, conserva las fechas reales y no elude la disponibilidad que exige el ejecutor.

`prop_rad_aer_artdeco(path, date, *, aeronet_file=None, mplnet_file=None, max_time_delta=..., allow_historical_replay=False, spectral_edge_policy="nearest", return_metadata=False, site="Barcelona", include_sw_optics=True)` añade la distribución vertical. `_read_mplnet_extinction()` identifica las dimensiones temporales y verticales, incluido el eje espectral unitario de `(1, tiempo, altura)`. Decodifica tiempos CF, convierte km⁻¹ a m⁻¹ y transforma alturas ASL a AGL mediante `surface_altitude`.

El lector exige observaciones del día solicitado, escoge el instante más cercano y promedia extinción positiva en ±30 minutos de ese centro. Esa ventana se centra en la observación elegida; no afirma que todas las muestras estén exactamente a las 12 UTC. Sin muestras útiles, falla. Bajo la primera altura válida se mantiene su primera extinción positiva, supuesto que se registra.

Integra la forma del perfil en los intervalos SW de 0,005–20 km, calcula pesos y los normaliza a AOD550 de AERONET. Devuelve `profile` de forma `(31, 3)` y `spectrum` de forma `(4, 11)`. Las columnas del perfil son peso, AOD550 de capa y extinción550; las filas del espectro son longitud de onda, AOD, SSA y `g`. Con `return_metadata=True` añade procedencia, tiempos, políticas y albedos. La GUI conserva esa información como comentarios en el `particles.py` generado; su copia en OUTPUTS permite revisar qué observaciones y supuestos se utilizaron sin crear otro archivo de código. La última frontera vertical no tiene espesor y lleva AOD cero.

Para LW, `include_sw_optics=False` obtiene únicamente el AOD de AERONET y el perfil vertical MPLNET: no exige SSA/g SW ni genera un espectro de aerosol LW. Devuelve `(profile, None)` y, cuando se pide, añade metadata. La GUI pasa esta opción según su selección SW. Las opacidades se trasladan a intervalos LW por intersección geométrica, conservando su suma. Las propiedades espectrales proceden exclusivamente de `opt_aerosol_lw.dat` existente: no se extrapola el espectro AERONET SW para inventar un archivo LW.

### 7. Atmósfera opcional: sondeo y estándar

`atmosphere_artdeco(path, date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place)` devuelve un diccionario de procedencia. Con un sondeo válido genera `atmosphere.py` y `atm_DATE_sw_ppmv.dat` o `atm_DATE_lw_ppmv.dat`. Si no hay sondeo útil, usa la atmósfera estándar ya incluida y no exige ni fabrica un perfil fechado.

`radiosoun(date_input=None, *, download_dir=None)` conserva el día y las 00/12 UTC solicitadas, reutiliza archivos existentes y rechaza HTTP/HTML inválidos. `reading_rs()` organiza las columnas del sondeo. `ConvertDate2String()` conserva la selección original: antes de las 08 UTC, sondeo de las 00; de 08 a 20, de las 12; después, 00 del día siguiente. Esa regla corresponde a la hora meteorológica del caso; no autoriza sustituir un día MPLNET ausente.

Con sondeo, presión y temperatura se interpolan a la malla correspondiente. La humedad produce `H2O_ppmv = 1e6 * e / p`, con presión de vapor `e` y presión total `p` en las mismas unidades. El recurso heredado `thermo_profil_us67*` aporta rellenos y ozono estándar; sus fracciones molares H₂O/O₃ se convierten a ppmv. Si `CAMS_O3.nc` contiene una muestra coincidente, `go3` se convierte de kg/kg mediante `28.97 / 48 * 1e6`. Los datos reparados deben seguir siendo finitos y físicamente admisibles.

El respaldo operativo es `ARTDECO-1.2.0/lib/atm/reference/atm_afgl_us62.dat`: 31 niveles, entre 0 y 50 km. `use_standard_atmosphere()` establece **`Atmospheric_profile = "afgl_us62"`** y **`Atmosphere_in_ppmv = False`**. Ese archivo contiene densidades de aire y gases en cm⁻³. No debe etiquetarse como ppmv ni multiplicarse directamente por un millón. `read_standard_atmosphere()` ofrece al código Python cinco columnas mediante `ppmv = 1e6 * densidad_gas / densidad_aire`; conserva el original.

El ejecutor admite que falte el perfil fechado y selecciona este estándar dejando constancia. El fallback no oculta la procedencia: `kind="standard"`, referencia y motivo se conservan en la configuración/log. Los gases uniformes de la plantilla permanecen. Un estándar representa una atmósfera de referencia, no una medición meteorológica de Barcelona ese día.

### 8. Nube: geometría, temperatura y matrices ópticas

La nube de la GUI es **sintética**: base de 1 km, tope de 2 km, alturas de prueba entre 0 y 20 km, temperatura de perfil entre 250 y 270 K y extinción de prueba. El cálculo no recupera una nube observada de esos archivos MPLNET. Estos valores sirven para el caso configurado y permanecen documentados como supuestos. La temperatura usada para calcular la óptica Baran se introduce aparte del perfil de `atmosphere.py`; su coherencia meteorológica para un día concreto debe justificarse en el análisis del caso.

`prop_rad_cirrus_artdeco(path, prop_geo, v_h_lidar, v_temp_cld, v_ext_cld)` recibe geometría `(cbh, cth)` en km, alturas en km, temperatura en K y extinción en m⁻¹. Usa los coeficientes `sca_coef_Baran.txt`, `abs_coef_Baran.txt`, `asym_coef_Baran.txt` y `lambda_Baran.txt`; resuelve la relación parametrizada de contenido de hielo y calcula dispersión, absorción y asimetría. La temperatura ya está en kelvin: no se suma otra vez 273,15.

Devuelve extinción, asimetría, SSA, dispersión y absorción como matrices `(21, 126)`, además del vector IWC (contenido de hielo, kg/m³). Las columnas concatenan las 11 muestras SW y las 115 LW. Las filas corresponden a los primeros 21 intervalos de la malla LW; las capas sin nube tienen óptica nula. La IWC de capas activas debe ser positiva y finita. La función valida geometría, muestreo, temperatura y límites de las propiedades.

`particles_artdeco(base_path, date, bool_cld, bool_aer, bool_sw, bool_lw, prop_cld, prop_aer, *, aerosol_lw_file=None)` recibe la nube en el orden exacto **`[geometría, extinción, asimetría, SSA]`**. El COD550 de una capa es su extinción en la columna de 0,55 µm multiplicada por el espesor de intersección con la nube, convertido a metros. No utiliza la columna de 0,3 µm ni confunde la geometría con una matriz óptica.

Cada capa de nube activa tiene su propio `opt_DATE_#_cld_sw.dat` o `opt_DATE_#_cld_lw.dat`. El LW conserva también el canal de referencia de 550 nm para normalizar la opacidad. No se utiliza una única óptica de nube como sustitución automática para todas las capas ni para aerosoles.

### 9. Unidades, superficies y referencias exactas

| Magnitud | Representación/unidad | Control o significado |
| --- | --- | --- |
| Altura `z`, base/tope | km; perfil lidar convertido a AGL | Límites crecientes y nube con base menor que tope |
| Longitud `λ` | µm; 550 nm = 0,55 µm | Muestreo creciente y referencia localizada por valor |
| Extinción | m⁻¹ en generadores | No negativa; su integral vertical da opacidad |
| AOD / COD | Adimensional | Opacidad del aerosol / nube; no puede ser negativa |
| SSA | Adimensional, 0–1 | Fracción de extinción debida a dispersión |
| Asimetría `g` | Adimensional, `abs(g) < 1` | Describe la dirección preferente de dispersión |
| Temperatura | K | Una conversión Celsius–kelvin cuando corresponda |
| Presión | mb/hPa en perfiles | Positiva y con encabezado coherente |
| H₂O/O₃ fechados | ppmv | Fracción molar multiplicada por `1e6` |
| Gases estándar original | Densidades cm⁻³ | `Atmosphere_in_ppmv=False` |
| Albedo superficial | Adimensional, 0–1 | Fracción reflejada; distinto de SSA y AOD |

`surface_artdeco(path, min_wvl, max_wvl, date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place, *, aeronet_albedo=None)` crea la configuración de superficie. **Todo SW necesita `surfalb_DATE_sw.dat` obtenido de AERONET.** En AER/GAC SW recibe los cuatro albedos de la misma inversión usada para el aerosol. CLD/GAS SW conservan la selección superficial estacional existente, aunque no se añadan aerosoles a la escena. El lector reconoce la cabecera real y columnas con sufijo `[m]` o `[nm]`, y descarta sentinelas, NaN y albedos fuera de 0–1. Si no hay registros de la estación elegida, usa el registro válido más cercano y avisa con su fecha. Ese albedo puede ser histórico: no está sujeto al límite de 24 horas exigido para las observaciones del aerosol, y debe declararse como supuesto.

Se interpola el albedo y se prolongan los extremos para cubrir las longitudes requeridas. Temperatura y emisividad conservan la selección NOAA20 y los respaldos existentes; si se usa una media temporal o un valor por defecto, no se presenta como observación nueva. En LW se escribe `surface.py` con superficie constante, temperatura y emisividad; no se exige ni descarga un `.dat` de albedo SW.

La lista `Particle_option` usa `[nombre, use_betal, interp, HG, opacidad550, distribución, parámetros]`. Su nombre determina `opt_<nombre>.dat` o `betal_<nombre>.dat`. El fichero óptico H-G de este pipeline declara el número de longitudes y cinco columnas: `lambda`, campo angular de la plantilla, `Cext`, `SSA`, `g`. Una tabla de otra partícula no completa una referencia ausente.

El aerosol SW genera su óptica por capa con nombres fechados. El aerosol LW lee la tabla `opt_aerosol_lw.dat` que ya exista en el caso, en `INPUTS/opt_aerosol_lw.dat`, `INPUTS/resources/opt_aerosol_lw.dat`, `ARTDECO-1.2.0/lib/opt/` o en la ruta explícita `aerosol_lw_file`. La tabla debe ser físicamente válida y cubrir las longitudes requeridas. Si falta, AER/GAC LW se detienen con diagnóstico; el programa no crea esa óptica. Un archivo con ese nombre pero propiedades de nube tampoco constituye un recurso de aerosol válido por cambiarle la etiqueta. **No se ha confirmado una fuente válida de esa óptica LW en la copia actual del proyecto**. Una tabla sintética permite probar el funcionamiento de la cadena, pero no convierte esa prueba en una simulación científica del aerosol del caso.

### 10. Plantillas, geometría y motor ARTDECO-1.2.0

Los siete archivos de `INPUTS/templates/` cumplen funciones separadas:

| Plantilla | Parámetros que organiza |
| --- | --- |
| `main.py` | Modo `kdis`, presencia de partículas/gases, solver, rutas, log y salida ASCII |
| `kdis.py` | Parametrización de absorción gaseosa, gases y dominio espectral |
| `disort.py` | Flujos/radiancias, emisión térmica, streams y criterio de convergencia |
| `atmosphere.py` | Referencia de perfil, unidades y gases uniformes |
| `geometrics.py` | Ángulo solar y geometría de observación |
| `surface.py` | Tipo/naturaleza de superficie, temperatura y parámetros |
| `particles.py` | Partículas por capas, truncación y expansión angular |

`main_kdis_disort_artdeco()` personaliza las rutas del caso y selecciona `gamesw_1` o `gamelw_1`. `geometrics_artdeco()` escribe el ángulo cenital calculado por `sza_computation()` a partir de fecha UTC, latitud y longitud. Estos módulos no consultan nuevos datos de campo.

La configuración distribuida mantiene `Mode="kdis"`, `RTE_solver="disort"`, Rayleigh activado, un componente de Stokes, salida ASCII y modo verboso. DISORT mantiene 10 streams, cálculo de radiancias desactivado, emisión térmica activada y `Convergence_criterion=0.000`. Las partículas mantienen truncación `dm`, diez coeficientes y TMS desactivado. El criterio cero es un valor configurado del solver; cambiarlo no corrige propiedades intercambiadas o NaN.

El cálculo físico relaciona tres procesos: la absorción retira energía de una dirección, la dispersión la redistribuye y la emisión térmica añade energía según la temperatura. La extinción reúne absorción y dispersión: `alpha_ext = alpha_abs + alpha_sca`. Su integral a lo largo de una capa es la profundidad óptica `tau(lambda) = integral(alpha_ext(z, lambda) dz)`. Así se entiende por qué una extinción en m⁻¹ necesita un espesor en metros y por qué AOD/COD no tienen unidades. La SSA es `alpha_sca / alpha_ext`; no representa el brillo del suelo. El parámetro `g` resume la dirección media de dispersión; la aproximación Henyey–Greenstein seleccionada convierte ese parámetro en una distribución angular.

DISORT resuelve el transporte por capas aproximando la dependencia angular mediante direcciones discretas, llamadas streams. El valor 10 pertenece a esa aproximación angular; no significa diez capas de atmósfera. El modo `kdis` usa las tablas `gamesw_1` y `gamelw_1` para representar la absorción gaseosa dentro de bandas mediante distribuciones de coeficientes y pesos. Los generadores seleccionan esas tablas existentes; no calculan un nuevo modelo de absorción. El motor integra las contribuciones necesarias para obtener los flujos de salida.

La radiancia describe energía en una dirección y el flujo integra direcciones sobre una superficie. Con `Compute_radiance=False` se solicitan flujos. `Thermal_emission=True` incluye emisión local y `Thermal_only=False` conserva la posibilidad de radiación incidente; LW no implica que el código cambie automáticamente este segundo selector. Todos esos valores permanecen como en las plantillas. El término Rayleigh corresponde a dispersión molecular; las nubes y aerosoles aportan sus propias propiedades por separado.

Dentro de `ARTDECO-1.2.0`, `Artdeco.py` carga la configuración, `src/python/ArtdecoClass.py` valida opciones y escribe inputs del motor, y `ArtdecoTools.py`/`ArtdecoConfigErrors.py` apoyan lectura y diagnósticos. `lib/` contiene las tablas de referencia. El ejecutable `src/artdeco` combina módulos Fortran de absorción, óptica, capas y transporte; `src/disort/` contiene DISORT. `src/Makefile` describe su compilación. La aplicación utiliza el ejecutable distribuido; reconstruir la imagen no equivale a modificar su formulación física.

Para estudiar el motor, están los documentos primarios locales: [guía técnica de ARTDECO](APP/ARTDECO-1.2.0/doc/Technical_User_Guide.pdf) y [documentación de DISORT](APP/ARTDECO-1.2.0/doc/Disort_documentation.pdf). El código propio prepara sus entradas; los resultados dependen además de las tablas, aproximaciones y solver del motor.

### 11. Ejecutar, reconocer errores y abrir resultados

En la GUI se preparan primero los inputs y se comprueba la tabla. La falta del perfil atmosférico fechado es opcional con estándar disponible; la superficie SW y las referencias ópticas necesarias son obligatorias. Preparación y cálculo pueden ocupar la interfaz mientras trabajan; la consulta inicial MPLNET sí se realiza en segundo plano.

`dates_ARTDECO.txt` declara escena, número de casos y fechas:

```text
GAC
1
2025011612
```

Para ejecutar CLD o AER desde terminal, la primera línea de ese mismo archivo debe ser `CLD` o `AER`; la segunda debe coincidir con el número de fechas de las líneas siguientes. El ejecutor consume inputs ya preparados: no sustituye a las funciones generadoras. Si falta el recurso aerosol LW, hay que aportar el archivo original a una de las rutas de búsqueda documentadas o pasarlo mediante `aerosol_lw_file` al generador; no se completa copiando una óptica de nube.

Con inputs disponibles:

```bash
ARTDECO_SPECS=SW python3 APP/execute_ARTDECO.py
ARTDECO_SPECS=LW python3 APP/execute_ARTDECO.py
```

`ARTDECO_DATES_FILE` selecciona otro archivo de fechas y `ARTDECO_APP_ROOT`, otra carpeta APP. Sin espectro explícito se ejecutan las configuraciones presentes. El lote comprueba fechas, escena y número de casos. El preflight crea padres de rutas, prepara referencias, elimina estado temporal del mismo caso y utiliza el mismo intérprete Python para `Artdeco.py`.

Para repetir un caso con observaciones ya descargadas, `ARTDECO_MPLNET_FILE` permite indicar explícitamente su NetCDF. `validate_local_mplnet_file()` comprueba firma, variables, estación y fechas CF del día solicitado. La estación debe estar acreditada por el atributo `site` o por un nombre MPLNET canónico; rechaza contradicciones. Este modo usa el archivo local sin consultar el calendario público. Los inputs deben prepararse con ese mismo `mplnet_file` y un `aeronet_file` cercano a la fecha, manteniendo el límite temporal y sin replay histórico. Sin la variable, se conserva la consulta pública de cinco años; la GUI sigue usando esa consulta.

No basta con código 0: Fortran puede terminar mediante `STOP` después de un error. El ejecutor analiza el log, rechaza errores/NaN y, con el modo verboso actual, exige `Exit ARTDECO OK`. Además exige las tablas de resultados correspondientes al modo y las opciones del cálculo, y rechaza tablas vacías, NaN/Inf y desbordamientos Fortran. Cada ejecución utiliza una copia temporal del motor. La línea de Fortran `write result files in directory /tmp/artdeco-…` indica dónde se hizo el cálculo, no dónde se guardan los resultados.

### Dónde encontrar los resultados

Al terminar con éxito, pulsa **Copiar ruta SW** o **Copiar ruta LW** y pega la ruta en el explorador de archivos. En WSL se muestra directamente la ruta de Windows. El registro y la consola también indican la carpeta. Cada banda conserva su historial: al repetir la simulación el botón apunta al último éxito de esa banda y los archivos anteriores siguen disponibles.

Con `bash docker_build.sh`, la carpeta predeterminada es `$HOME/app1_outputs/OUTPUTS` y se conserva al cerrar Docker. Para elegir otra ubicación, por ejemplo una carpeta de Windows desde WSL, inicia la aplicación así (ajusta la ruta):

```bash
ARTDECO_OUTPUTS_DIR="/mnt/c/Users/tu_usuario/Documents/Resultados ARTDECO" bash docker_build.sh
```

El cambio afecta a las próximas ejecuciones y a la caché CAMS; no mueve archivos anteriores. Sin Docker se usa `APP/OUTPUTS` o la carpeta indicada por `ARTDECO_OUTPUTS_DIR`. Si lanzas Docker manualmente, monta una carpeta del ordenador en `/APP/OUTPUTS` para no perderla al eliminar el contenedor.

Ejemplo para GAS, onda corta, 07/07/2025 a las 12 UTC, relativo a esa carpeta:

```text
GAS/SW/runs/SW_2025070712/<id_de_ejecución>/
  run_manifest.json       # estado, procedencia e inventario con hashes
  inputs/                 # entradas preparadas
  effective_config/       # configuración utilizada por el motor
  logfile.txt             # log de Fortran
  execute_ARTDECO.log     # salida del controlador
  results/ARTDECO_*.dat   # resultados del cálculo
```

`READY` solo indica que las entradas están preparadas. Si falla el cálculo, revisa el manifiesto y los logs disponibles. Usa los resultados de intentos con estado `SUCCESS`, `SUCCESS_WITH_WARNINGS` o `SUCCESS_WITH_FALLBACK` y comprueba los avisos o sustituciones.

Los flujos describen radiación descendente, directa y ascendente; sus unidades se leen en el encabezado, típicamente W/m². Los archivos de calentamiento expresan cambios radiativos por nivel. Comparar SW y LW exige reconocer sus bandas distintas, el perfil utilizado y las opacidades; sumar columnas sin revisar encabezados no produce automáticamente una magnitud física válida.

### 12. Auxiliares, límites científicos y validación

`aeronet_D2_prove.py` es un auxiliar interactivo que construye una URL de ZIP para un rango solicitado. No forma parte de la cadena actual de preparación: el módulo operativo usa la consulta AERONET V3 y valida tabla, fecha y propiedades. El auxiliar comprueba principalmente el estado HTTP; que descargue algo no demuestra que sirva como inversión del caso.

`ozone_D1.py` solicita mediante CDSAPI un producto CAMS y guarda `download.grib`. Su ejecución pide año y mes; no debe importarse como si fuera una función silenciosa de preparación. El pipeline atmosférico lee `CAMS_O3.nc` con variables y unidades esperadas. El GRIB auxiliar no se transforma automáticamente en ese NetCDF ni garantiza el mismo producto, estructura o unidades. Si falta una muestra CAMS utilizable se conserva el tratamiento estándar previsto.

Para interpretar una ejecución deben distinguirse datos medidos, interpolaciones y supuestos: proximidad máxima AERONET, forma vertical MPLNET, prolongación bajo el primer bin, SSA/g fuera del rango observado, nube sintética, atmósfera estándar cuando procede y superficie NOAA/default. La conservación de AOD y la finitud numérica son comprobaciones necesarias; no sustituyen la validación científica del caso para un TFG.

Validación realizada el **05/10/2026**, utilizando las funciones modificadas y la imagen existente como entorno de dependencias. Las pruebas no modificaron las tablas del proyecto ni los parámetros del solver.

| Comprobación | Resultado y alcance |
| --- | --- |
| Preparación de CLD/AER/GAC en SW/LW | Los seis casos generan las referencias correctas; nube por capa en ambas bandas y aerosol por capa solo SW. LW reutiliza una copia idéntica de su recurso compartido. La óptica aerosol LW utilizada en esta prueba fue una tabla sintética temporal, identificada como prueba y fuera del proyecto. |
| Mallas y plantilla de partículas | La redistribución SW→LW conserva AOD550 con capas no consecutivas; 51 partículas conservan `dm`, diez coeficientes y TMS desactivado. |
| Atmósfera opcional | CLD/AER/GAC en SW, LW y ambas bandas admiten falta de sondeo, error de red/404 o archivo inválido. Se conserva el estándar original; un sondeo válido mantiene las conversiones H₂O/O₃. La falta de ambos perfiles da un error explícito. |
| Superficie y aerosol LW | CLD SW admite CSV que contiene solo albedo, con nombres `[m]` o `[nm]`; rechaza valores inválidos. LW no necesita albedo SW. El aerosol LW admite AOD sin SSA/g/albedo SW y un NetCDF real para el perfil. |
| Ejecutor y disponibilidad | 21 escenarios con un driver de prueba comprueban éxito, fallo Fortran con código 0, NaN, inputs ausentes, fechas y archivos exactos, bloqueo MPLNET también en LW, y archivos de logs/historial. |
| Robustez y propiedades científicas | 22 comprobaciones MPLNET cubren respuestas Fail/HTML, fechas CF, ZIP, nombres y descargas incompletas. Otros 14 grupos comprueban unidades, contratos, límites temporales, AOD, temperaturas y exclusión del día anterior. |
| Referencias y GUI | 13 comprobaciones del preflight y 13 de los requisitos GUI verifican atmósfera opcional, albedo obligatorio SW y óptica LW exacta. Las referencias compartidas se archivan sin modificar el original; una configuración mal formada también conserva el log de error. |

**Motor real ARTDECO-1.2.0:** CLD SW, CLD LW, AER SW y GAC SW terminaron con código **0** y `Exit ARTDECO OK` para el caso `2025011612`. Cada uno produjo **cinco archivos de resultados con valores numéricos finitos**. Se mantuvieron SW 0,350–0,408 µm, LW 4–50 µm, diez streams y las demás opciones de las plantillas. Se utilizó la atmósfera estándar sin generar un perfil fechado y la nube sintética original cuando correspondía.

AER/GAC SW utilizaron el NetCDF MPLNET real del 16/01/2025, centrado a las 11:59:30 UTC, y la inversión AERONET del 17/01/2025 a las 09:25:44 UTC: separación de 21 h 25 min 44 s, dentro del límite configurado de un día. La prueba del motor aisló la consulta de disponibilidad mediante una confirmación positiva offline explícita; estos ensayos no constituyen un recuento actualizado de disponibilidad del servidor para cinco años. CLD SW mantuvo el respaldo de albedo histórico documentado.

Los resultados de las pruebas reales están en `/tmp/artdeco_cld_real_solver_6m0b25af`. Los resúmenes son [validación CLD](/tmp/artdeco_cld_real_solver_6m0b25af/validation_summary.json) y [validación AER/GAC SW](/tmp/artdeco_cld_real_solver_6m0b25af/validation_aerosol_summary.json). Los logs individuales están en `APP/OUTPUTS/<CODE>/<SPEC>/<SPEC>_2025011612/log/logfile.txt` dentro de esa carpeta; por ejemplo, [log GAC SW](/tmp/artdeco_cld_real_solver_6m0b25af/APP/OUTPUTS/GAC/SW/SW_2025011612/log/logfile.txt). Son artefactos locales temporales, no archivos añadidos al código fuente.

**Pendiente por recurso de entrada:** AER LW y GAC LW están implementados y su preparación se comprobó con una tabla temporal de prueba, pero su ejecución con una óptica científica requiere el `opt_aerosol_lw.dat` original. El único localizado en la ejecución antigua `LW_2025042412` es idéntico, byte por byte, al fichero de nube de ese caso y no se incorporó como referencia verificada. La ausencia de la óptica necesaria produce un bloqueo claro; no se presenta como cálculo exitoso.

### 13. Ejecución reproducible con MPLNET local y correcciones del ejecutor

La [validación persistente](validation/20261009/README.md) contiene seis intentos para **16/01/2025 a las 12 UTC**: CLD SW/LW, AER SW y GAC SW terminaron con código 0 y `Exit ARTDECO OK`; sus **20 archivos de resultados** contienen valores finitos. AER LW y GAC LW quedaron bloqueados por la ausencia de `opt_aerosol_lw.dat` científico. El informe conserva el error de preparación de ambos.

Se utilizó la última imagen original `app1:latest` del 05/10/2026 como base para una imagen corregida. La reproducción con drivers de prueba confirmó que la imagen original conservaba bytecode de configuración y aceptaba una tabla con NaN/Inf. Las correcciones tienen **40 pruebas de regresión**, incluida validación NetCDF real. Los cálculos utilizan el motor ARTDECO original y observaciones locales verificadas, con la atmósfera estándar existente y la nube sintética de la GUI.

[scripts/run_available_cases.py](scripts/run_available_cases.py) prepara las seis combinaciones por separado y ejecuta las que disponen de todos sus recursos. Guarda `report.json`, logs, configuración, procedencia y SHA-256 en `APP/OUTPUTS/validation`. Ejemplo con las dependencias científicas disponibles:

```bash
python3 scripts/run_available_cases.py --date 2025011612 \
  --mplnet validation/20261009/data/MPLNET_V3_L1_AER_20250116_MPL44263_Barcelona.nc4 \
  --aeronet validation/20261009/data/AERONET_20250115_20250117_ALM15.all
```

El script devuelve 1 si algún caso queda bloqueado o falla, y conserva el resultado individual de los seis intentos. En estas ejecuciones se registran advertencias DISORT sobre pasos verticales de temperatura grandes. La malla atmosférica estándar agrupa las capas MPLNET inferiores a 1 km en el intervalo 0–1 km: conserva AOD total, pero reduce la resolución vertical. Estas limitaciones quedan documentadas junto a los resultados.

### 14. Lote posterior con la óptica de aerosol LW proporcionada

La [validación del 17/11/2026](validation/20261117/README.md) documenta una nueva ejecución de **los seis casos completos**, incluido AER-LW y GAC-LW, con el [opt_aerosol_lw.dat](APP/INPUTS/resources/opt_aerosol_lw.dat) aportado. El recurso supera los controles de estructura, malla, referencia y propiedades finitas, pero su cabecera `continental/geisa` no permite verificar por sí sola la composición y humedad del aerosol; el estudio lo trata como óptica continental hipotética. Los seis casos produjeron 30 tablas finitas y perfiles con balance energético consistente. Una repetición a 16 streams también completó los seis casos y difirió menos de 0,022 W m⁻² en los flujos resumidos. La nube diagnóstica del nuevo lote es un cirro sintético a 8–10 km con temperatura coherente con AFGL, distinto de la nube de 1–2 km de la validación anterior. La [presentación conjunta](presentaciones/revision_migracion_20261117/ARTDECO_6_casos_20250116.pptx), las seis presentaciones individuales revisadas en [presentaciones/revision_migracion_20261117/](presentaciones/revision_migracion_20261117/) y la [memoria técnica MATLAB–Python](docs/MEMORIA_MIGRACION_MATLAB_PYTHON.md) exponen los resultados, archivos, plantillas y límites. El texto didáctico siguiente describe la interfaz original y su nube baja, no los supuestos de este lote posterior.

## Segunda explicación: el mismo programa para un niño de 10 años

### Una máquina para seguir el viaje de la luz

Imagina que enviamos muchísimas pequeñas luces desde arriba del cielo. Algunas llegan al suelo, otras rebotan hacia arriba y otras son absorbidas por el aire. ARTDECO calcula ese viaje. También puede seguir el calor que emiten la Tierra y el aire. No es una cámara que vea el cielo: es una máquina que hace cuentas usando una receta.

En esa receta escribimos cómo está el aire, dónde colocamos una nube, cuánto polvo hay y cómo es el suelo. Si ponemos números equivocados, la máquina puede atascarse o responder algo que no corresponde al cielo que queríamos estudiar. Por eso el programa revisa los números antes y guarda lo ocurrido después.

### Elegir uno de los seis cielos

Podemos elegir una nube, polvo o las dos cosas. El polvo aquí se llama aerosol: son partículas pequeñas que flotan en el aire. El nombre CLD indica nube; AER indica aerosol; GAC reúne gases, aerosol y nube.

Después elegimos qué luz mirar. SW se refiere a luz de onda corta, como la que viene del Sol. LW estudia ondas más largas relacionadas con el calor. Tres tipos de cielo y dos tipos de luz hacen seis combinaciones. Aunque las dibujemos en una sola ventana, cada combinación necesita su propia receta y guarda sus propios resultados.

En la configuración actual, el programa mira una parte pequeña de la luz solar. No sería correcto decir que está calculando toda la luz del Sol. También usa una hora concreta: las doce en UTC. UTC es una hora común para comparar medidas de lugares distintos, aunque nuestros relojes locales marquen otra hora.

### Preguntar si hay pistas de ese día

MPLNET utiliza instrumentos que miran el aire con un láser. Sus archivos ayudan a saber cómo se reparte el aerosol con la altura. Antes de usarlos, el programa pregunta qué días tienen archivos disponibles. Consulta los últimos cinco años y marca las fechas confirmadas.

Un dibujo en un calendario no es suficiente. Es como ver el dibujo de un libro en una biblioteca: primero hay que comprobar que el libro se puede pedir. El programa comprueba el archivo anunciado y, cuando lo descarga, revisa que tenga medidas del día elegido.

Si Internet falla, informa de que no pudo comprobarlo. Si el servidor responde `Fail`, eso significa que no ha entregado las medidas. El programa no usa ese mensaje como si fuera polvo medido ni toma sin avisar el día anterior. Puede haber un archivo del día y aun así faltar medidas útiles a la hora que necesitamos.

### Saber qué hace el aerosol

Otro conjunto de instrumentos, AERONET, proporciona pistas sobre lo que hacen los aerosoles con la luz. Algunas partículas desvían luz; otras la absorben. También ayuda a conocer cuánto reflejará el suelo.

El programa combina dos pistas: MPLNET muestra cómo se reparte el aerosol con la altura y AERONET ayuda con su cantidad total y comportamiento. Es parecido a repartir una bolsa de canicas entre varios estantes: saber el total no nos dice por sí solo cuántas van en cada estante.

Para la luz de onda larga se necesita una tabla de aerosol que ya exista y sea adecuada. La aplicación no inventa esa tabla copiando los números de una nube. Si falta, explica que no puede completar ese cálculo. Tener un nombre parecido en un archivo no hace que sus números sean los correctos.

### ¿Y si no hay globo meteorológico?

Un globo meteorológico puede medir temperatura, presión y humedad a distintas alturas. Esas medidas sirven para describir el aire del día. Si tenemos un perfil válido, el programa puede utilizarlo.

Si no lo tenemos, usa una atmósfera estándar que ya está guardada con ARTDECO. Es como utilizar un dibujo de referencia cuando falta una fotografía. Podemos hacer el ejercicio con ese dibujo, pero debemos recordar que no es una foto del día elegido. El programa lo escribe para que después sepamos cuál de las dos cosas usó.

No obliga a inventar un archivo meteorológico de esa fecha. Sin embargo, otros ingredientes siguen siendo obligatorios: para SW necesitamos los números que dicen cuánto refleja el suelo. En LW se utiliza la configuración de temperatura y emisividad, sin pedir ese archivo de albedo SW.

### Una nube de prueba y una receta ordenada

La nube de esta ventana es una nube de prueba que hemos elegido nosotros. Empieza a un kilómetro del suelo y termina a dos. Eso no demuestra que hubiera exactamente esa nube ese día. Nos permite estudiar qué haría una nube así con la radiación.

El cielo se divide en capas, como pisos de un edificio. Cada capa de nube recibe sus propias propiedades, tanto para SW como para LW. Cada capa de aerosol SW también tiene sus números. El programa no entrega a todos los pisos una receta equivocada solo porque sea la única que encuentra.

También ordena las unidades. Un kilómetro contiene mil metros. Las temperaturas se expresan en kelvin y no se convierten dos veces. La cantidad de nube o aerosol no puede ser negativa. Mezclar esos números sería como escribir que una habitación mide tres horas de ancho.

### Hacer las cuentas y guardar el cuaderno

Python prepara y revisa la receta. Después ARTDECO, cuyo motor está escrito en Fortran, hace las cuentas de la luz. DISORT es la parte que ayuda a seguir sus cambios de dirección al atravesar las capas.

El programa comprueba que el cálculo termine correctamente. No se conforma con que desaparezca la ventana o el proceso se cierre. Busca el mensaje `Exit ARTDECO OK` y revisa si aparecieron errores. Cuando algo falla, conserva un log: un cuaderno donde se cuenta qué pasó.

Para probar GAC SW, abrimos el programa con `./docker_build.sh`, marcamos CLD, AER y SW, esperamos la consulta y elegimos un día disponible. Luego pulsamos **Preparar inputs**. Si los ingredientes están listos, usamos **Ejecutar ARTDECO SW**.

Los resultados y los cuadernos quedan en `app1_outputs/OUTPUTS`. Cada intento guarda su propia copia. Si no hay log del cálculo, miramos `run_manifest.json`, porque quizá faltaba un ingrediente antes de empezar. Ese cuaderno ayuda a entender el fallo y también a explicar, en un trabajo de estudios, qué datos y qué ideas utilizamos.

### NOAA-20 / CERES SSF (Barcelona)

En la barra superior selecciona **Acceso CERES** para NASA Earthdata o **Acceso UPC** para radiosondeos. En ambos casos escribe tu usuario y contraseña y pulsa **Comprobar acceso**. Una marca ✓ indica que se verificó la cuenta. Cierra la ventana para preparar los casos. No hay que editar archivos ni copiar tokens.

El acceso del formulario solo dura esta sesión. Para desconectar un servicio, abre su formulario y pulsa **Cerrar sesión**. El otro servicio sigue conectado. Comprobar la cuenta no garantiza que haya observaciones de una fecha concreta. Si cambias de cuenta, vuelve a preparar el caso.

Al preparar SW o LW se reutiliza el subconjunto diario o el histórico de CGD si cubre el día. En modo descarga, si faltan datos se consulta NASA CMR (CER_SSF_NOAA20-FM6-VIIRS, C3880506472-LARC_CLOUD) y se descargan los gránulos del día UTC. Se conserva solo el subconjunto de Barcelona (1.899–2.399 E, 41.1–41.6 N) en APP/INPUTS/resources/NOAA20_AAAAMMDD.nc con las URL originales. El histórico no se sustituye. Para repetir una descarga mueve el fichero diario fuera de resources.

Se elige la huella válida más próxima en tiempo del mismo día a menos de 0.5 grados por eje. Se usa la temperatura de superficie y en LW el albedo es 1 menos la emisividad. En modo descarga, un fallo o la ausencia de datos impiden preparar el caso; en modo local se conserva el respaldo con aviso. Un replay utiliza los datos de la ejecución guardada.

Al necesitar una descarga se solicita el token a NASA y se renueva en memoria si caduca o se rechaza. No se usa DPAPI ni se modifica la configuración cifrada anterior. En consola puedes usar las variables de entorno `EARTHDATA_USER` y `EARTHDATA_PASSWORD` o una copia local de [ceres_login.example.py](APP/ceres_login.example.py) llamada `APP/ceres_login.py`. No compartas esa copia: contiene la clave en texto plano. Un `EARTHDATA_TOKEN` proporcionado explícitamente tiene prioridad para iniciar la sesión.

Los gránulos procesados se conservan como subconjuntos temporales en .noaa20-AAAAMMDD. Para reanudar tras un fallo, vuelve a preparar la misma fecha. Solo se publica el NetCDF diario tras validar todos los gránulos y la selección de la estación.

**Docker desde WSL:** inicia la interfaz con `bash docker_build.sh` y usa los dos accesos de la barra superior. Para ejecutar la CLI en Docker con un archivo local, añade `-v "$PWD/APP/ceres_login.py:/APP/ceres_login.py:ro"` antes de la imagen.
