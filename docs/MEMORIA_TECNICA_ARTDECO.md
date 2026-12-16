# Memoria técnica del proyecto ARTDECO

**Título propuesto:** Preparación, ejecución y validación de simulaciones de transferencia radiativa atmosférica con ARTDECO 1.2.0  
**Proyecto:** ARTDECO — escenarios de nube, aerosol y gases en onda corta y onda larga  
**Autor/a:** [Nombre del/de la estudiante]  
**Titulación:** [Titulación]  
**Centro:** [Centro]  
**Tutor/a:** [Nombre del/de la tutor/a]  
**Fecha del documento:** 23 de octubre de 2026  
**Versión descrita:** estado del workspace en la fecha anterior

> Esta memoria documenta el código y los artefactos presentes en el repositorio. Conviene sustituir los campos entre corchetes y adaptar el formato de portada a la normativa del centro antes de entregarla.

## Índice

1. Introducción
2. Objetivos
3. Alcance y delimitaciones
4. Fundamentos físicos
5. Arquitectura del sistema
6. Modelo de casos y convenciones
7. Fuentes de datos y recursos
8. Diseño y explicación del código
9. Flujo completo de una ejecución
10. Configuración científica actual
11. Entradas y salidas
12. Instalación y ejecución
13. Verificación y validación
14. Trazabilidad y reproducibilidad
15. Calidad del software
16. Limitaciones científicas
17. Propuestas de mejora
18. Conclusiones
19. Glosario
20. Anexos de trazabilidad, reproducibilidad y documentación

## Resumen

El proyecto desarrolla una cadena de trabajo para construir escenas atmosféricas y resolver el transporte radiativo mediante ARTDECO 1.2.0. La aplicación combina una interfaz gráfica escrita en Python, fuentes observacionales heterogéneas, generadores de archivos de configuración, controles de consistencia, un motor numérico mayoritariamente escrito en Fortran y un sistema de archivado y validación de resultados. La interfaz permite seleccionar la presencia de nube y aerosol, elegir onda corta o larga y fijar una fecha. A partir de estas decisiones, el programa prepara la atmósfera, la geometría solar, la superficie y las propiedades ópticas de las partículas; después invoca ARTDECO, configurado con el solver DISORT, y conserva las tablas resultantes, los logs, las principales entradas generadas y referencias críticas del intento.

El diseño integra observaciones de MPLNET para la distribución vertical del aerosol y productos de inversión de AERONET para la profundidad óptica, el albedo de dispersión simple, el factor de asimetría y el albedo superficial. Los perfiles atmosféricos pueden proceder de un radiosondeo; cuando no existe un sondeo válido, se utiliza de forma explícita la atmósfera estándar `afgl_us62` distribuida con ARTDECO. La nube implementada en la interfaz es sintética y sus propiedades se calculan mediante una parametrización basada en tablas de Baran. La superficie utiliza albedo espectral en onda corta; en onda larga, el generador deriva un albedo lambertiano constante a partir de emisividad y entrega al motor ese albedo junto con la temperatura.

La versión analizada presta especial atención a la trazabilidad y a la detección de falsos éxitos. El ejecutor no se limita al código de retorno del proceso: inspecciona el log, exige la confirmación `Exit ARTDECO OK`, verifica la existencia de cada salida obligatoria y rechaza valores `NaN`, infinitos o desbordamientos Fortran. Una validación persistente del caso Barcelona, 16 de enero de 2025 a las 12:00 UTC, completó computacionalmente los casos CLD-SW, CLD-LW, AER-SW y GAC-SW. AER-LW y GAC-LW quedaron bloqueados de forma controlada porque el repositorio no contiene una tabla científica verificada `opt_aerosol_lw.dat`. Por tanto, el proyecto demuestra una cadena operativa y reproducible para cuatro de las seis combinaciones objetivo, mientras documenta con claridad el recurso pendiente para completar las dos restantes.

**Palabras clave:** transferencia radiativa, ARTDECO, DISORT, aerosol, cirros, AERONET, MPLNET, onda corta, onda larga, reproducibilidad científica.

## Abstract

This project implements a workflow for assembling atmospheric scenes and solving radiative transfer with ARTDECO 1.2.0. A Python graphical interface coordinates observational inputs, configuration generators, validation rules, the distributed Fortran numerical engine and persistent output archiving. Aerosol vertical structure is obtained from MPLNET extinction profiles, while AERONET inversions provide spectral aerosol and surface properties. Atmospheric soundings are optional because the workflow explicitly falls back to ARTDECO's existing `afgl_us62` standard atmosphere. Cloud properties are synthetic and derived through a Baran-based parameterization. The execution layer validates logs and numerical tables instead of relying only on process return codes. A persistent validation for Barcelona on 16 January 2025 at 12:00 UTC completed four computational cases and intentionally blocked two longwave aerosol cases because a scientifically validated longwave aerosol optical table is not available. The resulting system emphasizes traceability, defensive validation and reproducibility.

## 1. Introducción

### 1.1. Contexto

La radiación solar y térmica que atraviesa la atmósfera cambia debido a la absorción y a la dispersión producidas por gases, aerosoles, nubes y la superficie. Modelar estos procesos exige describir la composición y estructura vertical de la atmósfera, las propiedades ópticas de las partículas, la geometría de iluminación, el intervalo espectral y las condiciones de contorno. ARTDECO proporciona el núcleo científico que resuelve este problema, pero necesita un conjunto coherente de configuraciones y tablas de entrada. El trabajo desarrollado en este repositorio automatiza precisamente esa preparación, conecta observaciones reales con el formato esperado por ARTDECO y añade controles operativos alrededor de un motor heredado.

El repositorio contiene dos ámbitos que deben distinguirse. El primero es la aplicación propia, situada principalmente en [`APP`](../APP), con la interfaz, los módulos de adquisición y transformación de datos y el ejecutor. El segundo es la distribución de [`ARTDECO-1.2.0`](../APP/ARTDECO-1.2.0), que incluye el lanzador original en Python, fuentes y binarios Fortran, bibliotecas espectrales, ejemplos y documentación técnica. La aplicación no reemplaza el modelo físico de ARTDECO: construye entradas, activa opciones, invoca el ejecutable distribuido y valida lo que este produce.

### 1.2. Problema abordado

Preparar manualmente una simulación presenta varios riesgos: utilizar datos de otra fecha, confundir magnitudes con nombres parecidos, mezclar metros y kilómetros, reutilizar una configuración anterior, referenciar un archivo inexistente o aceptar como válida una ejecución que terminó internamente con un error. Estos fallos son especialmente peligrosos en software científico porque pueden generar tablas numéricas plausibles sin representar el caso deseado. El proyecto aborda el problema mediante una cadena explícita de selección, descarga o lectura local, transformación, validación previa, ejecución aislada, comprobación posterior y archivado.

### 1.3. Motivación

La motivación técnica es hacer utilizable un motor complejo mediante una interfaz y generadores especializados. La motivación científica es combinar observaciones de instrumentos diferentes sin perder su procedencia ni ocultar los supuestos introducidos. La motivación metodológica es que una ejecución pueda auditarse: debe ser posible conocer qué fecha se pidió, qué observaciones se eligieron, qué perfil atmosférico se usó, qué configuración llegó al solver y por qué un caso finalizó o se bloqueó.

## 2. Objetivos

### 2.1. Objetivo general

Desarrollar y validar un flujo reproducible para preparar y ejecutar simulaciones de transferencia radiativa con ARTDECO 1.2.0 en escenarios con nube, aerosol o ambos, tanto en onda corta como en onda larga, conservando la procedencia de las entradas y verificando la integridad de las salidas.

### 2.2. Objetivos específicos

1. Proporcionar una interfaz gráfica para seleccionar escena, banda espectral y fecha de simulación.
2. Consultar y validar la disponibilidad de perfiles MPLNET sin confundir una respuesta de error con datos científicos.
3. Leer inversiones AERONET próximas a la fecha objetivo y derivar propiedades espectrales del aerosol y de la superficie.
4. Construir un perfil vertical de aerosol que conserve la AOD a 550 nm derivada por interpolación de los canales AERONET.
5. Generar propiedades de una nube sintética mediante la parametrización incluida en el proyecto.
6. Utilizar un radiosondeo válido cuando esté disponible y recurrir de forma explícita a una atmósfera estándar cuando no lo esté.
7. Generar configuraciones independientes y trazables para SW y LW.
8. Ejecutar el motor ARTDECO/DISORT de manera controlada y evitar la contaminación entre casos.
9. Detectar errores de configuración, resultados ausentes y valores numéricos no finitos.
10. Conservar logs, configuraciones, recursos y un historial de intentos que permita reproducir y auditar cada cálculo.
11. Validar el comportamiento del ejecutor y del contrato de datos MPLNET mediante pruebas automatizadas.

### 2.3. Criterios de éxito

Un caso se considera computacionalmente correcto cuando sus entradas obligatorias existen y son coherentes; ARTDECO confirma `Exit ARTDECO OK`; aparecen las tablas exigidas por el modo y el solver seleccionados; y todas sus filas numéricas contienen valores finitos. Este criterio demuestra finalización e integridad computacional, pero no sustituye la validación física frente a observaciones independientes.

## 3. Alcance y delimitaciones

El alcance principal comprende seis combinaciones nominales: CLD, AER y GAC, cada una en SW y LW. `CLD` representa una escena con nube; `AER`, una escena con aerosol; y `GAC`, una escena que combina gases, aerosol y nube. El código también puede construir `GAS` si no se seleccionan partículas, aunque este modo no forma parte de la validación persistente de seis casos. Además, `docker_build.sh` no monta una carpeta persistente `INPUTS/GAS`, asimetría operativa que habría que corregir antes de incorporar este modo al flujo Docker habitual.

La localización está fijada en la interfaz a Barcelona, con latitud 41,38° y longitud 2,11°. La hora de los casos preparados por la GUI es las 12:00 UTC. La banda SW configurada comprende 0,350–0,408 µm, que es una región estrecha y no toda la radiación solar. La banda LW comprende 4–50 µm. El modo espectral es `kdis`, el solver es DISORT, se calculan flujos y no radiancias, y la polarización se trata de forma escalar.

La nube no procede de una recuperación observacional del día elegido. Es una nube de hielo sintética situada entre 1 y 2 km, alimentada con perfiles de prueba de temperatura y extinción. Esa altura es poco representativa de un cirro típico y, sin una justificación termodinámica adicional, debe entenderse como un caso sintético de prueba y no como una descripción general de cirros. La atmósfera estándar tampoco representa el estado meteorológico exacto de Barcelona. Del mismo modo, una simulación finalizada no constituye por sí sola una validación climatológica. Estas delimitaciones son esenciales para interpretar los resultados sin atribuirles una precisión no demostrada.

## 4. Fundamentos físicos

### 4.1. Transferencia radiativa

La ecuación de transferencia radiativa expresa cómo cambia la radiancia espectral a lo largo de una trayectoria debido a extinción, emisión y dispersión. En una notación conceptual simplificada,

\[
\frac{\mathrm{d}I_\lambda}{\mathrm{d}s}
=-\beta_{e,\lambda} I_\lambda
+j_\lambda
+\beta_{s,\lambda}\int P_\lambda(\Omega',\Omega)I_\lambda(\Omega')\,\mathrm{d}\Omega'.
\]

Aquí, \(I_\lambda\) es la radiancia; \(\beta_e\), el coeficiente de extinción; \(\beta_s\), el de dispersión; \(j\), la emisión; y \(P\), la función de fase que reparte la radiación entre direcciones. ARTDECO organiza estas contribuciones por capas y longitudes de onda y entrega el problema al solver radiativo configurado.

### 4.2. Profundidad óptica

La profundidad óptica de una capa es la integral del coeficiente de extinción a lo largo del espesor:

\[
\tau_\lambda=\int_{z_1}^{z_2}\beta_{e,\lambda}(z)\,\mathrm{d}z.
\]

En una capa homogénea, el proyecto utiliza la aproximación \(\tau_\lambda\approx\beta_{e,\lambda}\Delta z\). Para el aerosol, la suma de las AOD de capa se normaliza a la AOD a 550 nm interpolada desde los canales AERONET. Para la nube, la profundidad óptica se obtiene a partir de la extinción a 550 nm y del solapamiento geométrico entre la nube y las capas del modelo.

### 4.3. Albedo de dispersión simple y factor de asimetría

El albedo de dispersión simple se define como

\[
\omega_0=\frac{\beta_s}{\beta_s+\beta_a},
\]

donde \(\beta_a\) es la absorción. Un valor cercano a uno indica que domina la dispersión; uno cercano a cero, que domina la absorción. El factor de asimetría \(g=\langle\cos\theta\rangle\) es el primer momento angular de la función de fase: valores positivos indican predominio medio hacia delante, valores negativos favorecen la retrodispersión y \(g=0\) solo indica ausencia de preferencia media delante–atrás, no una función de fase necesariamente simétrica o isotrópica. El código exige \(0\leq\omega_0\leq1\) y \(-1<g<1\).

### 4.4. Onda corta y onda larga

SW representa la región de onda corta en la que la fuente dominante suele ser solar. En este proyecto se calcula únicamente 0,350–0,408 µm. LW representa radiación de mayor longitud de onda, asociada en buena parte a la emisión térmica, y se configura entre 4 y 50 µm. La separación no es solo nominal: cada banda utiliza otra parametrización k-distribution, otra malla vertical o espectral cuando corresponde, otros archivos de propiedades y un tratamiento diferente de la superficie.

### 4.5. Radiancia, flujo y tasa de calentamiento

La radiancia conserva información direccional, mientras que el flujo integra la contribución angular sobre una superficie. La plantilla [`disort.py`](../APP/INPUTS/templates/disort.py) establece `Compute_radiance = False`, por lo que la salida principal son flujos. ARTDECO genera flujo descendente, ascendente y directo, además de tasas de calentamiento radiativo. La tasa neta de calentamiento expresa el cambio energético asociado a la divergencia del flujo en una capa; sus unidades deben leerse siempre en el encabezado de cada tabla.

### 4.6. K-distribution y DISORT

El método de distribución-k reduce el coste de representar absorción gaseosa en intervalos espectrales sin resolver línea por línea todo el espectro. El archivo `kdis.py` selecciona `gamesw_1` en SW y `gamelw_1` en LW, con CO₂, O₃ y H₂O en las listas de gases y continuos. DISORT resuelve la transferencia radiativa mediante ordenadas discretas: discretiza el campo angular en un número finito de direcciones o *streams*. La configuración actual utiliza diez streams y una componente de Stokes, es decir, un cálculo escalar sin polarización completa.

## 5. Arquitectura del sistema

### 5.1. Vista general

```mermaid
flowchart LR
    U[Usuario / GUI] --> P[Preparación Python]
    M[MPLNET] --> P
    A[AERONET] --> P
    R[Radiosondeo] --> P
    C[CAMS O3 opcional] --> P
    N[NOAA-20 / valores por defecto] --> P
    T[Plantillas y recursos locales] --> P
    P --> V[Preflight y validación]
    V --> W[Artdeco.py]
    W --> F[Ejecutable Fortran ARTDECO]
    F --> D[DISORT]
    D --> O[ARTDECO-1.2.0/out]
    O --> Q[Tablas de resultados copiadas]
    Q --> X[Validación numérica]
    X --> H[OUTPUTS + logs + historial]
```

La arquitectura tiene cuatro capas. La capa de interacción recoge las selecciones. La capa de preparación adquiere o lee datos, transforma unidades y genera archivos. La capa de ejecución adapta la configuración al motor distribuido y lanza el binario. La capa de aseguramiento comprueba resultados y archiva la evidencia. Esta separación permite identificar si un fallo pertenece a los datos, a la configuración, al solver o a la exportación.

### 5.2. Estructura principal del repositorio

```text
ARTDECO/
├── APP/
│   ├── Main_inputs_ARTDECO.py       # GUI y orquestación interactiva
│   ├── *_artdeco.py                 # generadores de cada componente
│   ├── mplnet.py                    # disponibilidad, descarga y validación
│   ├── execute_ARTDECO.py           # preflight, ejecución y archivado
│   ├── INPUTS/
│   │   ├── templates/               # plantillas Python de configuración
│   │   ├── resources/               # mallas, tablas y observaciones
│   │   └── <ESCENA>/<BANDA>/...     # casos generados
│   ├── ARTDECO-1.2.0/
│   │   ├── Artdeco.py               # driver original
│   │   ├── src/                     # fuentes y ejecutable Fortran
│   │   ├── lib/                     # bibliotecas científicas
│   │   └── doc/                     # manuales locales
│   └── OUTPUTS/                     # salidas persistentes de ejecución
├── scripts/
│   └── run_available_cases.py       # lote reproducible de seis casos
├── tests/                            # pruebas automatizadas
├── validation/20261009/             # evidencia persistente de validación
├── Dockerfile
├── docker_build.sh
└── requirements.txt
```

### 5.3. Componentes y responsabilidades

| Componente | Responsabilidad principal | Produce |
| --- | --- | --- |
| [`Main_inputs_ARTDECO.py`](../APP/Main_inputs_ARTDECO.py) | Interfaz, selección, coordinación y verificación visual | Carpetas de caso y orden de ejecución |
| [`mplnet.py`](../APP/mplnet.py) | Disponibilidad, descarga segura y validación NetCDF | Fechas confirmadas y archivos MPLNET |
| [`prop_rad_aer_artdeco.py`](../APP/prop_rad_aer_artdeco.py) | Selección AERONET, lectura MPLNET y perfil del aerosol | Perfil `(31,3)`, espectro SW y metadatos |
| [`prop_rad_cirrus_artdeco.py`](../APP/prop_rad_cirrus_artdeco.py) | Parametrización óptica de la nube | Matrices espectrales y contenido de hielo |
| [`atmosphere_artdeco.py`](../APP/atmosphere_artdeco.py) | Sondeo, gases, interpolación o fallback estándar | `atmosphere.py` y perfil opcional |
| [`surface_artdeco.py`](../APP/surface_artdeco.py) | Superficie SW/LW | `surface.py` y albedo espectral SW |
| [`geometrics_artdeco.py`](../APP/geometrics_artdeco.py) | Ángulo cenital solar | `geometrics.py` |
| [`particles_artdeco.py`](../APP/particles_artdeco.py) | Capas, AOD/COD y tablas ópticas | `particles.py` y `opt_*.dat` |
| [`main_kdis_disort_artdeco.py`](../APP/main_kdis_disort_artdeco.py) | Configuración global, espectral y solver | `main.py`, `kdis.py`, `disort.py` |
| [`execute_ARTDECO.py`](../APP/execute_ARTDECO.py) | Preflight, aislamiento, ejecución, validación y archivado | Resultados y logs persistentes |
| [`run_available_cases.py`](../scripts/run_available_cases.py) | Reproducción no interactiva de las seis combinaciones | Informe JSON, hashes y artefactos |

## 6. Modelo de casos y convenciones

### 6.1. Escenas

| Código | Nube | Aerosol | Gases atmosféricos | Observación |
| --- | ---: | ---: | ---: | --- |
| `CLD` | Sí | No | Sí | Nube sintética + atmósfera |
| `AER` | No | Sí | Sí | Aerosol AERONET/MPLNET + atmósfera |
| `GAC` | Sí | Sí | Sí | Combinación de las dos anteriores |
| `GAS` | No | No | Sí | Admitido por el código, fuera del lote validado |

### 6.2. Bandas y requisitos

| Caso | Superficie | Nube | Aerosol | Atmósfera fechada |
| --- | --- | --- | --- | --- |
| CLD-SW | Albedo espectral obligatorio | Óptica por capa | No | Opcional |
| AER-SW | Albedo espectral obligatorio | No | Óptica por capa | Opcional |
| GAC-SW | Albedo espectral obligatorio | Óptica por capa | Óptica por capa | Opcional |
| CLD-LW | Lambertiana, albedo derivado de ε y temperatura | Óptica por capa | No | Opcional |
| AER-LW | Lambertiana, albedo derivado de ε y temperatura | No | `opt_aerosol_lw.dat` verificado | Opcional |
| GAC-LW | Lambertiana, albedo derivado de ε y temperatura | Óptica por capa | `opt_aerosol_lw.dat` verificado | Opcional |

La atmósfera fechada es opcional porque existe un fallback deliberado. En cambio, la óptica de aerosol LW no se sintetiza ni se sustituye por una tabla de nube: si falta, los casos correspondientes se bloquean.

### 6.3. Nombres y rutas

Cada caso utiliza el patrón:

```text
INPUTS/<ESCENA>/<SW|LW>/<SW|LW>_YYYYMMDDHH/config/
```

Por ejemplo, `INPUTS/GAC/SW/SW_2025011612/config/` representa la escena combinada del 16/01/2025 a las 12 UTC en onda corta. `main.py` debe declarar exactamente el mismo identificador en `Prefix_of_input_files` y `Output_directory`; el ejecutor rechaza inconsistencias para evitar escribir o leer datos de otro caso.

## 7. Fuentes de datos y recursos

### 7.1. MPLNET

MPLNET aporta el perfil de extinción del aerosol con la altura. [`mplnet.py`](../APP/mplnet.py) consulta el calendario de Barcelona y confirma mediante solicitudes HTTP que el archivo diario es realmente descargable. La ventana predeterminada abarca los cinco años de calendario anteriores, incluido el día final. Existe una caché únicamente en memoria durante treinta minutos; un error de red genera una excepción específica y no se interpreta como un calendario vacío.

El descargador admite NetCDF individual o ZIP. Comprueba el nombre anunciado, la firma binaria NetCDF/HDF5, el tamaño, las variables solicitadas, la estación y las fechas codificadas según convenciones CF. En ZIP rechaza rutas absolutas, segmentos `..`, enlaces simbólicos, nombres duplicados y tamaños descomprimidos excesivos. La descarga se realiza en una zona temporal y solo se publica tras superar la validación. El día anterior puede acompañar al objetivo, pero nunca sustituirlo.

### 7.2. AERONET

AERONET aporta AOD, SSA, factor de asimetría y, en SW, albedo superficial en 440, 675, 870 y 1020 nm. Existen dos políticas que no deben confundirse. Para las escenas con aerosol (`AER` y `GAC`), la selección exige la inversión física y temporalmente válida más próxima dentro de un máximo predeterminado de un día; si un archivo local no contiene una observación suficientemente cercana, el módulo puede consultar el servicio de inversión V3. En las escenas `CLD` o `GAS` de onda corta, cuando no se proporciona albedo, la superficie puede usar una media estacional del mismo año o, como respaldo, la observación histórica válida más próxima, sin imponer ese límite de 24 horas. La campaña de validación constituye un tercer caso controlado: suministra explícitamente la misma inversión local a las escenas SW. La repetición histórica del aerosol solo se permite con una opción explícita y queda marcada como diagnóstico.

Si un archivo AERONET explícito no incluye la columna identificadora del sitio, el lector puede comprobar sus magnitudes y fecha, pero no demostrar por sí solo que pertenezca a Barcelona. Para una trazabilidad más fuerte deberían exigirse siempre metadatos de estación y nivel de producto.

La AOD se interpola en espacio log-log y se extrapola mediante las pendientes de Ångström de los extremos. SSA y `g` se interpolan linealmente dentro del intervalo medido; fuera de 0,44–1,02 µm la política predeterminada mantiene el valor del extremo más cercano y registra la hipótesis. Esta extrapolación es relevante porque la banda SW del proyecto alcanza 0,350 µm, por debajo del canal mínimo de AERONET.

### 7.3. Radiosondeos

[`radiosoun.py`](../APP/radiosoun.py) busca el sondeo exacto de las 00 o 12 UTC. La regla de selección usa 00 UTC antes de las 08, 12 UTC entre las 08 y las 20 y 00 UTC del día siguiente después de las 20. Los archivos locales se reutilizan inicialmente si existen y no están vacíos; `atmosphere_artdeco.py` los analiza y valida después. Una respuesta vacía o HTML se rechaza; no se toma silenciosamente otra fecha.

El repositorio contiene actualmente credenciales incrustadas en este módulo. La memoria no las reproduce. Es una deuda de seguridad prioritaria: deben revocarse o rotarse y sustituirse por variables de entorno, un almacén de secretos o un mecanismo de autenticación externo al código y al historial Git.

### 7.4. CAMS y ozono

Cuando `CAMS_O3.nc` contiene el tiempo solicitado, `atmosphere_artdeco.py` selecciona la celda de longitud y latitud más próxima —sin interpolación espacial—, lee `go3` y convierte la razón másica kg/kg a fracción molar en ppmv mediante el factor de masas molares \(28{,}97/48\times10^6\). Si no existe una muestra utilizable, se conserva el ozono del perfil estándar legado. [`ozone_D1.py`](../APP/ozone_D1.py) es un auxiliar interactivo que descarga otro producto en GRIB; no forma parte automática de la cadena que espera `CAMS_O3.nc` y, además, solicita entrada al importarse, por lo que no es seguro tratarlo como una biblioteca reutilizable sin refactorizarlo.

### 7.5. NOAA-20 y superficie

`surface_artdeco.py` intenta obtener temperatura superficial y emisividad de `NOAA20.nc` para una caja de ±0,5° alrededor de la localización y el día objetivo. Si hay varias muestras elige la temporalmente más próxima; si no hay coincidencia diaria, intenta un promedio del mismo mes y hora. Si tampoco es posible, utiliza 301,15 K y emisividad 0,9843. En SW, esta fuente afecta principalmente a la temperatura superficial, mientras que el albedo espectral procede de AERONET. En LW, la emisividad seleccionada se usa para derivar el albedo constante que sí consume ARTDECO; no se pasa al motor como parámetro independiente.

### 7.6. Recursos internos

Las mallas `lambda_ARTDECO_SW.txt`, `lambda_ARTDECO_LW.txt`, `z_p_ARTDECO_SW.txt` y `z_p_ARTDECO_LW.txt` definen los puntos espectrales y verticales utilizados por los generadores. Las tablas `sca_coef_Baran.txt`, `abs_coef_Baran.txt`, `asym_coef_Baran.txt` y `lambda_Baran.txt` sostienen la parametrización de nube. La biblioteca `ARTDECO-1.2.0/lib` contiene perfiles atmosféricos, tablas k-distribution, propiedades de superficies, funciones de fase y otros recursos consumidos por el motor.

## 8. Diseño y explicación del código

### 8.1. Interfaz y orquestación

[`Main_inputs_ARTDECO.py`](../APP/Main_inputs_ARTDECO.py) es el punto de entrada interactivo. Define rutas relativas a su propia ubicación, fija las bandas, coordenadas y modo de ejecución, y construye la ventana Tkinter. `build_scene_code()` traduce los booleanos de nube y aerosol a `GAC`, `CLD`, `AER` o `GAS`. `case_config_dir()` centraliza la convención de carpetas. `expected_files_for()` analiza `particles.py` y `atmosphere.py` mediante AST para determinar qué recursos se referencian realmente, sin importar ni ejecutar esos módulos. `verify_one_spec()` y `verify_all_specs()` muestran si los archivos obligatorios están presentes y separan la ausencia opcional de un perfil atmosférico fechado.

La consulta inicial a MPLNET se ejecuta en un hilo auxiliar. El hilo no modifica directamente los widgets: deposita el resultado en una cola y `root.after()` lo traslada al hilo principal de Tkinter. Esta decisión evita congelar el bucle gráfico durante esa consulta y respeta el modelo de concurrencia de Tk. La preparación completa del caso y la ejecución del solver, en cambio, son síncronas en los callbacks de la GUI y pueden dejar la ventana temporalmente sin respuesta.

`show_selections()` constituye el orquestador principal. Valida la selección, fija las 12 UTC, obtiene propiedades del aerosol si corresponde, genera atmósfera y geometría, crea configuraciones SW/LW, calcula la nube sintética, genera partículas y anexa metadatos de procedencia. Finalmente verifica los archivos y habilita un botón independiente para ejecutar cada banda. `run_artdeco_simulation()` escribe `dates_ARTDECO.txt`, configura las variables de entorno, llama al ejecutor y presenta los logs persistentes.

### 8.2. Disponibilidad y descarga MPLNET

El módulo [`mplnet.py`](../APP/mplnet.py) separa disponibilidad de descarga. `_Calendar` interpreta la estructura HTML y verifica que estación, versión y producto seleccionados coinciden con lo solicitado. `_public_day()` usa `HEAD` cuando es posible y un `GET` parcial cuando el servidor no lo admite. `get_mplnet_available_dates()` confirma hasta cuatro candidatos en paralelo.

`validate_local_mplnet_file()` permite reproducir un caso sin red. Exige una firma válida, la variable pedida, tiempos CF del día objetivo y evidencia de la estación mediante atributo `site` o nombre canónico. `download_mplnet_range()` aplica límites de tamaño, validaciones antes de mover los archivos y extracción defensiva. Esta parte del código es también una frontera de seguridad porque procesa respuestas y archivos externos.

### 8.3. Propiedades del aerosol

[`prop_rad_aer_artdeco.py`](../APP/prop_rad_aer_artdeco.py) tiene dos responsabilidades. `aeronet_spectrum_artdeco()` construye el comportamiento espectral. Localiza la cabecera real de los archivos AERONET, convierte columnas a valores numéricos, filtra filas no físicas y elige la observación válida más cercana. Puede exigir AOD, SSA y `g` para SW o solo AOD para preparar un caso exclusivamente LW.

`_read_mplnet_extinction()` reconoce la posible dimensión espectral unitaria de MPLNET, identifica el eje temporal por metadatos, decodifica tiempos CF, normaliza alturas a km y extinción a m⁻¹ y convierte altitud sobre el nivel del mar a altura sobre el suelo cuando existe `surface_altitude`. `prop_rad_aer_artdeco()` selecciona el instante más próximo, promedia extinción positiva en ±30 minutos y construye pesos verticales. Por debajo del primer bin lidar válido mantiene la primera extinción positiva, supuesto que queda registrado. AERONET no aporta en este flujo un canal medido a 550 nm: la AOD550 de referencia se deriva por interpolación log-log entre sus canales espectrales.

Si \(q_i\) es la profundidad óptica relativa integrada del perfil MPLNET en la capa \(i\), los pesos se calculan como

\[
w_i=\frac{q_i}{\sum_j q_j},
\qquad
\tau_{550,i}=w_i\,\tau_{550}^{\mathrm{AERONET}}.
\]

La extinción de capa resultante es \(\beta_{e,i}=\tau_{550,i}/\Delta z_i\). Así se conserva la AOD550 interpolada de AERONET y se utiliza MPLNET para repartirla verticalmente. El resultado `profile` tiene tres columnas: peso, AOD550 de capa y extinción550. El resultado espectral SW tiene cuatro filas: longitud de onda, AOD, SSA y `g`.

### 8.4. Propiedades de la nube

[`prop_rad_cirrus_artdeco.py`](../APP/prop_rad_cirrus_artdeco.py) lee los coeficientes de Baran, las longitudes de onda y la malla vertical. Valida que la base y el techo pertenezcan al dominio, que temperatura y extinción sean finitas y que la temperatura esté entre 150 y 300 K. La interfaz aporta una nube entre 1 y 2 km, un perfil de 100 alturas entre 0 y 20 km, temperaturas de 250 a 270 K y extinción de \(10^{-5}\) a \(5\times10^{-5}\,\mathrm{m}^{-1}\).

El módulo invierte la relación parametrizada a 0,532 µm para estimar el contenido de hielo, calcula dispersión y absorción espectrales y obtiene

\[
\beta_e=\beta_s+\beta_a,
\qquad
\omega_0=\frac{\beta_s}{\beta_s+\beta_a}.
\]

Los resultados se interpolan por vecino más próximo a las mallas de ARTDECO. Las matrices contienen 21 capas y el espectro concatenado SW+LW. Una validación final impide extinción negativa, SSA fuera de [0,1], asimetría fuera de (-1,1) o valores no finitos.

### 8.5. Perfil atmosférico

[`atmosphere_artdeco.py`](../APP/atmosphere_artdeco.py) intenta leer un sondeo válido. La altura se expresa sobre el suelo. Primero convierte la humedad relativa observada en concentración de H₂O en ppmv y después interpola presión, temperatura y H₂O a la malla correspondiente. La presión de vapor se aproxima mediante

\[
e_s=6{,}108\exp\left(\frac{17{,}269(T-273{,}15)}{(T-273{,}15)+237{,}19}\right),
\qquad e=\frac{RH}{100}e_s,
\]

y el vapor de agua se expresa como

\[
\mathrm{H_2O}_{ppmv}=10^6\frac{e}{p}.
\]

El relleno depende de la variable: presión y temperatura se completan con el perfil de referencia; H₂O y O₃ se propagan hacia delante y atrás cuando quedan huecos; y el perfil estándar de O₃ se utiliza cuando no hay CAMS. El código corrige además duplicados consecutivos de presión y escribe columnas de altura, presión, temperatura, H₂O y O₃. Si la lectura o descarga del sondeo falla, `use_standard_atmosphere()` modifica `atmosphere.py` para utilizar `afgl_us62`, establece `Atmosphere_in_ppmv = False` y conserva el motivo en comentarios. El archivo estándar contiene densidades moleculares en cm⁻³; etiquetarlo como ppmv sería un error de unidades.

### 8.6. Geometría solar

[`geometrics_artdeco.py`](../APP/geometrics_artdeco.py) calcula el ángulo cenital solar mediante una aproximación dependiente del día del año, latitud, longitud, declinación y ecuación del tiempo. Trabaja con hora entera y una aproximación anual de 365 días; además, una rama especial para medianoche queda sobrescrita a continuación. Estas limitaciones no afectan de forma decisiva al caso validado de las 12 UTC, pero impiden considerar el cálculo una efeméride astronómica de alta precisión. La salida se redondea a tres decimales y se escribe como una lista de ángulos. Para el caso validado del 16/01/2025 a las 12 UTC se obtuvo 62,284°. La plantilla contiene además listas de ángulos de observación, aunque no se generan radiancias con la configuración actual.

### 8.7. Superficie

[`surface_artdeco.py`](../APP/surface_artdeco.py) genera tratamientos distintos por banda. En SW usa una superficie lambertiana con albedo de AERONET, interpola los cuatro canales y mantiene el valor de 1020 nm por encima de esa longitud. Añade puntos extremos en 0,2 y 4,0 µm para que las longitudes internas de trabajo no queden fuera de la tabla. Esta extensión evita un error numérico, pero debe interpretarse como una hipótesis de borde y no como observación adicional.

En LW usa una superficie lambertiana constante. Bajo el supuesto de superficie opaca y equilibrio local, la ley de Kirchhoff relaciona emisividad y absortividad, y el generador aproxima el albedo o reflectividad mediante \(A=1-\varepsilon\). El archivo activo de la validación [`surface.py`](../validation/20261009/OUTPUTS/CLD/LW/LW_2025011612/config/surface.py) registra emisividad 0,984457, albedo 0,015543 y temperatura 287,031677 K. No obstante, `BasicParameters()` solo devuelve a ARTDECO el tipo de superficie, el albedo y la temperatura: `Surface_emissivity` queda como variable de procedencia no consumida directamente. Por ello, la emisividad efectiva del cálculo se infiere a partir del albedo bajo la hipótesis anterior. Cuando no hay dato útil se aplican los valores por defecto ya descritos.

### 8.8. Partículas y acoplamiento por capas

[`particles_artdeco.py`](../APP/particles_artdeco.py) transforma las matrices físicas en el contrato de ARTDECO. Comprueba formas, finitud y rangos. Para la nube calcula el solapamiento entre cada capa y el intervalo base-techo, obtiene COD550 y crea una entrada y un archivo óptico por capa activa. Para el aerosol SW crea una entrada por capa con AOD positiva y escala la extinción espectral con el cociente \(\mathrm{AOD}(\lambda)/\mathrm{AOD}(550)\).

Para LW, la AOD vertical del aerosol se redistribuye mediante intersecciones geométricas entre la malla SW y la malla LW. Se verifica que la suma permanezca constante. Sin embargo, la forma espectral de extinción, SSA y `g` debe proceder de `opt_aerosol_lw.dat`; el código valida cinco columnas, orden espectral, cobertura, referencia a 0,55 µm y rangos físicos. No extrapola AERONET SW para inventar propiedades LW.

La configuración usa truncación `dm`, diez coeficientes de Legendre y `TMS_correction = False`. Cada tabla H-G escrita contiene longitud de onda, número de ángulos, extinción, SSA y asimetría.

### 8.9. Configuración general

[`main_kdis_disort_artdeco.py`](../APP/main_kdis_disort_artdeco.py) parte de plantillas y sustituye asignaciones por nombre. `main.py` activa partículas cuando existe nube o aerosol, fija prefijos y directorios. `kdis.py` selecciona `gamesw_1` o `gamelw_1` y el rango espectral. `disort.py` se copia sin alterar para conservar diez streams, emisión térmica activa, cálculo de flujos y criterio de convergencia cero.

El uso de plantillas reduce duplicación, pero algunos módulos heredados todavía dependen de índices de línea concretos. Esta mezcla de sustitución semántica y posición fija es una deuda de mantenibilidad: un cambio de comentarios o del orden de una plantilla puede afectar a los generadores basados en índices.

### 8.10. Ejecutor robusto

[`execute_ARTDECO.py`](../APP/execute_ARTDECO.py) valida `dates_ARTDECO.txt`, limita las escenas admitidas, impide fechas duplicadas y construye la ruta de cada caso. Lee valores literales con AST, lo que evita ejecutar configuraciones durante el preflight. Antes de llamar al motor limpia entradas y salidas temporales del caso y elimina bytecode de módulos de configuración. Esta limpieza resuelve un riesgo real: Python puede reutilizar un `.pyc` de otro caso con el mismo tamaño y marca temporal.

El ejecutor copia únicamente la óptica exacta referenciada por cada partícula, la atmósfera declarada y la superficie SW necesaria. Llama a `Artdeco.py execute <config_dir>` con el mismo intérprete Python. Después inspecciona el log y las salidas. Admite notación Fortran `D`, exponentes sin `E` y comentarios, pero rechaza asteriscos de desbordamiento, `NaN`, infinitos y tablas sin filas numéricas.

Incluso en caso de error, `move_outputs()` conserva la configuración parcial y los logs. La salida más reciente queda en una ruta estable y cada intento se copia además a `runs/<caso>/<timestamp UTC>/`. De este modo, repetir una fecha no destruye la evidencia anterior.

### 8.11. Driver original y núcleo Fortran

[`ARTDECO-1.2.0/Artdeco.py`](../APP/ARTDECO-1.2.0/Artdeco.py) copia las configuraciones a `input`, instancia `ArtdecoConfig`, valida opciones, escribe los archivos de entrada del motor, prepara enlaces y bibliotecas y llama a `src/artdeco`. Después transforma y renombra las salidas con el prefijo `ARTDECO_`.

El directorio [`src`](../APP/ARTDECO-1.2.0/src) contiene módulos de capas, propiedades ópticas, integración de bandas, radiación solar y llamadas a varios solvers. Incluye implementaciones o adaptadores para DISORT, doubling-adding, Monte Carlo, dispersión simple, Mie, truncación de matrices de fase, superficies y métodos numéricos. El `Makefile` utiliza por defecto `gfortran`, optimización `-O2`, comprobación de límites y compatibilidad con código Fortran legado. La aplicación usa el ejecutable ya distribuido; reconstruir la imagen Docker no recompila necesariamente el núcleo.

### 8.12. Automatización de validación

[`scripts/run_available_cases.py`](../scripts/run_available_cases.py) reproduce CLD, AER y GAC en ambas bandas usando archivos MPLNET y AERONET locales explícitos. Genera cada banda por separado, registra supuestos, calcula hashes SHA-256, captura `stdout` y `stderr`, invoca el ejecutor y actualiza atómicamente un `report.json`. Un caso sin óptica de aerosol LW se clasifica como `blocked`; otros errores de preparación o ejecución conservan categorías distintas.

## 9. Flujo completo de una ejecución

1. El usuario selecciona nube, aerosol, SW/LW y una fecha en la GUI.
2. La aplicación fija las 12:00 UTC y deriva el código de escena.
3. Si existe aerosol, confirma que MPLNET dispone del día elegido.
4. Si hay aerosol, selecciona una inversión AERONET dentro de la tolerancia de 24 horas; para `CLD`/`GAS` SW sin albedo explícito aplica la política estacional o histórica de superficie descrita en 7.2.
5. Lee MPLNET, promedia el perfil próximo y normaliza su forma a la AOD550 interpolada de AERONET.
6. Intenta construir la atmósfera desde un radiosondeo; si no puede, declara `afgl_us62`.
7. Calcula el ángulo cenital solar.
8. Genera `main.py`, `kdis.py` y `disort.py` para cada banda.
9. Genera la superficie: albedo espectral SW o constante LW.
10. Si hay nube, calcula sus propiedades ópticas sintéticas.
11. Genera `particles.py` y todas las tablas `opt_*.dat` requeridas.
12. Verifica archivos obligatorios y opcionales antes de habilitar la simulación.
13. Escribe el lote `dates_ARTDECO.txt` y selecciona una banda con `ARTDECO_SPECS`.
14. El ejecutor confirma disponibilidad o valida el MPLNET local, limpia estado antiguo y prepara las bibliotecas.
15. `Artdeco.py` traduce las configuraciones al formato del ejecutable Fortran.
16. El núcleo ARTDECO y DISORT calculan los flujos y tasas radiativas.
17. El ejecutor comprueba log, tablas obligatorias y finitud numérica.
18. Las tablas se generan primero en `ARTDECO-1.2.0/out`; después se validan y se copian resultados, configuración, referencias y logs disponibles a `OUTPUTS` y al historial de intentos.

## 10. Configuración científica actual

| Parámetro | Valor actual | Origen |
| --- | --- | --- |
| Localización | 41,38° N; 2,11° E | GUI |
| Hora | 12:00 UTC | GUI |
| SW | 0,350–0,408 µm | constantes de la aplicación |
| LW | 4–50 µm | constantes de la aplicación |
| Modo | `kdis` | `main.py` |
| Parametrización SW/LW | `gamesw_1` / `gamelw_1` | generador `kdis.py` |
| Gases | CO₂, O₃, H₂O | plantilla `kdis.py` |
| Solver | DISORT | plantilla `main.py` |
| Streams | 10 | plantilla `disort.py` |
| Stokes | 1, escalar | plantilla `main.py` |
| Rayleigh | Activado | plantilla `main.py` |
| Radiancias | Desactivadas | plantilla `disort.py` |
| Emisión térmica | Activada | plantilla `disort.py` |
| Solo térmica | Desactivado | plantilla `disort.py` |
| Superficie | Lambertiana | generador de superficie |
| Truncación de fase | `dm`, 10 coeficientes | plantilla `particles.py` |
| TMS | Desactivado | plantilla `particles.py` |
| Nube de la GUI | base 1 km, techo 2 km | `show_selections()` |

Los valores deben tratarse como configuración del experimento, no como constantes universales. Cambiar la pregunta científica puede exigir ampliar la banda SW, justificar otra nube, aumentar streams o usar perfiles meteorológicos observados.

## 11. Entradas y salidas

### 11.1. Archivos de configuración

`main.py` contiene opciones globales y destinos; `kdis.py`, absorción gaseosa y dominio espectral; `disort.py`, opciones del solver; `atmosphere.py`, perfil y gases uniformes; `geometrics.py`, iluminación y observación; `surface.py`, condición inferior; y `particles.py`, lista de capas y referencias ópticas. Son módulos Python de configuración ejecutables: contienen sobre todo parámetros y pequeñas funciones, no la lógica principal de la aplicación. El preflight propio inspecciona sus literales mediante AST sin importarlos, pero el driver original de ARTDECO sí los importa y ejecuta; por ello, solo deben usarse configuraciones generadas o revisadas.

### 11.2. Tablas científicas

Los archivos `atm_*.dat` describen niveles, presión, temperatura y gases. `surfalb_*.dat` contiene longitud de onda y albedo. `opt_*.dat` contiene propiedades ópticas espectrales. El significado de una tabla depende de quién la referencia; una coincidencia de forma o nombre no autoriza reutilizar una tabla de nube como aerosol.

### 11.3. Resultados esperados

En la configuración k-distribution sin filtros, el ejecutor exige:

- `ARTDECO_Incoming_radiation_flux.dat`;
- `ARTDECO_Kdis_bands_flux.dat`;
- `ARTDECO_Integrated_flux.dat`;
- `ARTDECO_Warming_rate.dat`;
- `ARTDECO_Net_radiative_heating_rate.dat`.

La carpeta persistente adopta esta forma:

```text
OUTPUTS/<ESCENA>/<BANDA>/<BANDA>_YYYYMMDDHH/
├── ARTDECO_*.dat
├── config/
│   ├── *.py
│   ├── *.dat
│   └── reference/           # recursos compartidos cuando procede
└── log/
    ├── logfile.txt          # salida del motor, solo si se creó y es reciente
    └── runner.log           # preflight y driver
```

El historial completo se guarda en `OUTPUTS/<ESCENA>/<BANDA>/runs/<CASO>/<timestamp_UTC>/`. `runner.log` documenta siempre que puede el preflight y el driver; `logfile.txt` solo se copia si el motor llegó a crearlo y el archivo pertenece al intento actual. Por tanto, un rechazo previo puede conservar únicamente el primer log.

## 12. Instalación y ejecución

### 12.1. Dependencias

[`requirements.txt`](../requirements.txt) declara NumPy, Pandas, SciPy y SymPy para cálculo; netCDF4 para datos científicos; Requests para HTTP; Pillow, Tk y tkcalendar para la interfaz; y cdsapi para el auxiliar CAMS. La mayoría de versiones están fijadas exactamente, pero `requests` usa el rango `>=2.31,<3` y `tk` no fija versión. El archivo contiene además una entrada duplicada de `netCDF4` y convendría revisar la necesidad del paquete PyPI `tk`, pues Tk suele instalarse como dependencia del sistema.

### 12.2. Docker

[`Dockerfile`](../Dockerfile) parte de Python 3.12, copia `APP`, instala Xauth, Tk, `libgfortran5` y dependencias Python y lanza `Main_inputs_ARTDECO.py`. [`docker_build.sh`](../docker_build.sh) construye la imagen `app1`, configura X11 y monta las carpetas persistentes para `GAC`, `AER`, `CLD` y `OUTPUTS`; no monta `INPUTS/GAS`.

El Dockerfile contiene una observación de portabilidad: declara `USER $USERNAME` antes de definir y crear ese usuario. Dado que existen imágenes ya construidas, esto no invalida los resultados registrados, pero el orden debería corregirse y verificarse desde una construcción limpia. El script usa `sudo`, modifica la pertenencia al grupo Docker y está orientado a Linux/WSL con X11; no es directamente portable a todos los entornos.

### 12.3. Ejecución interactiva

```bash
./docker_build.sh
```

Este comando se ejecuta en Linux o WSL con Docker y X11 disponibles. Tras abrir la GUI se seleccionan escena, banda y una fecha válida; se pulsa **Preparar inputs** y, si no aparecen errores, se ejecuta SW o LW con su botón correspondiente.

### 12.4. Ejecución del ejecutor

```bash
ARTDECO_SPECS=SW python3 APP/execute_ARTDECO.py
ARTDECO_SPECS=LW python3 APP/execute_ARTDECO.py
```

Estos comandos requieren ejecutarse dentro del contenedor o en un entorno Linux compatible: el binario distribuido `src/artdeco` es Linux y el wrapper usa enlaces simbólicos y convenciones Unix. No son comandos nativos de PowerShell/Windows. `APP/dates_ARTDECO.txt` debe contener el código, el número de casos y las fechas `YYYYMMDDHH`. `ARTDECO_APP_ROOT` permite cambiar la raíz, `ARTDECO_DATES_FILE` seleccionar otro lote y `ARTDECO_MPLNET_FILE` utilizar un NetCDF local validado sin consulta pública.

### 12.5. Reproducción del lote validado

```bash
python3 scripts/run_available_cases.py --date 2025011612 \
  --mplnet validation/20261009/data/MPLNET_V3_L1_AER_20250116_MPL44263_Barcelona.nc4 \
  --aeronet validation/20261009/data/AERONET_20250115_20250117_ALM15.all
```

El lote también debe ejecutarse dentro del contenedor o en Linux compatible. Proporcionar archivos locales evita las rutas normales de descarga, pero no bloquea técnicamente la conectividad; la receta reproducible documentada en `validation/20261009/README.md` añade `--network none` al ejecutar el contenedor.

El script devuelve código 1 mientras alguna de las seis combinaciones esté bloqueada o falle. En el estado actual ese retorno es esperado por la ausencia de óptica aerosol LW.

## 13. Verificación y validación

### 13.1. Pruebas automatizadas

El repositorio incluye 40 pruebas `unittest` en [`tests`](../tests). Además del registro persistente, las 40 se volvieron a ejecutar satisfactoriamente durante la revisión de esta memoria el 23/10/2026. Las pruebas de `test_execute_artdeco.py` cubren limpieza de caché, tablas requeridas, formatos reales, resultados ausentes, `NaN`/Inf, desbordamientos, logs y selección MPLNET. Las pruebas de `test_mplnet_local.py` cubren firma NetCDF, estación, nombre canónico, variables, tiempos CF, día objetivo y un archivo real.

Desde la raíz del repositorio y con las dependencias instaladas, la suite se reproduce con:

```bash
python -m unittest discover -s tests -v
```

Estas pruebas se concentran en el ejecutor y el contrato MPLNET. No constituyen una cobertura unitaria completa de todos los generadores, por lo que sería conveniente añadir pruebas directas para atmósfera, superficie, nube, aerosol y geometría.

### 13.2. Validación persistente de seis casos

La evidencia se encuentra en [`validation/20261009`](../validation/20261009). El caso utiliza Barcelona, 16/01/2025 a las 12 UTC, MPLNET local real e inversión AERONET local. Los resultados registrados son:

| Caso | Estado | Resultado |
| --- | --- | --- |
| CLD-SW | Éxito | 5 tablas, valores finitos, `Exit ARTDECO OK` |
| CLD-LW | Éxito | 5 tablas, valores finitos, `Exit ARTDECO OK` |
| AER-SW | Éxito | 5 tablas, valores finitos, `Exit ARTDECO OK` |
| AER-LW | Bloqueado | Falta `opt_aerosol_lw.dat` científico |
| GAC-SW | Éxito | 5 tablas, valores finitos, `Exit ARTDECO OK` |
| GAC-LW | Bloqueado | Falta `opt_aerosol_lw.dat` científico |

En total se verificaron 20 archivos de resultados. AER-SW y GAC-SW conservaron una AOD550 de 0,104930931833 frente al valor de entrada 0,10493093185923429, derivado por interpolación de los canales AERONET; la diferencia es compatible con el redondeo de escritura. MPLNET se centró a las 11:59:30 UTC. La inversión AERONET fue del 17/01/2025 a las 09:25:44 UTC, separada 21 h 25 min 44 s y por tanto dentro del límite de un día.

### 13.3. Advertencias e interpretación

Los logs contienen advertencias DISORT sobre saltos verticales grandes de temperatura. La malla atmosférica estándar agrupa componentes MPLNET inferiores a 1 km en la capa 0–1 km. Se conserva AOD total, pero se pierde resolución vertical. Ambas circunstancias limitan la precisión de la interpretación, aunque no impiden la finalización computacional.

Los cuatro éxitos demuestran que la cadena genera entradas consumibles y salidas finitas para esos casos. No demuestran por sí solos que el modelo reproduzca medidas radiométricas reales. Una validación científica adicional debería comparar flujos o radiancias con observaciones independientes y realizar análisis de sensibilidad.

## 14. Trazabilidad y reproducibilidad

El proyecto conserva la fecha objetivo, fuentes seleccionadas, metadatos de AERONET/MPLNET, configuración efectiva, recursos ópticos, perfil estándar cuando se usa, log del driver, log del motor y resultados. El lote añade inventarios y SHA-256. Esto permite responder a preguntas fundamentales: qué archivo se empleó, si fue modificado, qué hipótesis espectral se aplicó, qué versión de la configuración se ejecutó y qué intento produjo una tabla.

La reproducibilidad sigue teniendo límites. Las consultas de red cambian con la disponibilidad remota; las imágenes Docker existentes no sustituyen una receta de construcción completamente determinista; `requirements.txt` fija muchas versiones Python, pero deja algún rango, alguna entrada sin versión y no aporta hashes; y el binario Fortran distribuido depende de su entorno de compilación. Para una reproducción de largo plazo convendría fijar digest de imagen, registrar compilador y bibliotecas, generar un manifiesto de todos los recursos y separar datos crudos de artefactos derivados.

## 15. Calidad del software

### 15.1. Fortalezas

- Separación razonable entre adquisición, transformación, configuración, ejecución y validación.
- Validación explícita de unidades, formas y rangos físicos en módulos críticos.
- Uso de AST para leer configuraciones sin ejecutar código durante el preflight.
- Tratamiento defensivo de descargas y ZIP MPLNET.
- Selección temporal explícita y prohibición de sustituciones silenciosas.
- Conservación de AOD al redistribuir perfiles entre mallas.
- Detección de falsos éxitos del proceso Fortran.
- Historial persistente de intentos y archivado de las principales entradas generadas y referencias críticas.
- Reproducción offline mediante observaciones locales validadas.

### 15.2. Deuda técnica

- Credenciales incrustadas en `radiosoun.py`.
- Módulos extensos con estado global de GUI y responsabilidades múltiples.
- Generadores que en algunos puntos dependen de índices fijos de plantillas.
- Ausencia de un paquete Python formal y de configuración tipada común.
- Mezcla de español e inglés en comentarios, nombres y mensajes.
- Dos vías de ejecución —GUI y lote— con cierta lógica duplicada.
- Recursos generados, binarios, ejemplos y fuentes conviven en un árbol muy grande.
- Cobertura de pruebas concentrada en dos áreas, sin CI visible en el repositorio.
- `requirements.txt` duplicado parcialmente y sin separación entre ejecución, GUI y desarrollo.
- Dockerfile y script de construcción ligados a X11, `sudo` y supuestos de Linux/WSL.

### 15.3. Riesgos de seguridad y operación

El primer riesgo es la exposición de secretos en el código y posiblemente en el historial Git. El segundo es ejecutar archivos de configuración Python de procedencia no confiable: aunque el preflight usa AST, el driver original los importa después. El tercero es la dependencia de servicios externos y formatos que pueden cambiar. El cuarto es el volumen de archivos científicos y salidas, que puede causar consumo elevado de disco. El quinto combina dos superficies distintas: `docker_build.sh` añade al usuario anfitrión al grupo `docker`, lo que otorga acceso de gran alcance al daemon, y comparte X11/Xauthority con el contenedor. El script no monta `/var/run/docker.sock` dentro del contenedor. Ambos permisos deben limitarse en entornos compartidos.

La validación MPLNET mitiga varios riesgos de archivos externos, pero deberían añadirse controles equivalentes para todos los formatos descargados, eliminar credenciales, reducir privilegios del contenedor y documentar políticas de retención de resultados.

## 16. Limitaciones científicas

1. La nube es sintética y no una observación del día.
2. La banda SW es estrecha; no representa el balance solar total.
3. SSA y `g` se prolongan fuera de los canales AERONET mediante valores de borde.
4. El perfil MPLNET determina la forma vertical y AERONET la AOD total; la combinación supone compatibilidad espacial y temporal.
5. Bajo el primer bin lidar se mantiene una extinción constante.
6. Un promedio de ±30 minutos suaviza variabilidad temporal.
7. La atmósfera estándar no describe el estado meteorológico exacto del caso.
8. La interpolación atmosférica por vecino más próximo y los rellenos introducen discontinuidades.
9. La aproximación lambertiana ignora anisotropía de la reflexión superficial.
10. El padding espectral de superficie SW utiliza valores constantes fuera del rango medido.
11. Diez streams constituyen una elección numérica que debería someterse a convergencia.
12. No se calculan radiancias ni polarización completa en la configuración actual.
13. La óptica aerosol LW está ausente y bloquea dos casos.
14. La validez numérica no equivale a validación frente a observaciones radiométricas.
15. La nube de hielo sintética entre 1 y 2 km no es representativa de un cirro típico sin una justificación termodinámica específica.
16. La geometría solar usa hora entera y aproximaciones de calendario, no una biblioteca astronómica de alta precisión.
17. La selección CAMS usa la celda de rejilla más próxima, sin interpolación espacial.
18. Un archivo AERONET sin metadato de sitio no permite verificar plenamente su identidad geográfica.

## 17. Propuestas de mejora

### 17.1. Prioridad crítica

1. Revocar las credenciales presentes en el código y migrar a secretos externos.
2. Obtener, documentar y validar una fuente científica para `opt_aerosol_lw.dat`.
3. Reconstruir la imagen desde cero tras corregir el orden de usuario del Dockerfile.
4. Crear un manifiesto versionado de datos, licencias, procedencia y hashes.

### 17.2. Prioridad alta

1. Extraer una clase o dataclass `CaseConfig` común a GUI y lote.
2. Sustituir modificaciones por número de línea por un escritor estructurado de configuración.
3. Añadir pruebas unitarias de cada generador y pruebas de conservación de unidades.
4. Integrar CI que ejecute pruebas rápidas sin red y una validación pesada opcional.
5. Separar datos crudos, caché, casos generados, binarios y resultados.
6. Fijar dependencias con hashes o una imagen identificada por digest.

### 17.3. Prioridad científica

1. Comparar salidas con medidas de flujo o radiancia independientes.
2. Ejecutar sensibilidades a streams, perfil atmosférico, albedo, altura y espesor de nube.
3. Sustituir la nube sintética por un producto observado cuando la pregunta lo requiera.
4. Cuantificar incertidumbres temporales y espaciales AERONET–MPLNET.
5. Evaluar una interpolación atmosférica físicamente más suave y conservativa.
6. Documentar la región espectral efectiva de cada tabla k-distribution.

### 17.4. Prioridad de experiencia de usuario

1. Ejecutar preparación y solver fuera del hilo de la GUI, con progreso y cancelación segura.
2. Mostrar en pantalla la procedencia y antigüedad de cada dato antes de ejecutar.
3. Ofrecer un resumen final que diferencie éxito computacional, advertencias y validez científica.
4. Permitir parametrizar coordenadas, hora, bandas y nube sin editar código.

## 18. Conclusiones

El proyecto convierte una distribución científica compleja en una cadena de trabajo utilizable y auditable. Su principal aportación no es modificar la formulación de ARTDECO, sino integrar datos, preparar configuraciones coherentes, aislar ejecuciones y verificar resultados con más rigor que el driver original. La combinación de AERONET y MPLNET, el fallback atmosférico explícito, la generación por capas y el historial de intentos son elementos valiosos para la reproducibilidad.

La validación persistente demuestra cuatro casos ejecutados correctamente con el motor ARTDECO real bajo las hipótesis documentadas y evita presentar como correctos los dos casos que carecen de un recurso científico imprescindible. Esta conducta —bloquear en vez de inventar— es una fortaleza metodológica. Al mismo tiempo, la nube sintética, la atmósfera estándar, las extensiones espectrales y las advertencias de malla obligan a interpretar los resultados como experimentos de modelización bajo supuestos definidos.

Para convertir el prototipo validado en una herramienta científica madura, las prioridades son asegurar credenciales, completar la óptica aerosol LW, reforzar pruebas y empaquetado, y realizar validación física externa. Con esas mejoras, la arquitectura existente ofrece una base sólida para campañas reproducibles de transferencia radiativa.

## 19. Glosario

| Término | Significado |
| --- | --- |
| AER | Escena con aerosol y gases |
| AERONET | Red fotométrica que proporciona propiedades integradas y espectrales del aerosol |
| AGL | Altura sobre el nivel del suelo |
| AOD | Profundidad óptica de aerosol |
| ARTDECO | Motor de propiedades ópticas y transferencia radiativa usado por el proyecto |
| ASL | Altitud sobre el nivel del mar |
| BRDF | Función bidireccional de distribución de reflectancia |
| CF | Convenciones para coordenadas y tiempos en datos científicos |
| CLD | Escena con nube y gases |
| COD | Profundidad óptica de nube |
| DISORT | Solver de transferencia radiativa por ordenadas discretas |
| GAC | Escena con gases, aerosol y nube |
| GAS | Escena sin partículas, solo atmósfera gaseosa |
| IWC | Contenido de agua en forma de hielo |
| LW | Onda larga |
| MPLNET | Red lidar que aporta perfiles verticales, entre otros productos |
| NetCDF | Formato de datos científicos autocontenidos y multidimensionales |
| SSA | Albedo de dispersión simple |
| SZA | Ángulo cenital solar |
| SW | Onda corta |
| UTC | Escala temporal de referencia usada por los casos |

## Anexo A. Matriz de trazabilidad

| Necesidad | Implementación | Evidencia |
| --- | --- | --- |
| Seleccionar escenas | Checkboxes GUI y `build_scene_code()` | `Main_inputs_ARTDECO.py` |
| Confirmar disponibilidad aerosol | Calendario + comprobación HTTP | `mplnet.py` |
| Usar archivos locales | `validate_local_mplnet_file()` | pruebas MPLNET y lote |
| Conservar AOD550 | Normalización del perfil | `result_checks.json` |
| Diferenciar SW/LW | Carpetas y configuraciones separadas | casos generados |
| No inventar aerosol LW | Bloqueo si falta recurso | AER-LW y GAC-LW bloqueados |
| Evitar caché de otro caso | Limpieza selectiva de bytecode | pruebas del ejecutor |
| Detectar falsos éxitos | Log + tablas + finitud | 28 pruebas del ejecutor |
| Conservar cada intento | `runs/<caso>/<timestamp>` | validación persistente |
| Reproducir entradas | Config, referencias y SHA-256 | `report.json` y `sources.json` |

## Anexo B. Lista de comprobación de reproducibilidad

- [ ] Registrar commit o snapshot exacto del código.
- [ ] Registrar digest de la imagen Docker.
- [ ] Conservar archivos MPLNET y AERONET originales con hashes.
- [ ] Registrar fecha objetivo y zona horaria UTC.
- [ ] Conservar `main.py`, `kdis.py`, `disort.py`, `atmosphere.py`, `geometrics.py`, `surface.py` y `particles.py`.
- [ ] Conservar todas las tablas `atm_`, `surfalb_` y `opt_` utilizadas.
- [ ] Identificar si la atmósfera es sondeo o `afgl_us62`.
- [ ] Identificar si la nube es sintética u observada.
- [ ] Revisar advertencias DISORT.
- [ ] Exigir `Exit ARTDECO OK` y tablas finitas.
- [ ] Conservar `runner.log` y, cuando el motor lo haya generado, `logfile.txt`.
- [ ] No interpretar un caso bloqueado como resultado cero.

## Anexo C. Documentación primaria local

- [`Technical_User_Guide.pdf`](../APP/ARTDECO-1.2.0/doc/Technical_User_Guide.pdf): guía técnica distribuida con ARTDECO.
- [`Disort_documentation.pdf`](../APP/ARTDECO-1.2.0/doc/Disort_documentation.pdf): documentación local del solver.
- [`GAME___ARTDECO_manual.pdf`](../APP/GAME___ARTDECO_manual.pdf): manual incluido en la aplicación.
- [`README.MD`](../README.MD): guía operativa y científica del repositorio.
- [`validation/20261009/README.md`](../validation/20261009/README.md): resumen de la validación persistente.
- [`result_checks.json`](../validation/20261009/result_checks.json): comprobaciones de resultados y conservación de AOD.

## Anexo D. Bibliografía y fuentes científicas mínimas

- Stamnes, K., Tsay, S.-C., Wiscombe, W. y Jayaweera, K. (1988). «Numerically stable algorithm for discrete-ordinate-method radiative transfer in multiple scattering and emitting layered media». *Applied Optics*, 27(12), 2502–2509. Referencia fundacional de DISORT citada también por la documentación distribuida.
- *ARTDECO 1.2.0 Technical User Guide*. Manual técnico incluido en [`APP/ARTDECO-1.2.0/doc`](../APP/ARTDECO-1.2.0/doc).
- *DISORT documentation*. Documento incluido con el motor en [`Disort_documentation.pdf`](../APP/ARTDECO-1.2.0/doc/Disort_documentation.pdf).
- Documentación y archivos locales de AERONET V3 y MPLNET V3 empleados por el proyecto, cuya fecha, estación, producto y hash deben acompañar a cada experimento.
- Tablas y documentación local de la parametrización de Baran y de las distribuciones-k GAME incluidas con ARTDECO. Para una entrega académica formal conviene completar autoría, año, DOI y edición exacta a partir de la procedencia de dichos recursos, sin inferirlos únicamente del nombre de archivo.

