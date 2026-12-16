# Memoria técnica y didáctica del proyecto ARTDECO

**Título propuesto:** Cómo se prepara y se calcula el viaje de la radiación a través de una atmósfera con nubes y aerosoles  
**Autor/a:** [Nombre del/de la estudiante]  
**Titulación y centro:** [Titulación] — [Centro]  
**Tutor/a:** [Nombre del/de la tutor/a]  
**Fecha:** 23 de octubre de 2026

## Cómo leer esta memoria

Esta memoria explica el mismo proyecto dos veces y de forma intercalada. En cada apartado aparece primero un párrafo técnico, útil para una defensa académica o para trabajar con el código, y justo después un párrafo que transmite la misma idea con palabras y ejemplos comprensibles para una persona de unos diez años. La explicación sencilla evita algunos matices matemáticos, pero no cambia qué datos son reales, qué elementos son supuestos y qué casos funcionan actualmente.

## Índice temático

- Apartados 1–9: finalidad, física básica, escenas, bandas, fecha y organización.
- Apartados 10–13: interfaz, concurrencia y adquisición segura de MPLNET.
- Apartados 14–19: AERONET y construcción del aerosol espectral y vertical.
- Apartados 20–26: atmósfera, ozono, geometría y superficie.
- Apartados 27–31: nube, parametrización, capas y limitación del aerosol LW.
- Apartados 32–43: configuraciones, k-distribution, DISORT, motor y resultados.
- Apartados 44–51: historial, reproducibilidad, Docker, lote y pruebas.
- Apartados 52–58: procedencia, unidades, seguridad y limitaciones científicas.
- Apartados 59–64: uso, diagnóstico, mejoras y conclusión.
- Secciones finales: mapa del código, mini glosario y documentos para ampliar.

---

## 1. Qué es el proyecto

**Párrafo técnico.** El repositorio implementa una capa de preparación, ejecución y validación alrededor de ARTDECO 1.2.0, un modelo de propiedades ópticas y transferencia radiativa. La aplicación propia está escrita principalmente en Python y se encarga de seleccionar una escena, adquirir observaciones, convertir unidades, interpolar perfiles, generar configuraciones, invocar el motor y validar sus tablas. El cálculo intensivo lo realiza el ejecutable Fortran distribuido con ARTDECO, utilizando en la configuración actual el solver DISORT. Por tanto, el proyecto es una integración de datos, software de orquestación y modelo numérico, no un único algoritmo aislado.

**Para 10 años.** Imagina un laboratorio virtual para averiguar qué le pasa a la luz cuando atraviesa el cielo. Una parte del programa reúne todos los ingredientes y escribe una receta muy ordenada. Otra parte, mucho más rápida haciendo cuentas, sigue el camino de la luz. Al final hay un inspector que mira si la máquina terminó bien y si no dejó resultados imposibles.

## 2. Para qué sirve

**Párrafo técnico.** El objetivo es estudiar cómo los gases, aerosoles, nubes y la superficie modifican los flujos radiativos en una columna atmosférica. El programa genera perfiles verticales y propiedades espectrales para representar absorción, dispersión y emisión. Las salidas permiten analizar flujo descendente, ascendente y directo, así como tasas de calentamiento radiativo por capa. En su estado actual el proyecto sirve sobre todo para preparar experimentos reproducibles y comparar configuraciones, siempre teniendo en cuenta los supuestos de cada escena.

**Para 10 años.** Sirve para responder preguntas como estas: “¿Cuánta luz baja desde arriba?”, “¿Cuánta rebota hacia el cielo?”, “¿Qué parte se queda atrapada en una nube?” o “¿Cómo cambia el calor del aire?”. No mira el cielo con una cámara; construye un cielo con números y hace una simulación, como cuando un videojuego calcula qué ocurriría dentro de su mundo.

## 3. La idea de transferencia radiativa

**Párrafo técnico.** La transferencia radiativa estudia la evolución de la radiancia al propagarse por un medio que extingue, emite y redistribuye energía. La extinción reúne absorción y dispersión. La absorción retira energía del haz y puede transformarla en energía interna; la dispersión cambia la dirección de propagación; la emisión añade radiación, especialmente importante en LW. ARTDECO divide la atmósfera en capas, combina sus propiedades con las condiciones de contorno y resuelve el balance angular y espectral mediante el solver seleccionado.

**Para 10 años.** Piensa en una linterna que apunta a través de una habitación con humo. Parte de la luz sigue recta, parte choca con el humo y cambia de dirección y parte desaparece porque algo la absorbe. Además, si los objetos están calientes, también pueden emitir su propia energía. El programa divide el cielo en pisos y calcula qué le pasa a la luz en cada piso.

## 4. Extinción y profundidad óptica

**Párrafo técnico.** El coeficiente de extinción \(\beta_e\), expresado aquí en m⁻¹, indica la atenuación por unidad de distancia. La profundidad óptica de una capa es \(\tau=\int\beta_e\,\mathrm{d}z\); en una capa homogénea se aproxima mediante \(\tau\approx\beta_e\Delta z\). La AOD es la profundidad óptica debida al aerosol y la COD es la correspondiente a la nube. Son magnitudes adimensionales: no miden una distancia, sino cuánto dificulta el medio la transmisión de radiación.

**Para 10 años.** Imagina varios cristales transparentes puestos uno detrás de otro. Un cristal casi limpio deja pasar mucha luz; uno muy sucio deja pasar menos. La profundidad óptica es como un número que dice lo difícil que resulta atravesar todos esos cristales. Cuanto mayor es el número, más obstáculos encuentra la luz.

## 5. SSA y factor de asimetría

**Párrafo técnico.** El albedo de dispersión simple, o SSA, es la fracción de la extinción asociada a dispersión: \(\omega_0=\beta_s/(\beta_s+\beta_a)\). Debe permanecer entre cero y uno. El factor de asimetría \(g=\langle\cos\theta\rangle\) describe la preferencia angular media y debe estar estrictamente entre −1 y 1. Un valor cero significa que no hay preferencia media hacia delante o atrás, pero no demuestra que la función de fase sea simétrica o isotrópica. `particles_artdeco.py`, `prop_rad_aer_artdeco.py` y `prop_rad_cirrus_artdeco.py` validan estos intervalos antes de entregar propiedades al motor.

**Para 10 años.** Cuando una partícula encuentra luz puede hacer dos cosas principales: tragársela o desviarla. El SSA dice qué parte desvía. El número `g` resume si, en promedio, la manda más hacia delante o hacia atrás. Si vale cero, ambas preferencias se compensan, pero eso no significa que cada rayo salga obligatoriamente hacia los lados. El programa comprueba que esos números estén dentro de límites posibles.

## 6. Los tipos de escena

**Párrafo técnico.** La interfaz combina dos selectores de partículas. `CLD` activa nube; `AER` activa aerosol; `GAC` activa ambos junto a los gases atmosféricos; y `GAS`, técnicamente disponible, no activa partículas. El conjunto principal del proyecto estudia CLD, AER y GAC. Cada escena se genera de forma independiente para evitar que una tabla óptica de un componente se reutilice por error como si perteneciera a otro. El script Docker aún no monta una carpeta persistente `INPUTS/GAS`, de modo que ese cuarto modo necesita completar su integración operativa.

**Para 10 años.** El programa deja preparar cuatro cielos: uno con nube, uno con pequeñas partículas de polvo, uno con las dos cosas y uno con aire sin esas partículas. Es como elegir los objetos que quieres poner en una maqueta. Cada objeto conserva su propia ficha para no confundir, por ejemplo, una nube con polvo.

## 7. Onda corta y onda larga

**Párrafo técnico.** La aplicación distingue SW y LW. SW se configura entre 0,350 y 0,408 µm y utiliza `gamesw_1`; LW se configura entre 4 y 50 µm y utiliza `gamelw_1`. Son cálculos independientes con recursos y carpetas distintos. La banda SW actual es estrecha y no representa todo el espectro solar. En LW cobra especial importancia la emisión térmica, aunque la opción `Thermal_only` permanece desactivada y se conserva también la radiación incidente configurada.

**Para 10 años.** No toda la luz es igual. Una parte se parece más a la luz que llega del Sol y otra está relacionada con el calor que emiten la Tierra y el aire. El programa las estudia en dos experimentos separados, como usar dos gafas diferentes. Sus gafas de luz solar solo miran una franja pequeña, no todos los colores del Sol.

## 8. Dónde y cuándo se simula

**Párrafo técnico.** La GUI fija la localización en Barcelona, latitud 41,38° y longitud 2,11°, y combina el día seleccionado con las 12:00 UTC. La fecha se representa mediante `YYYYMMDDHH`; por ejemplo, `2025011612` es el 16 de enero de 2025 a las 12 UTC. La hora se trata como UTC y no se convierte automáticamente a la hora local del equipo, lo que evita ambigüedades entre datos científicos de distintas fuentes.

**Para 10 años.** Antes de hacer cuentas hay que decir dónde está nuestro cielo y qué momento queremos estudiar. El programa usa Barcelona y siempre coloca el reloj a las doce de una hora internacional llamada UTC. Es parecido a que todos los científicos del mundo usen el mismo reloj para no confundirse por los cambios de hora de cada país.

## 9. La estructura de carpetas

**Párrafo técnico.** Cada configuración se guarda en `INPUTS/<ESCENA>/<BANDA>/<BANDA>_FECHA/config`. La ruta codifica escenario, dominio espectral y fecha, lo que reduce colisiones y hace posible ejecutar lotes. Por ejemplo, `INPUTS/GAC/SW/SW_2025011612/config` contiene la receta de la escena combinada SW. Las salidas usan una estructura paralela bajo `OUTPUTS` y mantienen además un historial en `runs`.

**Para 10 años.** El programa ordena sus trabajos como si fueran carpetas escolares: primero pone el tipo de cielo, después el tipo de luz y por último la fecha. Así no mete los deberes del martes dentro de la carpeta del miércoles. También guarda copias de los intentos anteriores para que un cálculo nuevo no borre la historia.

## 10. La interfaz gráfica

**Párrafo técnico.** [`Main_inputs_ARTDECO.py`](../APP/Main_inputs_ARTDECO.py) construye una GUI Tkinter con selectores CLD, AER, SW y LW, un calendario, estado de disponibilidad MPLNET, tabla de verificación y botones de ejecución. Las rutas se resuelven a partir de la ubicación del propio archivo, evitando depender del directorio desde el que se inicia el proceso. La función `show_selections()` coordina la preparación, mientras que `run_artdeco_simulation()` ejecuta una banda y abre los logs archivados.

**Para 10 años.** La ventana es el panel de mandos. Tiene casillas para elegir qué hay en el cielo, un calendario para elegir el día y una tabla que indica si falta algún ingrediente. Cuando todo está listo aparecen botones para poner en marcha la máquina. Si algo falla, muestra el cuaderno de notas donde el programa escribió lo ocurrido.

## 11. Por qué la consulta MPLNET va en otro hilo

**Párrafo técnico.** La consulta de disponibilidad se ejecuta en un `threading.Thread` de tipo daemon. El resultado se deposita en una `queue.Queue`, y el bucle principal lo recupera periódicamente mediante `root.after()`. Tkinter no es seguro para actualizaciones arbitrarias desde hilos secundarios; por ello, el worker se limita a la operación de red y la modificación de widgets ocurre en el hilo de la interfaz. Solo esa consulta inicial está desacoplada: la preparación completa y el solver se ejecutan de forma síncrona en los callbacks y pueden congelar temporalmente la ventana.

**Para 10 años.** Consultar Internet puede tardar. El programa manda a un ayudante a buscar esa información y este deja la respuesta en un buzón para la ventana. Sin embargo, al preparar toda la receta o encender la máquina grande, la ventana todavía puede quedarse quieta un rato: esas tareas aún no tienen su propio ayudante.

## 12. Qué aporta MPLNET

**Párrafo técnico.** MPLNET proporciona perfiles de extinción de aerosol en función de altura y tiempo. El proyecto consulta el producto V3/L1/AER de Barcelona y la variable `extinction`. La disponibilidad predeterminada cubre una ventana móvil de cinco años de calendario. Un día señalado en la página no basta: el código confirma que el archivo público existe y, al descargarlo, comprueba firma, variables, estación y fechas CF.

**Para 10 años.** MPLNET usa un instrumento con láser que mira el aire y ayuda a saber a qué alturas hay partículas. El calendario de su web es como el catálogo de una biblioteca: que aparezca la portada no garantiza que el libro pueda abrirse. Por eso el programa comprueba que el archivo existe de verdad y que sus páginas hablan del día y lugar correctos.

## 13. Cómo se valida un archivo MPLNET

**Párrafo técnico.** [`mplnet.py`](../APP/mplnet.py) reconoce firmas HDF5 y NetCDF clásico, exige las variables solicitadas y valida unidades temporales CF. La estación debe acreditarse mediante el atributo `site` o un nombre canónico sin contradicciones. En archivos ZIP se impiden rutas absolutas, `..`, enlaces simbólicos, duplicados y tamaños superiores al límite. Los datos se escriben primero en temporales y solo se mueven al destino tras superar los controles.

**Para 10 años.** Antes de aceptar un paquete, el programa mira que sea realmente el tipo de paquete prometido, que tenga las etiquetas correctas y que venga de Barcelona. Si es una caja con varios archivos, revisa que ninguno intente esconderse fuera de su carpeta o hacerse pasar por otra cosa. Solo después coloca los datos en el cajón definitivo.

## 14. Qué aporta AERONET

**Párrafo técnico.** AERONET aporta propiedades integradas y espectrales derivadas de inversiones fotométricas. El módulo busca AOD, SSA, factor de asimetría y albedo superficial en 440, 675, 870 y 1020 nm. En escenas con aerosol selecciona la fila física y temporalmente válida más cercana, con un máximo predeterminado de 24 horas; si los datos locales no sirven, puede consultar la API V3 con producto `ALL`, promedio `AVG=10` y nivel `ALM15`. Para `CLD` o `GAS` SW sin albedo explícito, la superficie aplica otra política: media estacional del mismo año o, como respaldo, el registro histórico válido más próximo, sin ese límite de 24 horas. El lote validado pasa explícitamente una misma inversión local a todos los casos SW. Si el archivo carece de columna de sitio, su pertenencia a Barcelona no puede demostrarse solo con su contenido.

**Para 10 años.** AERONET es otro observador del cielo. Para describir el polvo, el programa exige una foto tomada como máximo a un día de nuestra hora. Si solo necesita saber cómo refleja el suelo en un caso sin polvo, puede construir una referencia de la estación del año o buscar una foto histórica. Son dos reglas distintas, y la etiqueta del lugar también importa para demostrar que la foto es realmente de Barcelona.

## 15. Diferencia entre AOD y albedo de superficie

**Párrafo técnico.** La AOD cuantifica extinción integrada por aerosoles en la columna atmosférica. El albedo superficial cuantifica la fracción de radiación que refleja la superficie. Aunque ambas magnitudes pueden variar con la longitud de onda y ambas procedan de columnas de AERONET, no son intercambiables. El código lee nombres de columna específicos y entrega el albedo a `surface_artdeco.py`, mientras que la AOD normaliza el perfil del aerosol.

**Para 10 años.** La AOD habla del polvo que flota en el aire. El albedo habla de lo brillante que es el suelo. Un cielo con mucho polvo no significa que el suelo sea muy brillante, igual que tener una ventana sucia no dice de qué color es la mesa que hay detrás. El programa guarda esos dos números en cajas distintas.

## 16. Cómo se construye el espectro del aerosol

**Párrafo técnico.** `aeronet_spectrum_artdeco()` interpola AOD en espacio logarítmico respecto a longitud de onda y prolonga los extremos con pendientes de Ångström. SSA y `g` se interpolan linealmente y, con la política predeterminada `nearest`, mantienen el valor del canal más cercano fuera de 0,44–1,02 µm. Los puntos prolongados quedan registrados en los metadatos. La malla final debe incluir exactamente 0,55 µm, referencia utilizada para normalizar opacidades.

**Para 10 años.** AERONET solo da pistas en cuatro colores, pero la máquina necesita algunos colores más. El programa une los puntos con una regla matemática. Para colores fuera de lo medido tiene que hacer una suposición y usa el valor del color más cercano para algunas propiedades. Lo anota para no fingir que esa parte también fue observada.

## 17. Cómo se elige el momento MPLNET

**Párrafo técnico.** `_read_mplnet_extinction()` decodifica el eje temporal y `prop_rad_aer_artdeco()` restringe las muestras al día UTC solicitado. Después localiza el instante más próximo a la hora objetivo y promedia extinciones positivas dentro de ±30 minutos de ese centro. Si no existen datos útiles, el proceso falla. El archivo del día anterior puede descargarse en el mismo paquete, pero no reemplaza el objetivo.

**Para 10 años.** El archivo puede contener muchas fotos del aire tomadas a horas diferentes. El programa busca la más cercana a las doce y mezcla un poquito las medidas de media hora alrededor para que el perfil no dependa de un solo instante. Si solo encuentra datos del día anterior, no hace trampa diciendo que son de hoy.

## 18. El perfil vertical del aerosol

**Párrafo técnico.** MPLNET determina la forma vertical y AERONET fija la cantidad total de referencia a 550 nm. Ese valor no es un canal observado directamente en este flujo: se obtiene por interpolación log-log de los canales AERONET. El código integra la extinción MPLNET por capas para obtener pesos \(w_i\), los normaliza para que sumen uno y calcula \(\tau_i=w_i\tau_{550}\). Por debajo de la primera altura válida mantiene constante la primera extinción positiva. La última fila de la malla es un límite superior sin espesor y debe tener AOD cero.

**Para 10 años.** Imagina una bolsa de canicas y un edificio de muchos pisos. AERONET da cantidades para varios colores; el programa calcula con ellas cuántas canicas corresponderían al color de referencia. MPLNET ayuda a decidir cuántas van en cada piso y el programa las reparte sin perder ninguna. El último número del edificio solo marca el tejado, así que no guarda canicas.

## 19. Altura sobre el mar y altura sobre el suelo

**Párrafo técnico.** Los perfiles MPLNET pueden expresar altitud ASL. Cuando existe `surface_altitude`, el lector la resta para obtener altura AGL, que es la coordenada compatible con las capas del modelo. Si el metadato indica ASL pero no existe altura de la estación, el archivo se rechaza. Esta distinción evita desplazar verticalmente todo el aerosol por la elevación del emplazamiento.

**Para 10 años.** Una montaña puede estar a muchos metros sobre el mar, pero un instrumento situado en su cima llama “cero” al suelo que tiene debajo. Si mezclamos esas dos reglas, pondríamos el polvo demasiado alto o demasiado bajo. El programa resta la altura de la montaña para contar desde el suelo del instrumento.

## 20. La atmósfera observada

**Párrafo técnico.** [`atmosphere_artdeco.py`](../APP/atmosphere_artdeco.py) intenta leer un radiosondeo exacto de las 00 o 12 UTC. Convierte temperatura Celsius a kelvin, valida presión, temperatura y humedad y expresa la altura sobre el suelo. Primero transforma la humedad relativa en H₂O en ppmv; después interpola presión, temperatura y H₂O por vecino más próximo a las mallas de ARTDECO. Los huecos de presión y temperatura se completan con el perfil estándar, mientras que H₂O y O₃ se propagan hacia delante y atrás; sin CAMS se conserva O₃ de referencia.

**Para 10 años.** Un radiosondeo es como un globo con sensores que sube por el cielo y apunta temperatura, presión y humedad a distintas alturas. El programa toma esas medidas y las coloca en los pisos de su edificio imaginario. También calcula cuánta agua en forma de vapor hay en el aire y, si tiene información, cuánto ozono hay.

## 21. La atmósfera estándar

**Párrafo técnico.** Si el sondeo falta, es inválido o no puede descargarse, `use_standard_atmosphere()` configura `Atmospheric_profile = 'afgl_us62'` y `Atmosphere_in_ppmv = False`. El archivo distribuido contiene densidades moleculares en cm⁻³, no concentraciones ppmv. La causa del fallback se añade como comentario a `atmosphere.py` y se archiva. El caso puede ejecutarse, pero deja de representar la meteorología exacta del día.

**Para 10 años.** Si el globo meteorológico no está disponible, el programa usa un dibujo de una atmósfera típica que ya viene en el libro de ARTDECO. El dibujo sirve para hacer el ejercicio, pero no es una fotografía de Barcelona ese día. El programa escribe una nota para que nadie confunda el dibujo con una medida real.

## 22. Unidades de los gases

**Párrafo técnico.** Ppmv significa partes por millón en volumen y representa una fracción molar multiplicada por un millón. Las densidades moleculares en cm⁻³ expresan número de moléculas por volumen. `read_standard_atmosphere()` puede convertir densidades a ppmv para consultas internas dividiendo la densidad del gas por la densidad del aire, pero ARTDECO sigue leyendo el original con el indicador correcto. Confundir ambos formatos alteraría las concentraciones en órdenes de magnitud.

**Para 10 años.** Hay dos maneras distintas de contar un gas: preguntar cuántas moléculas hay dentro de una cajita o preguntar cuántas de cada millón pertenecen a ese gas. Son como contar caramelos por bolsa o decir qué porcentaje son de fresa. El programa mira la etiqueta antes de usar el número para no mezclar esas dos formas de contar.

## 23. El ozono de CAMS

**Párrafo técnico.** Cuando `CAMS_O3.nc` ofrece la fecha y hora necesarias, el programa toma la celda de latitud y longitud más próxima, sin interpolación espacial, lee `go3`, una razón másica, y la convierte a ppmv con la relación entre masa molar media del aire y masa molar del ozono. Las alturas de los niveles CAMS se aproximan usando presiones del perfil estándar y del sondeo. Si no existe coincidencia, el ozono estándar permanece como fallback. El auxiliar `ozone_D1.py` descarga GRIB, pero no transforma automáticamente ese fichero al NetCDF operativo y solicita entrada al importarse, por lo que requiere refactorización para ser una biblioteca segura.

**Para 10 años.** A veces hay un mapa especial que dice cuánto ozono hay. El programa elige el cuadrito del mapa más cercano —no mezcla varios cuadritos— y traduce sus unidades. Si el mapa no tiene la hora necesaria, conserva el dibujo de referencia. Otro pequeño programa puede descargar mapas, pero aún necesita que una persona responda y no los convierte solo al formato de la receta.

## 24. El ángulo del Sol

**Párrafo técnico.** [`geometrics_artdeco.py`](../APP/geometrics_artdeco.py) calcula el SZA a partir del día del año, la latitud, la longitud, una aproximación de declinación solar y la ecuación del tiempo. Usa hora entera, una aproximación anual de 365 días y contiene una rama de medianoche cuyo resultado se sobrescribe; por ello no debe confundirse con una efeméride astronómica de alta precisión. El valor se escribe con tres decimales en `Solar_zenith_angle_list`. En la validación del 16/01/2025 a las 12 UTC se obtuvo 62,284°.

**Para 10 años.** El Sol no está siempre justo encima de nuestra cabeza. A veces está alto y otras veces cerca del horizonte. El ángulo cenital dice cuánto se aleja de estar justo arriba. Cuando el Sol está bajo, su luz atraviesa más aire, como cuando cortas una tarta en diagonal y el recorrido dentro de ella es más largo.

## 25. La superficie en onda corta

**Párrafo técnico.** En SW, [`surface_artdeco.py`](../APP/surface_artdeco.py) crea una superficie lambertiana y una tabla `surfalb_*.dat`. Interpola albedos AERONET y mantiene constante el valor de 1,02 µm para longitudes mayores. Además añade extremos en 0,2 y 4,0 µm con los valores más próximos, porque las longitudes internas de trabajo pueden exceder la banda solicitada. Esta extensión evita fallos de interpolación, pero constituye una hipótesis espectral explícita.

**Para 10 años.** Para saber cuánta luz rebota hay que describir el suelo. El programa lo trata como una superficie que refleja igual en todas direcciones y prepara una lista de cuánto refleja cada color. Si la máquina pide un color un poco fuera de la lista, usa el valor del borde. Así puede seguir calculando, pero debe recordar que ese color no fue medido realmente.

## 26. La superficie en onda larga

**Párrafo técnico.** En LW la superficie es lambertiana y constante. Se toma emisividad de NOAA-20 cuando existe una selección útil y, bajo la hipótesis de superficie opaca y equilibrio local, se calcula el albedo como \(1-\varepsilon\); si no, se usan emisividad 0,9843 y temperatura 301,15 K. En el caso validado CLD-LW, `surface.py` registra temperatura 287,031677 K, emisividad 0,984457 y albedo 0,015543. Sin embargo, `BasicParameters()` entrega al motor el albedo y la temperatura, no `Surface_emissivity`: esta última queda como variable de procedencia y la emisividad efectiva se infiere de la hipótesis anterior.

**Para 10 años.** Los objetos calientes envían energía y no todos lo hacen igual. El programa parte de una medida que dice lo bien que el suelo emitiría calor y supone que, si emite casi todo, refleja muy poco. Después entrega a la gran calculadora el número de reflexión y la temperatura; guarda el número de emisión como pista sobre cómo obtuvo la reflexión.

## 27. La nube del proyecto

**Párrafo técnico.** La nube preparada por `show_selections()` es sintética. Tiene base a 1 km y techo a 2 km. Se muestrean cien alturas entre 0 y 20 km, una temperatura lineal entre 250 y 270 K y una extinción de prueba entre \(10^{-5}\) y \(5\times10^{-5}\,\mathrm{m}^{-1}\). Estos datos alimentan una parametrización de nube de hielo en `prop_rad_cirrus_artdeco.py`; no proceden del MPLNET aerosol ni demuestran que existiera esa nube el día simulado. Una nube de hielo entre 1 y 2 km no representa un cirro típico sin una justificación termodinámica específica, por lo que debe presentarse como prueba sintética.

**Para 10 años.** La nube no es una nube fotografiada ni medida ese día. Es una nube de hielo de juguete que el programa coloca entre uno y dos kilómetros para probar la máquina. Los cirros reales suelen necesitar otra explicación de altura y temperatura, así que esta nube sirve para preguntar «¿qué haría una nube así?», no para afirmar que era un cirro real de Barcelona.

## 28. La parametrización de Baran

**Párrafo técnico.** `prop_rad_cirrus_artdeco.py` usa tablas de coeficientes de dispersión, absorción y asimetría asociadas a longitudes de onda de Baran. Primero invierte una relación a 0,532 µm para estimar IWC a partir de temperatura y extinción. Después evalúa expresiones polinómicas en temperatura y logaritmo del IWC, calcula extinción y SSA e interpola por vecino más próximo a las mallas SW y LW de ARTDECO. La salida final se valida físicamente.

**Para 10 años.** El programa tiene un recetario de cómo se comportan pequeños cristales de hielo según su temperatura y cantidad. Mira las pistas que le damos, calcula cuánto hielo debería haber y consulta el recetario para muchos colores de luz. Si obtiene un número imposible, detiene la preparación en lugar de pasárselo a la máquina grande.

## 29. Cómo se dividen nube y aerosol en capas

**Párrafo técnico.** [`particles_artdeco.py`](../APP/particles_artdeco.py) trata nube y aerosol de forma relacionada, pero no idéntica. Para la nube calcula la intersección geométrica entre cada capa y el intervalo base-techo, multiplica extinción550 por el espesor solapado y obtiene COD550. Para aerosol SW toma la AOD de los intervalos ya preparados; la intersección geométrica reaparece de forma explícita al redistribuir esa AOD desde la malla SW a la LW. Solo genera entradas para capas con opacidad positiva y asigna referencias ópticas por capa.

**Para 10 años.** El cielo del programa es un edificio. Si una nube ocupa solo parte de un piso, el programa cuenta únicamente la parte que entra en ese piso. Si en un piso no hay nube ni polvo, no crea una ficha vacía. Cada piso ocupado recibe su propia ficha para que la máquina sepa exactamente qué hay allí.

## 30. El paso del aerosol de la malla SW a la malla LW

**Párrafo técnico.** Las fronteras verticales SW y LW no tienen por qué coincidir. Para los casos aerosol LW, el código calcula el solapamiento de todos los intervalos, reparte la AOD proporcionalmente y verifica que la suma se conserve con tolerancia estricta. Esta operación traslada cantidad vertical, no propiedades espectrales. Extinción relativa, SSA y `g` en LW deben venir de una tabla científica independiente `opt_aerosol_lw.dat`.

**Para 10 años.** Imagina que primero repartimos agua en vasos pequeños y después queremos pasarla a vasos de tamaños distintos. Hay que calcular cuánto de cada vaso pequeño cae dentro de cada vaso grande, sin perder agua. Eso hace el programa con la cantidad de aerosol. Pero el color y el comportamiento del aerosol en calor necesitan otra receta especial; no se pueden inventar solo cambiando los vasos.

## 31. Por qué faltan AER-LW y GAC-LW

**Párrafo técnico.** Ambos casos requieren `opt_aerosol_lw.dat` con cobertura de la malla LW, referencia positiva a 0,55 µm, cinco columnas H-G, orden espectral y propiedades finitas. El único archivo antiguo localizado coincidía byte a byte con una tabla de nube, por lo que no se aceptó como aerosol. `particles_artdeco.py` lanza `FileNotFoundError` y el lote clasifica el intento como `blocked`. Esta decisión evita generar un resultado científicamente indefendible.

**Para 10 años.** Para estudiar el polvo con las “gafas de calor” falta una ficha correcta. Había una ficha vieja, pero al revisarla resultó ser exactamente la ficha de una nube con otro nombre. El programa prefiere decir “me falta el ingrediente” antes que disfrazar la receta equivocada y ofrecer un resultado que parece serio pero no lo es.

## 32. Los archivos de configuración

**Párrafo técnico.** `main.py` define modo, partículas, atmósfera, solver y salidas; `kdis.py` fija gases, parametrización y dominio espectral; `disort.py` contiene opciones numéricas; `atmosphere.py` selecciona el perfil; `geometrics.py` describe iluminación y observación; `surface.py` fija la condición inferior; y `particles.py` enumera partículas, capas y tablas ópticas. Son módulos Python ejecutables con parámetros y pequeñas funciones: el preflight inspecciona sus literales mediante AST, pero el driver original de ARTDECO los importa y ejecuta. Por ello, una configuración recibida de terceros no debe tratarse como un documento inerte.

**Para 10 años.** La gran receta se reparte en varias tarjetas. Una dice qué máquina usar; otra, qué colores calcular; otra, cómo es el aire; otra, dónde está el Sol; otra, cómo es el suelo; y otra, dónde están las nubes y el polvo. Esas tarjetas también pueden contener pequeñas órdenes para el ordenador, así que solo hay que abrir tarjetas creadas o revisadas por alguien de confianza.

## 33. La configuración principal

**Párrafo técnico.** La plantilla [`main.py`](../APP/INPUTS/templates/main.py) usa modo `kdis`, atmósfera activada, DISORT, dispersión Rayleigh, una componente de Stokes y salida ASCII. `With_particles` se ajusta según la escena. `Prefix_of_input_files` y `Output_directory` deben coincidir exactamente con `<ESCENA>/<BANDA>/<BANDA>_FECHA`; el ejecutor verifica esta igualdad para prevenir cruces entre casos.

**Para 10 años.** La tarjeta principal dice qué herramientas se encienden y en qué carpeta se guardará el trabajo. El programa comprueba que el nombre de la carpeta de entrada y el de salida cuenten la misma historia. Si una dice “nube del martes” y otra “polvo del jueves”, se detiene para que no se mezclen.

## 34. La distribución-k

**Párrafo técnico.** Resolver todas las líneas de absorción molecular sería costoso. La parametrización k-distribution agrupa el comportamiento espectral dentro de bandas y permite calcular absorción de CO₂, O₃ y H₂O con un número manejable de puntos. `main_kdis_disort_artdeco.py` selecciona `gamesw_1` o `gamelw_1` y escribe límites en micrómetros. Las tablas correspondientes residen en la biblioteca de ARTDECO.

**Para 10 años.** El aire absorbe la luz en muchísimos colores muy finos. Contarlos uno por uno sería como leer todos los granos de arena de una playa. La distribución-k los organiza en grupos que se comportan de forma parecida. Así la máquina puede hacer buenas cuentas sin tardar una eternidad.

## 35. Qué hace DISORT

**Párrafo técnico.** DISORT resuelve la ecuación de transferencia radiativa mediante ordenadas discretas. La plantilla utiliza diez streams, criterio de convergencia 0, emisión térmica activa, radiancias desactivadas y flujos activados. `Stokes_components = 1` implica tratamiento escalar. Aumentar streams puede modificar precisión y coste, por lo que diez es una configuración del experimento, no una garantía universal de convergencia.

**Para 10 años.** La luz puede viajar en infinitas direcciones, algo imposible de contar una por una. DISORT elige diez caminos representativos y calcula cómo pasa la energía por ellos. Usar más caminos podría dar más detalle, pero también exigir más tiempo. En este proyecto nos interesan cantidades totales que suben y bajan, no una imagen desde cada dirección.

## 36. Python y Fortran

**Párrafo técnico.** Python gestiona I/O, red, análisis tabular, NetCDF, interpolaciones, plantillas, interfaz y procesos. [`Artdeco.py`](../APP/ARTDECO-1.2.0/Artdeco.py) adapta la configuración al formato interno. El binario [`src/artdeco`](../APP/ARTDECO-1.2.0/src/artdeco) ejecuta los cálculos principales con módulos Fortran. Esta división aprovecha la flexibilidad de Python y el rendimiento y legado científico de Fortran.

**Para 10 años.** Python es como la persona que prepara la mesa: busca ingredientes, pesa cantidades, escribe etiquetas y llama al cocinero. Fortran es el cocinero experto que hace las cuentas difíciles muy rápido. Los dos son necesarios, pero realizan trabajos diferentes.

## 37. El driver original de ARTDECO

**Párrafo técnico.** `ARTDECO-1.2.0/Artdeco.py` copia la configuración seleccionada a `input`, instancia `ArtdecoConfig`, comprueba errores, escribe los ficheros que consume el ejecutable y llama a `src/artdeco`. El motor genera primero en `ARTDECO-1.2.0/out`; después el driver convierte formatos cuando corresponde, antepone `ARTDECO_` a los resultados, y la aplicación valida y copia los artefactos persistentes. El subproceso `python Artdeco.py execute <config_dir>` requiere el contenedor o un Linux compatible porque el binario distribuido y los enlaces son de ese entorno.

**Para 10 años.** Hay un encargado entre la receta humana y la máquina de cálculo. Toma las tarjetas que escribimos, comprueba que tengan las partes que ARTDECO espera y las traduce al formato del cocinero. Cuando termina, pone nombres claros a los resultados y guarda una copia de la receta.

## 38. El preflight del ejecutor

**Párrafo técnico.** [`execute_ARTDECO.py`](../APP/execute_ARTDECO.py) realiza verificaciones antes de lanzar el motor. Valida `dates_ARTDECO.txt`, la carpeta del caso, los nombres internos, disponibilidad MPLNET, atmósfera, superficie y óptica de cada partícula. Lee asignaciones literales mediante AST para no ejecutar código durante esta fase. También limpia entradas y salidas temporales del mismo caso.

**Para 10 años.** Antes de despegar, un avión tiene una lista de comprobaciones: combustible, puertas, ruedas y ruta. El ejecutor hace algo parecido. Mira que la fecha esté bien escrita, que las carpetas coincidan y que no falte ninguna ficha. Si algo importante no está, no enciende el motor.

## 39. El problema del bytecode antiguo

**Párrafo técnico.** Python puede reutilizar archivos `.pyc` si considera que el fuente no ha cambiado. Al copiar configuraciones de casos diferentes con igual tamaño y marcas temporales próximas, el driver original podía importar bytecode de otro caso. `clean_config_cache()` identifica todos los módulos de configuración y elimina sus cachés, preservando los módulos del motor que están en otro directorio. Las pruebas automatizadas reproducen y cubren este riesgo.

**Para 10 años.** A veces el ordenador guarda una versión rápida de una tarjeta para no volver a leerla. El problema es que podría sacar una tarjeta vieja que se parece mucho a la nueva. Antes de cada viaje, el programa tira a la papelera esas copias rápidas de recetas anteriores para obligarse a leer la receta correcta.

## 40. Por qué un código de salida cero no basta

**Párrafo técnico.** En Fortran, una instrucción `STOP` puede terminar con código de proceso cero aunque el cálculo haya abortado por un problema interno. Por ello, `run_artdeco_for_case()` inspecciona el log, busca errores, exige `Exit ARTDECO OK` cuando el modo verboso está activo y valida las tablas requeridas. La aplicación no equipara “el proceso se cerró” con “el experimento terminó correctamente”.

**Para 10 años.** Imagina que una máquina se apaga y enciende una luz verde aunque dentro se haya atascado una pieza. Mirar solo la luz sería peligroso. El programa abre el cuaderno de la máquina, busca la frase que confirma que terminó bien y revisa que realmente haya dejado todos los resultados.

## 41. Cómo se comprueban los números

**Párrafo técnico.** `validate_ascii_output()` admite exponentes `E` y `D`, así como el formato Fortran que omite la letra del exponente. Ignora comentarios y etiquetas no numéricas, cuenta filas con el mínimo de columnas esperado y rechaza `NaN`, infinitos y campos de asteriscos que representan desbordamiento. `validate_case_outputs()` decide qué tablas son obligatorias según modo, solver, filtros y opciones de radiancia.

**Para 10 años.** Los resultados pueden escribir números de varias maneras, y el inspector sabe leerlas. Pero si encuentra “no es un número”, infinito o una fila llena de estrellas porque el número era demasiado grande, lo marca como error. También comprueba que una tabla no sea solo una portada bonita sin ninguna fila de datos.

## 42. Qué resultados produce un caso normal

**Párrafo técnico.** En modo k-distribution, con DISORT, sin filtros y sin radiancias, se exigen cinco tablas: radiación incidente, flujo por bandas k, flujo integrado, tasa de calentamiento y tasa neta de calentamiento radiativo. Los encabezados contienen altitud, presión, ángulo solar y unidades. No debe compararse una columna SW con una LW sin considerar que integran intervalos espectrales y fuentes diferentes.

**Para 10 años.** Al final aparecen cinco cuadernos: uno dice qué energía llega, otro separa los grupos de colores, otro suma, y dos explican cómo cambia el calentamiento entre pisos del cielo. Aunque dos cuadernos tengan una columna llamada “flujo”, no siempre cuentan exactamente el mismo tipo de luz.

## 43. Diferencia entre flujo y radiancia

**Párrafo técnico.** La radiancia conserva una dirección específica y se expresa por unidad de ángulo sólido; el flujo integra radiancia sobre un hemisferio ponderando la proyección. La configuración actual establece `Compute_radiance = False`, por lo que no genera imágenes angulares ni radiancias ascendentes/descendentes. Los ángulos de visión permanecen en la plantilla, pero no intervienen en tablas de radiancia mientras la opción esté desactivada.

**Para 10 años.** La radiancia sería preguntar cuánta luz llega exactamente desde una dirección, como mirar por un tubo. El flujo sería contar toda la luz que atraviesa una ventana desde muchas direcciones. Este proyecto está usando la segunda pregunta, así que suma energía que sube o baja en vez de dibujar cómo se ve desde cada ángulo.

## 44. Cómo se guardan los intentos

**Párrafo técnico.** `move_outputs()` copia la salida más reciente a una ruta estable y crea además un archivo histórico con un identificador UTC de microsegundos. Conserva configuración, recursos locales, referencias compartidas relevantes y `runner.log`. `logfile.txt` solo se copia si el motor llegó a crearlo y es reciente; por eso un fallo de preflight puede dejar únicamente el log del ejecutor. No se garantiza el archivado de cada tabla interna compartida del motor, de modo que un manifiesto exhaustivo mejoraría la reproducción a largo plazo.

**Para 10 años.** Cada vez que se hace un experimento, el programa guarda una caja con la receta, los resultados y el diario de lo sucedido. Si el experimento falla antes de empezar, la caja sigue guardando la nota del motivo. Así nadie confunde el intento de hoy con el de ayer ni pierde las pistas de un error.

## 45. Reproducibilidad y hashes

**Párrafo técnico.** [`run_available_cases.py`](../scripts/run_available_cases.py) registra inventarios y hashes SHA-256 de entradas, configuraciones y resultados. Un hash resume exactamente los bytes de un archivo; si cambia un solo byte, el valor esperado cambia con probabilidad práctica muy alta. Esto permite verificar que dos ejecuciones usaron el mismo archivo, aunque no demuestra por sí solo que ese archivo sea científicamente correcto.

**Para 10 años.** Un hash es como una huella digital muy precisa de un archivo. Si alguien cambia incluso una letra, la huella ya no coincide. Sirve para comprobar que dos personas están usando exactamente la misma receta. Pero una huella idéntica no dice si la receta es buena; solo dice que es la misma.

## 46. La ejecución con Docker

**Párrafo técnico.** El contenedor parte de Python 3.12, instala Tk/Xauth y `libgfortran5`, copia la aplicación y ejecuta la GUI. `docker_build.sh` comparte X11, monta carpetas persistentes para GAC, AER, CLD y salidas —no para GAS— y añade al usuario anfitrión al grupo `docker`, que da acceso de gran alcance al daemon. No monta el socket Docker dentro del contenedor. Esta solución está orientada a Linux/WSL, usa `sudo`, y el Dockerfile debería reordenar la creación y selección del usuario para asegurar una construcción limpia y portable.

**Para 10 años.** Docker mete el programa y sus herramientas dentro de una caja que puede llevarse a otro ordenador. La caja deja algunas ventanas abiertas para mostrar la interfaz y guardar resultados fuera. Es útil, pero hay que construirla con cuidado: darle solo las llaves necesarias y crear primero al usuario antes de decir que la caja trabaje como ese usuario.

## 47. Las dependencias Python

**Párrafo técnico.** NumPy representa matrices; Pandas analiza tablas; SciPy interpola; SymPy formula expresiones de la nube; netCDF4 lee datos científicos; Requests gestiona HTTP; Pillow y Tkinter sostienen la GUI; tkcalendar implementa el calendario; y cdsapi pertenece al auxiliar CAMS. La mayoría de entradas de `requirements.txt` fijan versión exacta, pero `requests` usa `>=2.31,<3`, `tk` no fija versión y `netCDF4` aparece duplicado. También se mezclan dependencias de cálculo, GUI y herramientas auxiliares.

**Para 10 años.** El programa no fabrica todas sus herramientas. Usa una calculadora de matrices, una herramienta para tablas, otra para mapas científicos y piezas para dibujar ventanas. La lista de dependencias es el inventario de esa caja de herramientas. Conviene ordenarla para no pedir dos veces la misma pieza ni llevar herramientas que un trabajo sencillo no necesita.

## 48. El lote de seis casos

**Párrafo técnico.** El script de validación recorre `CLD`, `AER` y `GAC`, y para cada escena prepara SW y LW por separado. Usa archivos MPLNET y AERONET locales explícitos, desactiva el replay histórico, evita las rutas normales de descarga, fuerza la atmósfera estándar y conserva la nube sintética de la GUI. Eso no deshabilita por sí solo la conectividad; el bloqueo efectivo se obtiene al lanzar el contenedor con `--network none`, como documenta la validación. Cada entrada del informe pasa por estados `preparing`, `prepared`, `running`, `success`, `blocked`, `preparation_failed` o `execution_failed`.

**Para 10 años.** Hay un ayudante automático que prueba seis combinaciones: tres tipos de cielo por dos tipos de luz. Usa los mismos archivos guardados para que Internet no cambie el experimento a mitad de camino. En su informe diferencia “todo salió bien”, “falta un ingrediente” y “algo se rompió”, en vez de llamar error a todo por igual.

## 49. Resultado de la validación del 16 de enero de 2025

**Párrafo técnico.** La evidencia de [`validation/20261009`](../validation/20261009) muestra éxito computacional para CLD-SW, CLD-LW, AER-SW y GAC-SW. Cada uno produjo cinco tablas finitas y confirmó `Exit ARTDECO OK`, totalizando veinte archivos. AER-LW y GAC-LW quedaron bloqueados por la óptica ausente. La AOD550 interpolada de AERONET se conservó en AER/GAC SW con una diferencia de aproximadamente \(2,6\times10^{-11}\), atribuible al redondeo de las tablas.

**Para 10 años.** Se probaron seis recetas con datos del 16 de enero de 2025. Cuatro cocinaron sus cinco cuadernos de resultados correctamente. Dos no empezaron porque faltaba la ficha correcta del aerosol para calor. En los casos con aerosol, la cantidad total se conservó casi exactamente; la diferencia era tan pequeña que procede de escribir los números con un número limitado de decimales.

## 50. Las advertencias de DISORT

**Párrafo técnico.** Los logs reales contienen advertencias sobre pasos verticales grandes de temperatura. Además, la malla atmosférica estándar agrupa el aerosol por debajo de 1 km en el intervalo 0–1 km. Estas condiciones no invalidan automáticamente el cálculo, pero indican pérdida de resolución y posible sensibilidad numérica. Deben figurar en cualquier interpretación o comparación cuantitativa.

**Para 10 años.** La máquina terminó, pero dejó avisos: algunos pisos del edificio cambian de temperatura demasiado de golpe y varios detalles cercanos al suelo se juntan en un solo piso grande. Es como un dibujo hecho con cuadrados muy grandes: se reconoce la forma, pero se pierden detalles pequeños.

## 51. Las pruebas automatizadas

**Párrafo técnico.** Los dos módulos de pruebas presentes suman 40 casos `unittest`, todos reejecutados correctamente durante la revisión de esta memoria el 23/10/2026 mediante `python -m unittest discover -s tests -v` desde la raíz y con las dependencias instaladas. Verifican contratos de MPLNET local, fechas, estación, firma, variables y tiempos; y cubren limpieza de caché, formatos de salida, archivos obligatorios, radiancias opcionales, `NaN`, infinitos, desbordamientos y fallos del driver. La cobertura es profunda en esas fronteras, pero faltan suites unitarias equivalentes para cada generador científico.

**Para 10 años.** Las pruebas son pequeños exámenes que el programa se hace a sí mismo. Algunas le dan un archivo falso o una fecha equivocada para comprobar que diga “no”. Otras le enseñan resultados rotos para ver si los descubre. Ha aprobado cuarenta exámenes de las partes más delicadas, aunque todavía convendría escribir exámenes para todas las demás asignaturas.

## 52. Medición, interpolación y supuesto

**Párrafo técnico.** Una interpretación rigurosa debe etiquetar cada valor. Son observados los canales y tiempos válidos de AERONET/MPLNET y, cuando existe, el sondeo o NOAA. Son transformaciones la conversión de unidades, interpolación y normalización de AOD. Son supuestos el valor constante bajo el primer bin lidar, la prolongación espectral, la nube sintética, el fallback atmosférico, la aproximación lambertiana y los valores superficiales por defecto. Mezclar estas categorías ocultaría la incertidumbre del caso.

**Para 10 años.** En un trabajo científico hay que distinguir tres cosas: lo que alguien midió, lo que calculamos entre dos medidas y lo que tuvimos que imaginar para completar el dibujo. Es como un mapa: unas calles las recorrimos, otras las unimos siguiendo una regla y otras las dibujamos como hipótesis. Todas pueden ser útiles, pero deben llevar etiquetas diferentes.

## 53. La importancia de las unidades

**Párrafo técnico.** El flujo usa típicamente W m⁻²; la tasa neta de calentamiento registrada usa W m⁻² m⁻¹; la extinción usa m⁻¹; alturas pueden llegar en m, km, ASL o AGL; longitudes de onda se expresan en µm; presión en mb/hPa; temperatura en K; gases en ppmv o densidad; y tiempos en UTC con unidades CF. Los módulos convierten y validan estas magnitudes porque una unidad incorrecta puede producir resultados finitos pero físicamente erróneos.

**Para 10 años.** Decir solo “mide diez” no sirve: podrían ser diez metros, diez segundos o diez grados. El proyecto recibe números escritos con reglas diferentes y los traduce antes de mezclarlos. Un error de mil metros frente a un kilómetro no siempre rompe la calculadora, pero puede colocar una nube en un lugar absurdo.

## 54. Seguridad de credenciales

**Párrafo técnico.** `radiosoun.py` contiene actualmente credenciales incrustadas para un servicio remoto. Es una vulnerabilidad porque cualquier persona con acceso al código o a su historial podría obtenerlas. Deben revocarse o rotarse, eliminarse del código y cargarse desde variables de entorno o un gestor de secretos. Limpiar solo el último archivo no basta si el secreto ya fue versionado.

**Para 10 años.** Una contraseña nunca debería escribirse en un libro que muchas personas pueden copiar. Aunque borremos la contraseña de la última página, podría seguir apareciendo en una edición anterior. Hay que cambiar esa llave y guardarla en una caja segura que el programa pueda abrir cuando la necesite.

## 55. Seguridad al leer archivos externos

**Párrafo técnico.** El flujo MPLNET aplica validación de contenido, límites de tamaño y extracción segura. Sin embargo, ARTDECO importa configuraciones Python, por lo que solo deberían ejecutarse configuraciones generadas o revisadas y nunca módulos recibidos de una fuente no confiable. En Docker hay dos permisos distintos: el script comparte X11/Xauthority con el contenedor y añade al usuario anfitrión al grupo `docker`; no introduce el socket del daemon en el contenedor. Ambos merecen una política de mínimo privilegio.

**Para 10 años.** Un archivo de Internet puede venir con una etiqueta falsa o intentar salir de su cajón. El programa revisa muchas de esas trampas. Pero una receta Python también puede contener instrucciones, así que no debemos aceptar recetas de desconocidos. Y una caja Docker no necesita todas las llaves de la casa: solo las que use de verdad.

## 56. Qué significa que una ejecución sea reproducible

**Párrafo técnico.** Reproducibilidad significa poder reconstruir el cálculo con el mismo código, entradas, configuración, motor y entorno. El proyecto conserva gran parte de esa evidencia, incluidos hashes y copias de referencia. Aun así, una reproducción a largo plazo requiere registrar el commit, el digest de imagen, la versión o hash del binario, dependencias, compilador y todas las fuentes de datos. Una consulta de red sin copia local no es completamente reproducible.

**Para 10 años.** Un experimento es reproducible si otra persona puede seguir la misma receta con los mismos ingredientes y obtener el mismo pastel. No basta con decir “usé harina”: hay que decir cuál, cuánto, qué horno y cuánto tiempo. El proyecto ya guarda muchas de esas pistas, pero todavía puede anotar mejor la versión exacta de su caja y de su cocinero.

## 57. Qué significa validar científicamente

**Párrafo técnico.** Las comprobaciones actuales validan contratos, integridad y coherencia interna. Para validar científicamente sería necesario comparar flujos o radiancias simulados con medidas independientes, cuantificar sesgos, incertidumbres y sensibilidad, y evaluar la representatividad temporal y espacial de AERONET, MPLNET y perfiles atmosféricos. También habría que estudiar convergencia con número de streams y resolución vertical.

**Para 10 años.** Que una calculadora no se equivoque al sumar no demuestra que los números iniciales describan bien el mundo. Para saber si nuestro cielo virtual es realista habría que compararlo con aparatos que midan la luz de verdad. También probaríamos qué ocurre al usar más pisos o más direcciones y cuánto cambia la respuesta.

## 58. Limitaciones principales

**Párrafo técnico.** Las principales limitaciones son la nube de hielo sintética a una altura poco representativa de cirro, el frecuente uso de atmósfera estándar, la banda SW estrecha, las prolongaciones espectrales, la aproximación constante bajo el primer bin MPLNET, la superficie lambertiana, la selección CAMS por celda más próxima, la geometría solar aproximada, la ausencia de aerosol LW validado, las advertencias térmicas de la malla y la falta de comparación radiométrica externa. Estas limitaciones no inutilizan el proyecto, pero delimitan las afirmaciones que pueden derivarse de él.

**Para 10 años.** Nuestro cielo virtual es útil, pero no sabe todo. La nube es inventada para el experimento, a veces el aire es un modelo típico, faltan datos de polvo para el calor y algunos detalles se rellenan con reglas sencillas. Por eso podemos decir “la simulación hizo esto con estas reglas”, pero no “el cielo real fue exactamente así”.

## 59. Cómo ejecutar un caso desde la interfaz

**Párrafo técnico.** Dentro del contenedor o de un Linux compatible se inicia la GUI, se seleccionan CLD/AER y SW/LW, se espera a que termine la consulta MPLNET cuando hay aerosol, se elige una fecha confirmada y se pulsa **Preparar inputs**. La tabla debe mostrar cero errores críticos. Después se ejecuta cada banda con su botón. El programa escribe `dates_ARTDECO.txt`, define `ARTDECO_SPECS` y muestra los logs archivados. La preparación y la ejecución pueden dejar la GUI temporalmente sin respuesta porque siguen siendo síncronas.

**Para 10 años.** Primero abrimos el panel. Elegimos si queremos nube, polvo y qué tipo de luz. Si usamos polvo, esperamos a que el calendario marque los días con datos. Pulsamos el botón que prepara la receta y miramos que ninguna fila esté roja. Después pulsamos el botón verde o azul para hacer las cuentas y leemos el diario que aparece.

## 60. Cómo ejecutar el caso reproducible

**Párrafo técnico.** Dentro del contenedor o de un Linux compatible, el lote se lanza desde la raíz con `python3 scripts/run_available_cases.py --date 2025011612 --mplnet <archivo.nc4> --aeronet <inversión.all>`. El ejecutable Fortran distribuido no es nativo de Windows. El script requiere rutas explícitas y produce un informe en `APP/OUTPUTS/validation`. Su código de salida solo es cero si las seis combinaciones tienen éxito, de modo que en el estado actual devuelve uno por los dos bloqueos LW esperados. El informe individual sigue siendo la fuente correcta para distinguir bloqueo de fallo.

**Para 10 años.** También podemos pedir a un robot que pruebe las seis recetas seguidas usando dos archivos que ya guardamos. Al final deja una tabla diciendo qué ocurrió en cada una. Su señal final será de “no todo completo” mientras falten dos ingredientes, aunque las otras cuatro recetas hayan salido bien.

## 61. Cómo leer un resultado

**Párrafo técnico.** Antes de interpretar una tabla hay que revisar `runner.log`, `logfile.txt`, `config/atmosphere.py`, `config/particles.py`, `surface.py` y el encabezado del resultado. Se debe confirmar banda, unidades, ángulo solar, perfil atmosférico y procedencia. El flujo neto requiere una convención de signos explícita y no debe inferirse sin leer las columnas. Las tasas por capa deben relacionarse con los límites verticales indicados.

**Para 10 años.** No empieces mirando solo el último número. Primero lee la etiqueta del experimento: qué luz, qué aire, qué nube y qué suelo usó. Después mira las unidades y los nombres de las columnas. Es como leer un marcador: “3” puede ser tres goles, tres puntos o tres minutos; la etiqueta explica qué significa.

## 62. Qué archivo mirar cuando falla

**Párrafo técnico.** Si existe `runner.log`, contiene errores del preflight o del driver. `logfile.txt` existe cuando ARTDECO llegó a generar su log y documenta advertencias o fallos internos. La ausencia de `logfile.txt` junto a un `runner.log` suele indicar que el cálculo se detuvo antes del motor. La configuración archivada permite localizar una referencia ausente o un valor incoherente.

**Para 10 años.** Hay dos diarios. El primero cuenta si faltó un ingrediente antes de encender la máquina. El segundo cuenta lo que pasó dentro de la máquina. Si solo existe el primer diario, probablemente el viaje no llegó a empezar. La receta guardada ayuda a encontrar la tarjeta que faltaba o estaba mal escrita.

## 63. Qué mejoraría primero

**Párrafo técnico.** Las prioridades recomendadas son rotar y externalizar credenciales, incorporar una óptica aerosol LW con procedencia científica, corregir y reconstruir Docker desde cero, unificar GUI y lote mediante una configuración tipada, reemplazar índices de plantilla por generación estructurada y ampliar pruebas. En el plano científico, deben añadirse comparación con observaciones, análisis de sensibilidad y cuantificación de incertidumbres.

**Para 10 años.** Primero cambiaría la llave secreta que quedó escrita, conseguiría la ficha verdadera del aerosol para calor y reconstruiría la caja Docker siguiendo un orden limpio. Después haría una sola receta común para la ventana y el robot, escribiría más exámenes automáticos y compararía el cielo virtual con medidas reales.

## 64. Conclusión

**Párrafo técnico.** El proyecto ofrece una integración sólida entre observaciones, generación de entradas y un motor radiativo legado. Sus mejores decisiones son la trazabilidad temporal, la conservación de AOD, la separación de recursos por componente, la validación posterior al solver y el bloqueo explícito de casos sin base científica. Se han ejecutado correctamente cuatro casos con el motor ARTDECO real bajo las hipótesis documentadas, aunque la nube es sintética y la atmósfera usada en la validación es estándar; el sistema define con precisión qué falta para completar los dos casos restantes. Su madurez futura depende de resolver seguridad, empaquetado, cobertura y validación física.

**Para 10 años.** Este proyecto es una máquina bien organizada para construir un cielo de números y seguir el viaje de la luz. Sabe guardar sus recetas, revisar sus respuestas y decir “no puedo” cuando falta algo importante. Ya completa cuatro de seis pruebas y explica por qué no hace las otras dos. Con una ficha nueva, más comprobaciones y comparaciones con el cielo real, podrá convertirse en una herramienta todavía más fiable.

---

## Mapa rápido del código

| Archivo | Explicación técnica breve | Imagen mental sencilla |
| --- | --- | --- |
| [`Main_inputs_ARTDECO.py`](../APP/Main_inputs_ARTDECO.py) | GUI y orquestador de preparación | Panel de mandos |
| [`mplnet.py`](../APP/mplnet.py) | Catálogo, descarga y validación de perfiles | Bibliotecario e inspector de paquetes |
| [`prop_rad_aer_artdeco.py`](../APP/prop_rad_aer_artdeco.py) | Espectro y perfil vertical de aerosol | Reparte canicas entre pisos |
| [`prop_rad_cirrus_artdeco.py`](../APP/prop_rad_cirrus_artdeco.py) | Óptica de nube mediante Baran | Recetario de cristales de hielo |
| [`atmosphere_artdeco.py`](../APP/atmosphere_artdeco.py) | Sondeo o atmósfera estándar | Globo meteorológico o dibujo de referencia |
| [`geometrics_artdeco.py`](../APP/geometrics_artdeco.py) | Posición angular del Sol | Regla para saber lo inclinado que llega el Sol |
| [`surface_artdeco.py`](../APP/surface_artdeco.py) | Reflexión, emisión y temperatura del suelo | Ficha de brillo y calor del suelo |
| [`particles_artdeco.py`](../APP/particles_artdeco.py) | Convierte propiedades en capas ARTDECO | Organiza cada ingrediente por piso |
| [`main_kdis_disort_artdeco.py`](../APP/main_kdis_disort_artdeco.py) | Escribe configuración general y espectral | Prepara las tarjetas de la receta |
| [`execute_ARTDECO.py`](../APP/execute_ARTDECO.py) | Preflight, ejecución, validación y archivo | Piloto, inspector y archivero |
| [`Artdeco.py`](../APP/ARTDECO-1.2.0/Artdeco.py) | Driver del motor distribuido | Traductor para el cocinero |
| [`run_available_cases.py`](../scripts/run_available_cases.py) | Lote reproducible y reporte JSON | Robot que prueba seis recetas |

## Mini glosario en dos niveles

| Concepto | Definición técnica | Definición sencilla |
| --- | --- | --- |
| AOD | Integral vertical de extinción por aerosol | Cuánto dificulta el polvo el paso de la luz |
| COD | Integral vertical de extinción por nube | Cuánto dificulta la nube el paso de la luz |
| SSA | Fracción de extinción debida a dispersión | Cuánta luz desvía en vez de tragarse |
| `g` | Momento medio angular de la función de fase | Hacia dónde suele rebotar la luz |
| SZA | Ángulo entre el Sol y la vertical | Cuánto se separa el Sol de estar justo arriba |
| Flujo | Integral angular de radiancia | Toda la energía que cruza una superficie |
| Radiancia | Energía por dirección y ángulo sólido | Luz que llega desde una dirección concreta |
| SW | Dominio de onda corta | Gafas para una parte de la luz solar |
| LW | Dominio de onda larga | Gafas para radiación relacionada con calor |
| K-distribution | Agrupación estadística de absorción espectral | Ordenar muchísimos colores en grupos útiles |
| DISORT | Solver por ordenadas discretas | Calculadora que usa varias direcciones elegidas |
| NetCDF | Contenedor científico con datos y metadatos | Caja de datos con etiquetas |
| Hash | Resumen criptográfico del contenido | Huella digital de un archivo |

## Documentos para ampliar

La explicación puede contrastarse con la [memoria técnica extensa](MEMORIA_TECNICA_ARTDECO.md), la [guía del repositorio](../README.MD), la [validación persistente](../validation/20261009/README.md), la [guía técnica local de ARTDECO](../APP/ARTDECO-1.2.0/doc/Technical_User_Guide.pdf) y la [documentación local de DISORT](../APP/ARTDECO-1.2.0/doc/Disort_documentation.pdf).

