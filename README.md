# physispatial_tests

Pruebas unitarias de **PhysiSpatial** sobre PhysiBoSS para las tres geometrías idealizadas de la tarea 2.2 de SPIRE: **prisma**, **cilindro** y **esfera**.

Este repositorio contiene la distribución completa preparada por Alejandro Madrid (octubre de 2026): PhysiBoSS **v2.2.3** (PhysiCell 1.14.0, commit upstream `514efcfce9d0`), la librería MaBoSS 2.5.6 en código fuente (se compila sin conexión a internet) y los tres proyectos recuperados de los experimentos originales de MN5. Está pensado para clonarlo, compilarlo y ejecutarlo sin tocar C++.

- Documentación técnica original de la distribución (en inglés): [PHYSISPATIAL_README.md](PHYSISPATIAL_README.md)
- Procedencia exacta de cada fichero: [CODE_PROVENANCE.md](CODE_PROVENANCE.md)
- README de cada proyecto: [prisma](sample_projects_intracellular/boolean/physispatial_prism/README.md), [cilindro](sample_projects_intracellular/boolean/physispatial_cylinder/README.md), [esfera](sample_projects_intracellular/boolean/physispatial_sphere/README.md)

## Estado comprobado (29-10-2026)

Comprobado desde una copia limpia de la distribución en Ubuntu 24.04 (WSL2), GCC 13.3, GNU Make 4.3, flex 2.6.4, bison 3.8.2, Python 3.12, 24 CPU y 62 GB de RAM.

| Prueba | Prisma | Cilindro | Esfera |
| --- | --- | --- | --- |
| Compila (`make physispatial-<geo>` + `make`) | ✅ | ✅ | ✅ |
| Smoke run con el tejido completo (0,02 min simulados), BM0 | ✅ 1.216 células | ✅ 10.752 células | ✅ 50.232 células |
| Smoke run, otra población | ✅ BM1 | ✅ BM2 | ✅ BM1 (31.651 células) |
| Memoria máxima (RSS) | ~1 GB | ~8,3 GB | ~39 GB (BM0), ~25 GB (BM1/BM2) |
| Tiempo de pared del smoke (8 hilos) | ~8 s | ~1 min | ~5 min (BM0), ~3 min (BM1) |

Además pasan las comprobaciones de la distribución: `validate_integration.py` (17 comprobaciones) y `test_sweeps.py` (4 comprobaciones).

Novedad respecto al informe de validación original: los smoke runs completos de **cilindro y esfera** no se habían podido ejecutar por falta de memoria; aquí terminan bien (estado `FINISHED`). Lo que tarda y lo que ocupa memoria es la **inicialización** (crear las células y sus redes booleanas MaBoSS), no los minutos simulados.

> **Ojo con la memoria.** El prisma corre en cualquier portátil. El cilindro necesita ~8 GB libres dentro de WSL. La esfera necesita ~40 GB y **debe ejecutarse en Garnatxa**, no en el portátil.

## 1. Requisitos

Linux x86-64 (Ubuntu en WSL2 sirve). En Ubuntu:

```bash
sudo apt update
sudo apt install -y build-essential git flex bison python3
```

**flex y bison son imprescindibles**: MaBoSS se compila desde el código fuente incluido. El protocolo técnico del TFM (sección 1.2) no los incluye; hay que añadirlos. No hacen falta paquetes de Python para compilar ni para ejecutar (sólo la biblioteca estándar). NumPy/SciPy/pcdl sólo para analizar salidas.

Clona el repositorio **en el disco de Linux** (`~/`, no `/mnt/c/...`) y en una ruta **sin espacios** (el C++ original copia ficheros con comandos de shell sin comillas):

```bash
mkdir -p ~/tfm && cd ~/tfm
git clone git@github.com:sysbiomod/physispatial_tests.git
cd physispatial_tests
bash physispatial_tools/check_environment.sh
```

El script dice qué falta y avisa si la RAM no alcanza para alguna geometría. Para darle más memoria a WSL, ver el protocolo técnico, sección 1.3 (`.wslconfig`).

## 2. Primera prueba: prisma en un minuto

Desde la raíz del repositorio, un único comando compila el prisma (la primera vez también MaBoSS, ~1 min) y ejecuta un smoke run con el tejido completo:

```bash
python3 -B physispatial_tools/run.py --geometry prism --population BM0 --seed 0 --threads 4 --smoke-minutes 0.02 --timeout 600
```

Al final imprime la carpeta de la ejecución, `physispatial_runs/prism_BM0_<fecha>/`. La ejecución es correcta si su `run_manifest.json` dice `"state": "FINISHED"`:

```bash
grep '"state"' physispatial_runs/prism_BM0_*/run_manifest.json
```

Lo mismo para las otras geometrías (cambia `--geometry` por `cylinder` o `sphere`; recuerda la memoria).

## 3. Compilar a mano (flujo estándar de PhysiCell)

Equivale al `make load PROJ=t22 && make` del protocolo técnico (sección 4.3):

```bash
make physispatial-prism POPULATION=BM0
make -j4 ARCH=x86-64
```

Deja en la raíz el ejecutable `physispatial_prism` y copia en `config/` el XML y los ficheros de entrada de la población elegida. Para cambiar de geometría o de población se vuelve a cargar y a compilar (la carga anterior se guarda en `physispatial_work/backups/`, no se pierde nada):

```bash
make physispatial-cylinder POPULATION=BM1
make -j4 ARCH=x86-64
```

Poblaciones disponibles: `BM0`, `BM1`, `BM2` (por defecto `BM0`). `ARCH=x86-64` da un binario portable; sin él se optimiza para la CPU de la máquina.

**No lances `./physispatial_prism config/PhysiCell_settings.xml` sin editar antes el XML**: la configuración original simula 300.000 min con 112 hilos (`<omp_num_threads>`) y escribe en `output_0/`, que debe existir. Para todo lo que no sea reproducir la ejecución original, usa `run.py` (sección 4), que ajusta tiempo, hilos, semilla y carpeta de salida en una copia del XML.

## 4. Ejecuciones aisladas con `run.py`

`physispatial_tools/run.py` compila (con caché) y prepara cada ejecución en su propia carpeta `physispatial_runs/<nombre>/` con `config/run.xml`, las entradas originales, `run_manifest.json` (parámetros, hashes de entradas y del ejecutable, tiempo de pared, estado), `simulation.log` y `output/`. Nunca sobrescribe una ejecución existente.

```bash
python3 -B physispatial_tools/run.py \
  --geometry prism --population BM0 \
  --diffusion 500 --concentration 1e-7 \
  --seed 42 --threads 8 \
  --name prueba_prisma_D500 \
  --prepare-only
```

| Opción | Qué cambia en el XML |
| --- | --- |
| `--diffusion` | D del fármaco `drug_A`, en µm²/min (`microenvironment_setup/variable[@name='drug_A']/.../diffusion_coefficient`) |
| `--concentration` | C en la fuente (`user_parameters/drug_conc`), en las unidades numéricas originales |
| `--seed` | `user_parameters/random_seed` (en este proyecto la semilla está en `user_parameters`, no en `<options>`) |
| `--threads` | `parallel/omp_num_threads` |
| `--smoke-minutes` | `overall/max_time`, sólo de 0 a 1 min (sin esta opción ni `--max-time` se usa el horizonte original de 300.000 min) |
| `--max-time` | `overall/max_time`, cualquier horizonte en min. Incompatible con `--smoke-minutes` |
| `--drug-time` | `user_parameters/time_remove_o2`: minuto en que se encienden las fuentes del fármaco (0 = desde el principio). Pese al nombre, no quita oxígeno |
| `--initial-tissue` | sólo prisma. `original` (1.216 células, x de -470 a -110, sección 8 × 8 en y,z de -70 a 70) o `full-section` (sección completa del tubo, 10 × 10 en y,z de -70 a 110, empezando junto a la tapa en x = -490). Genera el CSV dentro de la ejecución y apunta `initial_conditions/cell_positions/filename` a él |
| `--fill-fraction` | con `full-section`: fracción del interior del tubo que se llena, redondeada a rodajas enteras de 20 µm. Por defecto 0,75: 38 rodajas, 3.800 células, frente en x = 250. Con 0,5: 25 rodajas, 2.500 células, frente en x = -10 |
| `--cells-file` | prisma o cilindro: un CSV propio (`x,y,z,tipo` en µm, sin cabecera). Se valida, se copia a la ejecución como `custom_<nombre>.csv` y se usa en lugar del original |
| `--apoptosis-rate` | `custom_data/apoptosis_rate` en las **tres** definiciones de célula (1/min; original 6e-6). El C++ lo lee una sola vez, de la primera célula que pasa, con una variable `static`, así que se cambian siempre las tres a la vez |
| `--drug-half-max` | `user_parameters/drug_X_half_max` (original 1e-7) |
| `--drug-hill` | `user_parameters/drug_X_Hill_coeff` (original 2) |
| `--decay` (o `--decay-rate`) | `decay_rate` de `drug_A` (1/min; original 0,1). La longitud del frente es L = √(D/k). `--decay-rate` y `prepare(decay_rate=...)` son alias con el nombre que usan los scripts externos del ABC |
| `--save-interval` | `save/full_data/interval`: minutos entre estados guardados (`outputNNNNNNNN.xml` y sus `.mat`; original 1.000) |
| `--no-svg` | `save/SVG/enable` a `false`, sólo para que el XML sea coherente. **No cambia el coste:** el `main.cpp` del prisma nunca guarda SVG durante la simulación (el bloque de SVG no se ejecuta nunca) y siempre escribe `initial.svg`, `legend.svg` y `final.svg` |
| `--initial-tissue compact` | sólo prisma: tejido compactado desde la tapa hasta el frente (ver más abajo) |
| `--prism-length`, `--tissue-depth` | sólo prisma: recorta el prisma por detrás del tejido (ver más abajo). Cambian `domain/x_min`, `user_parameters/ecm_density_file` y `user_parameters/blood_source_file` |
| `--memory-gb`, `--timeout` | límites del proceso; no cambian la biología |

`--prepare-only` sólo crea la carpeta; quítalo para ejecutar. D, C, el tiempo del fármaco y las células iniciales se leen al arrancar: **cambiarlos no requiere recompilar**. Cambiar de población sí. Los ficheros originales de `config/BM*` no se modifican nunca; el `run_manifest.json` guarda `drug_activation_time`, `initial_tissue`, `initial_cells` y el hash del CSV usado.

Sin `--drug-time`, el fármaco se activa en el minuto 35.000 (prisma) o 30.000 (cilindro y esfera). En un smoke run corto es normal que el campo de fármaco sea cero.

Ejemplo (prisma lleno al 75 % con la sección completa, fármaco desde el minuto 0, 100.000 min simulados):

```bash
python3 -B physispatial_tools/run.py --geometry prism --population BM0 \
  --diffusion 1000 --concentration 1e-6 --seed 1 --threads 8 \
  --initial-tissue full-section --fill-fraction 0.75 \
  --drug-time 0 --max-time 100000 \
  --name prisma_BM0_D1000_C1e-6_full75
```

Barridos de D × C × población × semilla (prepara, no ejecuta): `physispatial_tools/sweep.py`; ver [PHYSISPATIAL_README.md](PHYSISPATIAL_README.md#dc-parameter-sweeps).

> **Nota.** Si se editaron a mano `apoptosis_rate` o el intervalo de guardado en los XML de `config/BM*`, hay que restaurar los originales antes de actualizar la rama:
>
> ```bash
> git restore sample_projects_intracellular/boolean/physispatial_prism/config
> ```
>
> y a partir de entonces usar las opciones (`--apoptosis-rate 6e-5 --save-interval 100` en la configuración de referencia). Con los XML editados, `validate_integration.py` falla y los `run_manifest.json` no registran esos cambios, porque `run.py` compara con el XML que lee. Los valores usados en ejecuciones antiguas están en el `config/run.xml` de cada carpeta de ejecución.

### Tejido compactado (`--initial-tissue compact`)

Sirve para empezar con el tejido ya compactado y cerca del frente previsto, en lugar de esperar miles de minutos a que crezca.

- Rejilla cúbica con `--cell-spacing` µm entre centros (por defecto 16; se admite de 12 a 40). En y,z va centrada en la sección del tubo sin ningún centro a menos de 20 µm del centro de un vóxel de ECM, igual que `full-section`. Con 16 µm salen 12 × 12 = 144 células por rodaja, con y,z de -68 a 108.
- En x, la última rodaja está en el frente (x = 510 - d) y las demás van hacia atrás cada `--cell-spacing` µm hasta la tapa.
- Cada coordenada lleva una perturbación uniforme de ±1 µm generada con la semilla de la ejecución (`--seed`, o la del XML si no se da): la misma semilla da el mismo tejido. La rejilla se coloca 1 µm más hacia dentro para que, con la perturbación, se siga respetando la distancia de 20 µm al ECM.
- El frente se fija con una de estas dos opciones (una y sólo una):
  - `--tissue-front-distance d`: distancia en µm desde la placa de fuentes (x = 510) hasta el frente. Mínimo 20 (frente en x = 490 como mucho).
  - `--tissue-front-from-law`: d = √(D/k) · ln(C/C*) menos un margen, con los D, k y C de la ejecución, `--c-star` (por defecto 1,546e-8) y `--front-margin` (por defecto 50 µm). Si C ≤ C* o el d que sale es menor de 20 µm, da error.
- **Ojo en el ABC:** C* = 1,546e-8 sólo vale para la configuración de referencia. Si cambian `--drug-half-max`, `--drug-hill` o `--apoptosis-rate`, C* cambia. Es más seguro un `--tissue-front-distance` fijo, más cerca de la fuente que el frente más cercano posible dentro de los rangos de los parámetros, para que el tejido siempre retroceda (morir es más rápido que crecer).
- Con d = 490 (frente en x = 20) y el prisma entero salen 4.608 células con 16 µm (32 rodajas) y 5.915 con 14,8 µm. La franja de 20 µm sin células junto a las paredes hace que, con el mismo paso, la densidad inicial sea algo menor que la del estacionario de referencia (unas 5.500 células con el frente a 491 µm).
- Con el tejido compactado, el tiempo hasta el estacionario deja de ser comparable con el de la configuración de referencia.
- El manifest guarda `cell_spacing`, `jitter`, `tissue_front_distance` y, con la ley, `tissue_front_law` (L, C*, margen y la distancia sin margen).

### Prisma recortado (`--prism-length` o `--tissue-depth`)

Quita el tramo del prisma que queda detrás del tejido y, con él, parte del dominio de difusión.

- `--prism-length P`: longitud interior en µm desde la cara de la tapa hasta la placa de fuentes (múltiplo de 20, de 40 a 1.000; el original es 1.000). La tapa de ECM pasa al vóxel con centro en x = 490 - P y el dominio empieza un vóxel por detrás de ella: `domain/x_min` = 460 - P. Con P = 1.000 la geometría es la original y sólo se recorta el dominio (de x = -600 a -540).
- `--tissue-depth T`, sólo con `compact`: fija P = d + T redondeado hacia arriba a 20 µm, para que haya al menos T µm de tejido detrás del frente inicial. Es la opción que hay que subir si el recorte mueve el frente.
- Los ficheros de ECM y de fuentes usan **índices de vóxel**, no µm. Como x_min sube un número entero m de vóxeles, los centros de vóxel no se mueven: sólo cambia el índice, i nuevo = i original - m (j y k no cambian). `run.py` genera dentro de la ejecución:
  - `ecm_prisma_P<P>.tsv`: la tapa original (12 × 12 vóxeles) en la posición nueva y las paredes que quedan por delante de ella.
  - `prisma_tube_sources_P<P>.tsv`: las mismas líneas que `prisma_tube_sources.tsv` con i desplazado; la cabecera se copia tal cual.
  - Los dos llevan cabecera y no acaban en salto de línea, como necesita el lector de `custom.cpp`.
- El tejido inicial tiene que quedar delante de la cara de la tapa nueva; si no, `run.py` da error y no crea la carpeta. `full-section` empieza siempre en x = -490, así que sólo es compatible con P = 1.000; el tejido `original` necesita P ≥ 980.
- El manifest guarda `prism_length`, `tissue_depth`, `domain_x_min`, `voxel_shift`, `end_cap_x`, `ecm_file`, `ecm_voxels` y el hash de cada fichero generado.

**Oxígeno al recortar.** El oxígeno tiene condiciones de Dirichlet (38 mmHg) en todas las caras del dominio, así que al subir `x_min` esa cara queda más cerca del tejido. Las células no consumen oxígeno (no tienen `uptake_rate`; sólo hay intercambio pasivo) y las caras y,z ya están a menos de 110 µm de cualquier célula. Se comprobó con dos ejecuciones de 20 min con el mismo tejido (frente a 490 µm, 200 µm de tejido), una con el prisma recortado a 700 µm y otra con el prisma entero: en el interior del tubo el oxígeno sube como mucho 0,21 mmHg (sin recorte va de 37,5 a 37,8 mmHg) y el fármaco cambia menos de 4e-5 veces C. El oxígeno sólo actúa sobre las células a través de la proliferación (proporcional a pO2 - 5 entre 5 y 160 mmHg, así que 0,21 mmHg son un 0,6 % como mucho) y de la hipoxia y la necrosis (umbrales de 15 y 5 mmHg, muy por debajo de 37 mmHg). Si el recorte mueve el frente, será por tener menos tejido detrás, no por el oxígeno; eso se comprueba en la tarea 4.

### Geometría del prisma: dominio centrado en el tubo

El tubo de ECM (paredes en y, z = -90 y 130 µm, interior de -70 a 110 µm) está centrado en y = z = 20 µm. El dominio va de -160 a 200 µm en y, z: quedan 60 µm entre las paredes y el borde por los cuatro lados. La placa de fuentes, `prisma_tube_sources.tsv` en x = 510, cubre exactamente el interior del tubo: 100 vóxeles, con una cabecera porque el lector de `custom.cpp` siempre se salta la primera línea.

Hasta diciembre de 2026 el dominio iba de -180 a 180 µm, así que el tubo quedaba desplazado 20 µm hacia +y, +z: 40 µm hasta el borde por un lado y 80 µm por el otro. El ECM no frena el fármaco y los bordes del dominio son cerrados para él, así que el fármaco se acumulaba en el hueco estrecho y el frente quedaba inclinado de 6 a 12 µm de un lado a otro del tubo, según C. Además, la placa por defecto (`prisma_wall_drug_2.tsv`, sin cabecera, con 99 vóxeles usados) iba de -90 a 90 µm: centrada en el dominio, no en el tubo. Sin células, la diferencia de fármaco entre las mitades +y,+z y -y,-z del tubo, en el plano del frente, era de 2,6 a 5,0 µm equivalentes; con el dominio centrado es de 0,00 µm.

Las células, el tubo y la placa no se han movido en µm: sólo cambian los índices de vóxel, porque se cuentan desde el borde del dominio (en `ecm_prisma.tsv`, j y k bajan en 1). `prisma_wall_drug_2.tsv` se conserva sin usar. La geometría anterior está en la etiqueta de git `prisma-dominio-descentrado`: con ella se hicieron las ejecuciones de referencia existentes y se ajustó la ley del frente (L = 113,6 µm, C* = 1,546e-8). Las opciones `--source-footprint` y `--yz-margin`, que corregían la geometría ejecución a ejecución, ya no existen.

### Parar al llegar al estacionario (`--stop-at-ss`) y análisis fuera de línea

`physispatial_tools/steady_state.py` lee los estados guardados (`outputNNNNNNNN.xml` y su `_cells.mat`, con las etiquetas de columnas del XML, sin pcdl; necesita NumPy y SciPy) y calcula por estado los resúmenes con **las definiciones del análisis de referencia** (los scripts `summaries.py` y `analizar_ss.py`, con los que se calculó `resultados_ss.csv`; la implementación es propia):

- células vivas (`dead` = 0);
- d_min: para cada vóxel fuente (centro 3D, sacado del fichero de fuentes y del dominio de `run.xml`), media de la distancia de sus 20 células vivas más cercanas; d_min es la menor de esas medias. Sin células vivas, d_min no se calcula. Da de 1,5 a 4 µm más que la distancia en x de las 20 células más avanzadas, que se guarda aparte como `d_min_plane`;
- perfil de supervivencia: células vivas por intervalos de 40 µm de |x - 510| entre 0 y 1.000 µm, cerrados por la derecha; las que quedan a más de 1.000 µm no cuentan. Se divide por el intervalo más poblado.

El fichero de fuentes se lee como lo lee `custom.cpp` (se salta la primera línea), de modo que también funciona con las fuentes originales, que no llevan cabecera, y con el prisma recortado.

Criterio (el acordado), sobre la ventana de los últimos 30 estados guardados (2.900 min con `--save-interval 100`):

- células vivas y d_min: CV < 5 % y |cambio por pendiente| < 5 %, con cambio por pendiente = 100 · b · (t_final - t_inicial) / media, donde b es la pendiente de la regresión lineal frente al tiempo;
- perfil: en cada intervalo, desviación típica < 0,05 y |b · (t_final - t_inicial)| < 0,05, y células vivas en todos los estados de la ventana;
- desviaciones típicas con ddof = 1, como en el análisis de referencia;
- sólo cuentan las ventanas que empiezan con el fármaco ya encendido (`--drug-time`).

Con `--stop-at-ss`, `run.py` evalúa el criterio cada vez que aparece un estado nuevo (mira cada 5 s). Cuando se cumple en `--ss-sustained` ventanas seguidas (por defecto 10, para no parar en mesetas falsas como las de C = 1,6e-5 y 2e-5 a 5.000 min), termina la simulación justo después de un estado completo. El manifest queda en `STOPPED_AT_STEADY_STATE` y se escriben `steady_state.json` y `steady_state.csv`. Si llega a `max_time` sin cumplirlo, queda en `FINISHED` con `steady_state.reached` = false. Tiempos que se guardan:

- `ss_time`: final de la primera ventana de la racha que hace parar (el "tiempo hasta el estacionario"; es el `sustained_ss_time` del análisis de referencia);
- `first_ss_time`: final de la primera ventana que cumple, aunque luego deje de cumplir;
- `last_state_time`: estado en que se decide parar (`ss_time` + 9 estados con el valor por defecto). Con guardados muy seguidos la simulación puede haber escrito algún estado más antes de pararse; `states_on_disk` lo indica.

La configuración del criterio se guarda en el manifest al preparar, así que una ejecución preparada con `--prepare-only` también se para sola. El análisis fuera de línea de una ejecución terminada da una fila por ejecución con las mismas columnas que `resultados_ss.csv` del análisis de referencia:

```bash
python3 -B physispatial_tools/steady_state.py physispatial_runs/<ejecución> [más carpetas] --csv resumen_ss.csv
```

Con `--series-dir DIR` escribe también la serie por estado (`serie_<ejecución>.csv`, con el perfil normalizado y el conteo por columna). Con `--counts-csv FICHERO` escribe el resumen para el ABC: células vivas por columna de x (los mismos intervalos de 40 µm, sin normalizar), media y desviación típica en la última ventana; `run.py --stop-at-ss` lo deja en `steady_state_counts.csv`. El perfil normalizado se usa sólo para decidir el estacionario: depende del intervalo del fondo, apretado contra la tapa, y no sirve para comparar configuraciones. Los parámetros del criterio se pueden cambiar (`--window`, `--sustained`, `--ddof`, etc.); `--d-min-threshold-pct` separa el umbral de d_min del de las células vivas (por defecto, el mismo 5 % acordado). Ambos modos avisan cuando el frente estacionario queda a menos de 20 µm del frente inicial: puede que el tejido empezara demasiado lejos de la fuente y no haya tenido que moverse.

Con `--until T` analiza sólo los estados hasta el minuto T (por ejemplo, los resúmenes a 20.000 min de simulaciones que siguieron hasta 30.000). Con `--drug-csv FICHERO` escribe el perfil del fármaco (`drug_A`) dentro del tubo por las mismas columnas de 40 µm, su concentración C en la fuente y la profundidad de penetración P, donde el perfil cae por debajo de `--drug-threshold-frac`·C (por defecto e⁻³, así que P = 3·λ en un campo exponencial), promediados en la última ventana. Con `--e2-csv FICHERO` escribe el criterio E2, calibrado con el ruido entre semillas: resúmenes de la última ventana, si la simulación es estacionaria y desde cuándo, y la etiqueta en los tiempos de `--e2-times` (por defecto 15.000, 20.000, 25.000 y 30.000 min); sus umbrales se cambian con las opciones `--e2-*`. E2 va al lado del criterio de referencia, que no cambia.

Ejemplo (configuración rápida para C = 1,2e-6: tejido compactado con el frente a 490 µm, 200 µm de tejido por detrás y el resto de la configuración de referencia):

```bash
python3 -B physispatial_tools/run.py --geometry prism --population BM0 \
  --diffusion 1250 --concentration 1.2e-6 --seed 42 --threads 1 \
  --apoptosis-rate 6e-5 --save-interval 100 --no-svg --drug-time 0 --max-time 30000 \
  --initial-tissue compact --tissue-front-distance 490 --tissue-depth 200 \
  --stop-at-ss --name prisma_rapida_C1.2e-6
```

## 5. Salidas

En `physispatial_runs/<nombre>/output/`: `initial.xml`, `outputNNNNNNNN.xml` con sus `_cells.mat` y `_microenvironment0.mat`, `final.xml`, el CSV de estados booleanos y SVG. Se leen con pcdl. Una ejecución es válida sólo si existe `final.xml` al tiempo pedido y el manifiesto dice `FINISHED`: el `main` original puede devolver 0 aunque haya capturado una excepción.

Al analizar, **excluye la fila `total_attack_time`** de las matrices de células: es un campo heredado que el código original no inicializa.

## 6. Garnatxa (SLURM)

Misma receta que en el portátil, cargando antes el módulo de GCC (≥ 11) y comprobando flex y bison (`bash physispatial_tools/check_environment.sh`); como MaBoSS va incluido, no hace falta salida a internet desde el clúster. Hay una plantilla de array de SLURM para barridos preparados con `sweep.py`: [physispatial_tools/slurm_array.sbatch](physispatial_tools/slurm_array.sbatch). Se escribió para MN5: ajusta `--mem` según la tabla de arriba (la esfera necesita ≥ 48 GB) y pasa partición y cuenta de Garnatxa en la línea de `sbatch`.

Memoria orientativa medida en el prisma: unos 0,75 MB por célula (4,4 GB con 5.915 células, 2,1 GB con 2.800).

## 7. Comprobaciones automáticas

```bash
python3 -B physispatial_tools/validate_integration.py   # 17 comprobaciones estáticas y de interfaz
python3 -B physispatial_tools/test_sweeps.py            # 4 comprobaciones de barridos
python3 -B physispatial_tools/test_tfm_options.py       # 38 comprobaciones de las opciones del TFM
python3 -B physispatial_tools/test_steady_state.py      # 29 comprobaciones del criterio de estacionario, de E2 y del perfil del fármaco (necesita NumPy y SciPy)
```

GitHub Actions ([.github/workflows/physispatial.yml](.github/workflows/physispatial.yml)) compila las tres geometrías, pasa estas comprobaciones y hace el smoke run del prisma en cada push a `main` y en cada pull request. Cilindro y esfera no caben en la memoria de un runner estándar.

## 8. Cosas a saber

- **Las pruebas se compilan y ejecutan sin modificar C++.** Un observable nuevo que no salga de las salidas requiere cambiar `custom_modules/`.
- No borres ni renombres ficheros de `config/BM*`: los `norm_0.cfg` tienen contenidos distintos en cada población aunque se llamen igual. La población se elige con `POPULATION=` o `--population`.
- `make reset` vuelve al Makefile por defecto de PhysiBoSS y mantiene los tres objetivos `physispatial-*`. `make clean` borra objetos y el ejecutable.
- `physispatial_runs/`, `physispatial_work/`, `output_*/`, los ejecutables y los ficheros que copia la carga de un proyecto (`main.cpp`, `custom_modules/`, `config/BM*`) están en `.gitignore`: no se suben al repositorio.
- Cargar un proyecto modifica dos ficheros versionados, `Makefile` y `config/PhysiCell_settings.xml`. Es lo normal en PhysiCell; antes de hacer commit, devuélvelos a su estado con `git restore Makefile config/PhysiCell_settings.xml`. Para trabajo propio (envoltorio, resúmenes, cuadernos), usa tu propio repositorio (p. ej. `physiboss-abc`) y deja este como el simulador de referencia.
- Los ficheros biológicos de entrada (modelos booleanos, posiciones, fuentes) proceden de experimentos no publicados. Antes de hacer público el repositorio hay que confirmarlo con los autores (ver [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).

## Licencia

Código de PhysiCell/PhysiBoSS/BioFVM/MaBoSS bajo sus licencias originales (carpeta [licenses/](licenses/)). El resto, [BSD 3-Clause](LICENSE).
