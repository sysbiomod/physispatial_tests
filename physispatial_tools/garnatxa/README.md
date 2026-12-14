# Scripts para Garnatxa

Scripts de SLURM para lanzar en Garnatxa las simulaciones del prisma descritas en los planes (`plans/*.txt`), ver su estado, relanzar las que se corten y analizarlas, y para medir su coste (perfilado y rendimiento por hilos). Ninguno se lanza solo: se lanzan con `sbatch` desde la raíz de la copia del repositorio en Garnatxa (`$REPO`). Están en la rama `tfm_rafa` del repositorio; en Garnatxa se actualizan con `git pull`.

## Antes de lanzar

1. **Copia del repositorio**, en la carpeta del proyecto (la de la cuenta propia o una carpeta compartida):

   ```bash
   git clone -b tfm_rafa https://github.com/sysbiomod/physispatial_tests.git physispatial_tests
   ```

   Para actualizarla, `cd $REPO && git pull`, mejor sin trabajos en cola que aún no hayan arrancado (leen los scripts al empezar). La compilación del paso 4 deja modificados `Makefile` y `config/PhysiCell_settings.xml` (los escribe la selección del proyecto); antes de cada `git pull`, `git checkout -- Makefile config/PhysiCell_settings.xml`. Si el `pull` cambia el código o la configuración del prisma, hay que volver a compilar (paso 4) antes de lanzar nada.
2. **Variables del entorno.** Los scripts usan `REPO` (la copia del repositorio), `PYTHON` (el Python del paso 3) y `RUNS_ROOT` (la carpeta de las simulaciones); si no están definidas, usan los valores de la tabla de abajo. Para trabajar en otra carpeta, se exportan antes de compilar y de lanzar, y `sbatch` las pasa a los trabajos. Por ejemplo, en un fichero que se carga con `source` al empezar cada sesión:

   ```bash
   export REPO=/ruta/del/proyecto/physispatial_tests
   export PYTHON=/ruta/del/proyecto/venv_physispatial/bin/python
   export RUNS_ROOT=/ruta/del/proyecto/runs
   umask 002
   ```

   `umask 002` hace falta si la carpeta la comparten varias personas: SLURM aplica a los trabajos la `umask` de la sesión que los envía, y así las simulaciones, la caché del ejecutable (`physispatial_work/`) y su `build.lock` quedan escribibles para el grupo. Conviene además que la carpeta compartida tenga el bit setgid de grupo (`chmod g+s`), para que lo nuevo herede el grupo.
3. **Python**, una sola vez, en el nodo de acceso: un Python 3.9 o posterior con NumPy y SciPy. Tiene que ser Miniforge: el `python3` del sistema es 3.6 (con él falla, por ejemplo, `batch.py status`), y `/usr/bin/python3.11` y `/usr/bin/python3.12` existen en el nodo de acceso pero no en los nodos de cálculo (un entorno hecho con ellos falla allí con "No such file or directory"). Miniforge no necesita permisos de administrador ni módulos. `ENV` es la carpeta del entorno, de la que cuelga `bin/python` (`PYTHON` = `$ENV/bin/python`):

   ```bash
   cd $HOME && curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
   bash Miniforge3-Linux-x86_64.sh -b -p $HOME/miniforge3
   ENV=$HOME/venv_physispatial && $HOME/miniforge3/bin/conda create -y -p $ENV python=3.12 numpy scipy
   ```

   Para comprobar que funciona en un nodo de cálculo:

   ```bash
   srun -p global --qos=short -t 00:05:00 -n 1 -c 1 ${PYTHON:-$HOME/venv_physispatial/bin/python} -c "import sys, numpy, scipy; print(sys.version.split()[0], numpy.__version__, scipy.__version__)"
   ```

   Los scripts comprueban al empezar la versión y que estén NumPy y SciPy.
4. **Compilar el prisma**, en el nodo de acceso (unos minutos): `cd $REPO && bash physispatial_tools/garnatxa/build_prism.sh`. Los nodos de cálculo no tienen flex ni bison, que hacen falta para compilar MaBoSS; los trabajos usan el ejecutable que deja este script en `physispatial_work/executables`. Hay que repetirlo después de cada `git pull` que cambie el código o la configuración del prisma; si no ha cambiado nada, termina enseguida. Si un trabajo no encuentra el ejecutable, falla al empezar con un mensaje que pide compilar.
5. **Espacio.** Una simulación de 30.000 min con unas 6.000 células (las referencias de `ref_yz60.txt`) ocupa unos 2 GB (301 estados); la configuración rápida, con unas 1.500 a 2.000 células, bastante menos. Antes de lanzar cientos, mide una con `du -sh` y mira la cuota (`quota -s` o `df -h $RUNS_ROOT`).
6. **Lanzar un plan.** Un plan tiene una simulación por línea. `validate_fast_config.sbatch` lanza un array en el que cada tarea ejecuta `PER_TASK` líneas (por defecto 2: dos simulaciones de 1 hilo en un núcleo, 2 CPU). La tarea `i` ejecuta las líneas `PER_TASK·i` a `PER_TASK·i + PER_TASK - 1`, así que el array va de 0 a (número de líneas / `PER_TASK`) - 1, redondeando hacia arriba. Cada simulación va a `$RUNS_ROOT/<plan>/<nombre>`. Por ejemplo, las 40 réplicas de θ_A, 20 tareas en la QoS `short` (cada sección de abajo da la orden y el `--time` de su plan):

   ```bash
   cd $REPO && sbatch --array=0-19 --qos=short --time=11:00:00 physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/b1_A_replicas.txt
   ```

   Con `--export=ALL,PER_TASK=1`, una simulación por núcleo (el doble de tareas).
7. **Ver el estado y relanzar.** `--per-task` tiene que ser el `PER_TASK` con el que se lanzó:

   ```bash
   cd $REPO && $PYTHON physispatial_tools/garnatxa/batch.py status physispatial_tools/garnatxa/plans/b1_A_replicas.txt --root $RUNS_ROOT/b1_A_replicas --per-task 2
   ```

   Da el estado de cada simulación y, si alguna se ha cortado (apagón, límite de tiempo) o no ha empezado, la orden `sbatch --array=...` con sólo esas tareas. Al relanzar, `batch.py` salta las terminadas, deja en paz las que siguen corriendo y aparta las cortadas como `<nombre>.attemptN`.
8. Opcional, para saber si perf funciona: `sbatch physispatial_tools/garnatxa/check_perf.sbatch` (15 min). La última línea de `check_perf_<trabajo>.out` es el veredicto: `RESULTADO: perf funciona` o `RESULTADO: perf NO funciona (motivo)`. perf está instalado en los nodos de cálculo, no en el nodo de acceso.

Partición y QoS: `--partition=global` y `--qos=medium` en las líneas `#SBATCH` (sin cuenta). Se pueden cambiar al lanzar (`sbatch --partition=... --qos=...`) o con `SBATCH_EXTRA` en los lanzadores. Límites por usuario, según la documentación de Garnatxa (garnatxadoc.uv.es, 12-2026): QoS `short`, 1 día por trabajo y 200 CPU; `medium`, 7 días y 150 CPU; en total, 200 CPU sumando todas las QoS. Cada núcleo cuenta como 2 CPU. Lo que pase del límite espera en la cola (`QOSMaxCpuPerUserLimit`); no falla.

Variables del principio de cada `.sbatch` y de `build_prism.sh` (ya tienen valor; se pueden cambiar exportándolas antes):

| Variable | Valor | Por qué |
|---|---|---|
| `REPO` | `$HOME/physispatial_tests` | la copia del repositorio (`git clone`) |
| `MODULE_COMMANDS` | `module swap gnu9/9.4.0 gnu14/14.2.0` | el GCC 14.2 en lugar del 9.4 por defecto (este PhysiCell necesita GCC 11 o posterior; los scripts lo comprueban). Se carga en cada trabajo, porque el ejecutable usa las bibliotecas de C++ y OpenMP de su compilador. No se hace `module purge`. Para probar fuera de Garnatxa, `MODULE_COMMANDS=""` |
| `MODULES` | vacío | no hace falta ningún `module load` más |
| `PYTHON` | `$HOME/venv_physispatial/bin/python` | el entorno del paso 3 |
| `RUNS_ROOT` | `$HOME/physispatial_runs` | fuera de la copia del repositorio, para que git no vea las simulaciones. La ruta no puede tener espacios |
| `PERF`, `TIME_BIN` | `perf`, `/usr/bin/time` | `check_perf.sbatch` dice si existen |

Límites de tiempo (`--time`). Una simulación cortada por tiempo vuelve a empezar desde cero, así que cada límite tiene que cubrir una entera. Las estimaciones de las seis primeras filas son de antes de `614b463` (1 a 3-12-2026); con el código actual las simulaciones van de 3 a 5 veces más rápido (última fila):

| Trabajo | `--time` | Estimación |
|---|---|---|
| Referencias (`references_yz60.sbatch`, 8 hilos) | 36 h | de 10 a 14 h: con 1 hilo tardaban de 35 a 43 h y con 8 hilos una prueba anterior iba 3,5 veces más rápido |
| Validación rápida (`validate_fast_config.sbatch`, dos por núcleo) | 24 h | unas 1.900 células a 1,7 s por minuto simulado con dos por núcleo: 14 h en el peor caso (30.000 min); con `--stop-at-ss`, menos |
| Sólo 1c (`SOLO=1`), una por núcleo | 48 h | prisma entero con unas 6.000 células, de 5 a 6 s por minuto simulado: se espera que pare antes de los 30.000 min |
| Sólo 1d (`SOLO=1`), dos por núcleo | 24 h | como la validación rápida |
| Rendimiento (`bench_threads.sbatch`) | 4 h | 2.000 min: como mucho 1 h |
| Perfilado (`profile_perf.sbatch`, `profile_elimination.sbatch`) | 4 h y 3 h | 100 min con unas 6.000 células, más la primera compilación |
| Configuración del ABC con `614b463` (`validate_fast_config.sbatch`, 1 hilo, dos por núcleo) | 6 h para 20.000 min, 9 h para 30.000 min | 0,65 s por minuto simulado en los nodos Intel (cn00 a cn08) y 0,52 en los AMD (cn12, cn13), con unas 1.560 células vivas: 3,6 y 2,9 h para 20.000 min, 5,4 y 4,4 h para 30.000 min (estudio de rendimiento en un solo nodo, 4-12-2026). El `--time` es 1,5 veces lo de los Intel |

El estudio de rendimiento en un solo nodo (sección de abajo) da las velocidades de cada combinación de hilos con el código actual.

La primera ejecución compila el prisma (con caché en `physispatial_work/`); las siguientes reutilizan el ejecutable. Detalles de Garnatxa que asumen los scripts: cada núcleo tiene 2 hilos y SLURM asigna núcleos enteros, así que `--cpus-per-task=2` es un núcleo. Los hilos de OpenMP se fijan a núcleos (`OMP_PLACES=cores`), de modo que dos simulaciones de 1 hilo en el mismo trabajo comparten el núcleo, una en cada hilo.

## Tarea 3: perfilado

| Script | Qué hace | Cuánto pide |
|---|---|---|
| `check_perf.sbatch` | Dentro de un trabajo: `which perf`, `perf_event_paranoid`, `lscpu`, `scontrol show node`, las CPU visibles y una prueba real de `perf record --call-graph dwarf` de 2 s. Comprueba también g++, flex, bison, NumPy y SciPy. Termina con código 0 sólo si perf funciona (está en el PATH, `perf_event_paranoid` es 2 o menos, `perf record` acaba bien y `perf report` da muestras); la última línea dice el veredicto. | 2 CPU, 15 min |
| `profile_perf.sbatch` | Prepara con `run.py` dos ejecuciones de 100 min simulados con la configuración de referencia, C = 1,2e-6, tejido `compact` con el frente a 490 µm y paso 14,8 µm (5.915 células), y las lanza **a la vez en un núcleo** (2 CPU, 1 hilo cada una), cada una con `perf record -e cpu-clock -F 99 --call-graph dwarf`. Guarda `perf report --no-children --sort symbol --stdio` (y el informe inclusivo) y lo resume con `summarize_profile.py`. | 2 CPU, 4 h |
| `profile_elimination.sbatch` | Alternativa sin perf: tres ejecuciones de 100 min, una detrás de otra y con un núcleo entero cada una, medidas con `/usr/bin/time -v`: `normal`, `guardado_10` (guardando cada 10 min, para medir el coste de cada guardado) y `mitad_celulas` (paso 18,65 µm, 2.800 células, misma geometría). | 2 CPU, 3 h |
| `profile_gperftools.sbatch` | Alternativa a perf con el perfil por funciones: lo mismo que `profile_perf.sbatch` (dos ejecuciones de 100 min a la vez en un núcleo, unas 6.000 células), pero con gperftools. `libprofiler.so` se carga con `LD_PRELOAD` sólo en el ejecutable, sin recompilar, y toma una muestra de la pila cada 10 ms de CPU con libunwind (el binario se compila sin frame pointer). `gperftools_report.py` convierte cada perfil (`cpu.prof`) al formato de `perf report` con los nombres de `nm`, y `summarize_profile.py gperftools` lo resume igual que con perf. Probado en local: los nombres salen legibles, las pilas completas y casi no retrasa la simulación. Antes, una sola vez en el nodo de acceso: `$HOME/miniforge3/bin/conda create -y -p $HOME/gperftools -c conda-forge gperftools`. | 2 CPU, 4 h |
| `summarize_profile.py` | `perf` o `gperftools`: agrupa las funciones en mecánica, transporte del fármaco, red booleana (MaBoSS), difusión, guardado, fenotipo, sistema, memoria y otros; da el porcentaje de cada una, las funciones que más pesan y el tiempo inclusivo de las funciones del bucle principal. `times`: tabla de la eliminación (pared, arranque, s por minuto simulado, memoria) con el coste por guardado y el efecto de las células. En los dos modos calcula los segundos de pared por minuto simulado (sin el arranque, a partir de `simulation.log`) y los compara con la configuración de referencia anterior (4,2 a 5,2 s/min). | sólo biblioteca estándar |

No hay ejecución "sin SVG": el `main.cpp` del prisma nunca guarda SVG durante la simulación, así que `--no-svg` no cambia el coste.

`submit_battery_yz60.sh` hace esto solo: lanza `check_perf.sbatch` y deja en cola `profile_perf.sbatch` (si acaba bien) y, si acaba mal, `profile_gperftools.sbatch` (si gperftools está instalado en `$HOME/gperftools`) o `profile_elimination.sbatch`; SLURM cancela el que no hace falta (`--kill-on-invalid-dep=yes`). A mano, el orden es:

```bash
sbatch physispatial_tools/garnatxa/check_perf.sbatch
```

Si perf funciona (`RESULTADO: perf funciona`):

```bash
sbatch physispatial_tools/garnatxa/profile_perf.sbatch
```

Si no:

```bash
sbatch physispatial_tools/garnatxa/profile_elimination.sbatch
```

Los resultados quedan en `$RUNS_ROOT/profile_perf_<trabajo>/perfil.md` o `$RUNS_ROOT/profile_elimination_<trabajo>/eliminacion.md`. Los `perf.data` ocupan cientos de MB: bórralos cuando el informe esté revisado.

## Tarea 4: rendimiento por hilos y validación del frente

Las simulaciones se describen en **planes** (`plans/*.txt`): una línea por simulación, con su nombre y las opciones de `run.py`. `batch.py` ejecuta una línea del plan en `$RUNS_ROOT/<plan>/<nombre>`, y cada simulación tiene su propia carpeta y su propio estado en `run_manifest.json`. Si se vuelve a lanzar:

- salta las terminadas (`FINISHED` o `STOPPED_AT_STEADY_STATE`);
- deja en paz las que sigan corriendo en otro trabajo (lo comprueba con `squeue`);
- aparta las cortadas por un apagón o por el límite de tiempo (las renombra a `<nombre>.attemptN`, no las borra) y las repite desde el principio.

Así sólo se relanza lo que falta.

**Sólo usamos simulaciones sin el frente torcido:** todos los planes usan el dominio por defecto, que desde `88294fe` (1-12-2026) está centrado en el tubo. Los planes con el dominio original se han retirado; las referencias se repiten con el dominio centrado (`ref_yz60.txt`) y la configuración rápida se valida contra ellas. Los planes los genera `plans/make_plans.py` (si hay que cambiar uno, se cambia allí y se vuelve a ejecutar).

| Fichero | Qué hace |
|---|---|
| `plans/ref_yz60.txt` | 18 referencias con el dominio centrado: configuración de referencia, prisma entero, `full-section` al 75 %, 30.000 min completos (sin `--stop-at-ss`), C = 5e-7, 1,2e-6 y 3e-6 (validación) y 1e-5, 2e-5 y 3,5e-5 (ley del frente), semillas 42, 43 y 44, 8 hilos. |
| `plans/validate_fast_yz60.txt` | Configuración rápida (1c + 1d + 2) con C = 5e-7, 1,2e-6 y 3e-6 y semillas 42 y 43, 1 hilo: tejido compactado con el frente 50 µm más cerca de la fuente que la ley, 200 µm de tejido detrás (prisma de 540, 640 y 740 µm), `--stop-at-ss`. |
| `plans/validate_solo_1c_yz60.txt`, `plans/validate_solo_1d_yz60.txt` | Por si la validación falla: sólo el tejido compactado (prisma entero) o sólo el prisma recortado (mismas longitudes, con un tejido como el de referencia). |
| `plans/bench_yz60.txt` | Las 12 simulaciones del estudio de rendimiento: configuración rápida con C = 1,2e-6, 2.000 min, con 1, 2, 4 y 8 hilos y 1 o 2 por núcleo. |
| `batch.py` | `run PLAN --root DIR --line N` (o `--name`) ejecuta una simulación; `status PLAN --root DIR` da el estado de todas y qué tareas del array hay que relanzar (`--per-task 1` para las referencias). |
| `references_yz60.sbatch` | Array de las referencias: una simulación de 8 hilos por trabajo de 8 CPU, como mucho 16 a la vez (128 CPU). Con 8 hilos deberían tardar unas 10 a 12 h en lugar de 35 a 43 h. |
| `validate_fast_config.sbatch [PLAN]` | Array con **dos simulaciones de 1 hilo por trabajo de 2 CPU** (dos procesos en segundo plano con `OMP_NUM_THREADS=1` y `wait`): la única forma de tener 200 simulaciones a la vez. La tarea `i` ejecuta las líneas `2i` y `2i+1` del plan. Por defecto, `plans/validate_fast_yz60.txt` con `--array=0-2`. Vale para cualquier plan de simulaciones de 1 hilo, también las del ABC. |
| `bench_threads.sbatch HILOS SIMS_POR_NUCLEO`, `submit_bench.sh` | Una combinación del estudio de rendimiento en un trabajo de 2·HILOS CPU; `submit_bench.sh` lanza las ocho (60 CPU como mucho a la vez). Con `NODE=cnNN CHAIN=1`, todas en ese nodo y una detrás de otra, con los resultados en `$RUNS_ROOT/bench_yz60_cnNN` (sección "Estudio de rendimiento en un solo nodo"). |
| `submit_battery_yz60.sh` | **Lanza toda la batería a la vez, en paralelo:** referencias (128 CPU), validación rápida (6 CPU), rendimiento (60 CPU) y el perfilado de la tarea 3 (2 CPU: `check_perf.sbatch` y después `profile_perf.sbatch` si perf funciona o, si no, `profile_gperftools.sbatch` si gperftools está instalado y `profile_elimination.sbatch` si no), 196 CPU (el límite es de 200 por usuario y de 150 en `medium`: SLURM deja en cola lo que sobra). `PROFILE=perf`, `gperftools`, `elimination` o `none` fuerza un perfilado concreto o ninguno; con `SOLO=1`, añade las variantes sólo 1c y sólo 1d. |
| `analyze_battery.py --root RUNS_ROOT` | Al terminar: d_min estacionario de cada referencia (definiciones del análisis de referencia), tiempos del criterio y de la banda de ±10 µm, variabilidad de d_min entre semillas (avisa si el rango pasa de 15 µm, la tolerancia), ley del frente reajustada, y la configuración rápida comparada con estas referencias. Escribe también las referencias con las columnas de `resultados_ss.csv` (`--csv-dir`). |
| `compare_fronts.py PLAN --root DIR [--reference-plan plans/ref_yz60.txt --reference-root DIR]` | d_min estacionario de cada ejecución frente a las referencias (media por C) y frente a la ley ajustada con ellas; se acepta si \|Δd_min\| ≤ 15 µm en las tres C y L sale entre 105 y 122 µm. Sin `--reference-plan` usa los valores de las referencias anteriores, que tienen el frente torcido: sólo orientativos. |
| `analyze_bench.py --root DIR [--minutes MIN ...] [--validation-root DIR] [--qos Q --cpu-limit N --max-wall H]` | Para cada duración, dos tablas: horas por simulación completa con cada número de hilos (validaciones y referencias) y simulaciones por hora y días para 300, 1.000 y 10.000 simulaciones con el límite de 200 CPU, por tandas (ABC). Recomienda una combinación para cada caso y un `--time`. Dice en qué nodos (y, desde el 3-12-2026, con qué CPU, de `batch_info.json`) corrieron las simulaciones y avisa si fueron varios. |
| `test_garnatxa.py` | Comprobaciones sin SLURM: sintaxis, que los planes coinciden con `make_plans.py` y no usan opciones retiradas, que `run.py` acepta cada línea, estado y relanzamiento, el lanzador en seco, parser de perf y aritmética de las tablas. |

Para el ABC, el resumen espacial es el conteo de células vivas por columna de x (`steady_state_counts.csv` en cada ejecución con `--stop-at-ss`, o `steady_state.py --counts-csv`); el perfil normalizado del criterio de referencia se usa sólo para decidir el estacionario.

Lanzar la batería (desde la raíz del repositorio en Garnatxa, con `REPO`, `MODULE_COMMANDS`, `MODULES`, `PYTHON` y `RUNS_ROOT` exportados o puestos en los scripts):

```bash
bash physispatial_tools/garnatxa/submit_battery_yz60.sh
```

Ver qué falta (por ejemplo, de las referencias):

```bash
$PYTHON physispatial_tools/garnatxa/batch.py status physispatial_tools/garnatxa/plans/ref_yz60.txt --root $RUNS_ROOT/ref_yz60 --per-task 1
```

Analizar cuando terminen:

```bash
$PYTHON physispatial_tools/garnatxa/analyze_battery.py --root $RUNS_ROOT --out bateria_yz60.md --csv-dir bateria_yz60
```

```bash
$PYTHON physispatial_tools/garnatxa/analyze_bench.py --root $RUNS_ROOT/bench_yz60 --validation-root $RUNS_ROOT/validate_fast_yz60 --out rendimiento.md
```

Si `status` dice que faltan simulaciones, relanza sólo esas tareas con la orden que imprime (`sbatch --array=1,2 ...`). Si la validación no se acepta, lanza las variantes (`SOLO=1`, o cada plan con `validate_fast_config.sbatch`) para ver qué opción mueve el frente, y sube `--tissue-depth` o `--front-margin` en `make_plans.py`.

**Tiempo límite.** Una simulación cortada vuelve a empezar desde cero (PhysiCell no se puede reanudar), así que `--time` tiene que cubrir una simulación entera. Medida local orientativa de la configuración rápida (1 hilo, un núcleo): 1,04 s por minuto simulado con 1.872 células y 1,5 GB de memoria. Con dos por núcleo puede ir 1,6 veces más lenta, así que el tope de 30.000 min serían unas 14 h y las 24 h de `validate_fast_config.sbatch` dan margen. Con el código actual (`614b463`) va de 3 a 5 veces más rápido (tabla de `--time`). `validate_solo_1c_yz60.txt` tiene unas 4.000 a 4.800 células con el prisma entero: puede necesitar más de 48 h si no llega pronto al estacionario. Mira la duración prevista en `analyze_bench.py` antes de lanzarlo.

Comprobado aquí sin SLURM: la tarea 0 de un plan pequeño lanza dos simulaciones a la vez que se paran en el estacionario. Al cortar una tarea a mitad (como un apagón), `status` pide relanzar sólo esa tarea, y al relanzarla salta la simulación terminada, aparta la cortada como `.attempt1` y la repite hasta `FINISHED`.

## Experimento E1: horquilla del frente (2-12-2026)

**Por qué.** Con las tres referencias anteriores (C = 1,2e-6, semillas 42, 43 y 44) y seis simulaciones locales, el criterio de estacionario (ventana de 30 estados, 5 %) para en el máximo del frente de las referencias (+2,8 a +8,4 µm frente a la última ventana) y para la configuración rápida mientras su frente todavía retrocede (de 1,4 a 4,4 µm por 1.000 min a los 12.000 min). E1 mide, sin `--stop-at-ss`, adónde llega de verdad la configuración rápida y cuánto tarda.

**Qué.** `plans/long_fast.txt` (lo genera `make_plans.py`): configuración rápida hasta 30.000 min, C = 5e-7 y 1,2e-6, semillas 42 y 43, empezando desde los dos lados del frente que da la ley de `run.py` (L = 111,8 µm, C* = 1,546e-8):

| Simulaciones | Frente inicial (distancia a la fuente) | Prisma |
|---|---|---|
| `long_near_C5e-7_s42`, `_s43` | 338,7 µm (ley menos 50) | 540 µm |
| `long_far_C5e-7_s42`, `_s43` | 438,7 µm (ley más 50) | 640 µm |
| `long_near_C1.2e-6_s42`, `_s43` | 436,5 µm (ley menos 50) | 640 µm |
| `long_far_C1.2e-6_s42`, `_s43` | 536,5 µm (ley más 50) | 740 µm |

Todas con 1.872 células iniciales (tejido compactado de 200 µm) y 1 hilo. Las `long_near` tienen el mismo `config/run.xml` que las de `validate_fast_yz60.txt` con la misma C y semilla (lo comprueba `test_garnatxa.py`). Con 1 hilo la simulación es reproducible (comprobado en local el 2-12-2026: dos simulaciones de 1 hilo de la configuración rápida con C = 1,2e-6 y semilla 42 dan las mismas posiciones y el mismo número de células en los estados de 100 a 500 min; sólo difiere `total_attack_time`, un campo sin inicializar del orden de 1e-312), así que cada `long_near` repite la de la validación rápida hasta su parada y la continúa: mide directamente el sesgo de esa parada.

**Por qué 1 hilo.** Medida local (WSL, Xeon w5-2455X, cada hilo en su núcleo, configuración rápida con C = 1,2e-6, minutos 100 a 500, unas 1.900 a 2.050 células): 0,95 s por minuto simulado con 1 hilo, 0,53 con 2 (1,8 veces más rápido), 0,32 con 4 (2,9 veces) y 0,22 con 8 (4,4 veces); memoria máxima de 1,5 GB en los cuatro casos. Con 4 u 8 hilos E1 acabaría en 3 o 2 h en lugar de 8 a 11 h, pero ocuparía 64 o 128 CPU (con un hilo por núcleo) mientras corre la batería, y con más de 1 hilo la trayectoria ya cambia a los 500 min (2.028, 2.058 y 2.042 células con 2, 4 y 8 hilos frente a 2.046 con 1), así que las `long_near` dejarían de repetir las de la validación rápida.

**Lanzar** (desde la raíz del repositorio en Garnatxa; 8 trabajos de 2 CPU, una simulación por núcleo, 16 CPU):
```bash
sbatch --array=0-7 --time=24:00:00 --job-name=long_fast --export=ALL,PER_TASK=1 physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/long_fast.txt
```
Con 1,0 a 1,3 s por minuto simulado son de 8 a 11 h por simulación; 24 h deja más del doble de margen. Si faltan CPU, la alternativa es dos simulaciones por núcleo (`--array=0-3 --time=36:00:00` sin `PER_TASK=1`: 8 CPU, unas 1,6 veces más lentas).

**Estado y análisis:**
```bash
$PYTHON physispatial_tools/garnatxa/batch.py status physispatial_tools/garnatxa/plans/long_fast.txt --root $RUNS_ROOT/long_fast --per-task 1
$PYTHON -B physispatial_tools/steady_state.py $RUNS_ROOT/long_fast/long_* --csv long_fast.csv --series-dir series_long_fast
```
Lo que hay que mirar: si `long_near` y `long_far` con la misma C acaban a menos de unos 3 µm (si no, el estacionario depende de por dónde se llega), si coinciden con las referencias centradas de `ref_yz60`, cuánto tarda cada lado en llegar y qué regla de parada habría parado cerca del valor final.

## Estudio de rendimiento en un solo nodo (3-12-2026)

**Por qué.** El primer estudio (`bench_yz60`, 1-12-2026) corrió cada combinación en un nodo distinto, y los nodos de Garnatxa tienen CPU distintas: `bench_t1_*` en cn07 (Intel Xeon Gold 6230 a 2,1 GHz), `bench_t2_*` en cn08, `bench_t4_*` en cn02 y cn03 y `bench_t8_*` en cn13 (AMD EPYC 9355). Por eso `analyze_bench.py` daba 8 hilos 14,5 veces más rápido que 1 hilo: mezcla el número de hilos con la CPU. Además, ese estudio es anterior a la desactivación del bucle de contactos de `custom_function` (commit `743d1dd` de `tfm_rafa`), que en local hace la simulación entre 2,3 y 2,6 veces más rápida.

**Qué.** Las mismas 12 simulaciones de `plans/bench_yz60.txt` (configuración rápida, C = 1,2e-6, 2.000 min), todas en un mismo nodo y cada combinación esperando a que acabe la anterior (`--dependency=afterany`), para que no compitan entre ellas: 16 CPU como mucho a la vez. Los resultados van a `$RUNS_ROOT/bench_yz60_<nodo>`, así que `batch.py` no salta las simulaciones por estar ya terminadas en `bench_yz60`. `batch_info.json` guarda ahora el modelo de CPU (`cpu_model`) y el `.out` de cada trabajo lo escribe en la segunda línea.

**Nodos.** SLURM los llama cnNN (`sacct`, `squeue`, `--nodelist`); el nombre de máquina que sale en los `.out` y en `batch_info.json` es osdNN, con el mismo número. Partición `global` (`scontrol show nodes`, 3-12-2026): cn00 a cn08, 2 x 20 núcleos, 80 CPU y 1,3 TB, Intel Xeon Gold 6230 (comprobado en cn07 y cn08); cn09, 2 x 16 núcleos y 64 CPU, modelo desconocido; cn12 y cn13, 2 x 32 núcleos, 128 CPU y 732 GB, AMD EPYC 9354 y 9355. El `sinfo` del nodo de acceso es un envoltorio que falla con `-N` y `-o`; usa `scontrol show nodes`. CPU de un nodo: `srun -p global --qos=medium -w cnNN -t 00:02:00 -n 1 -c 1 grep -m1 "model name" /proc/cpuinfo`.

**Antes.** Actualizar la copia con `git pull` (sin trabajos en marcha) y compilar con `build_prism.sh`.

**Lanzar** (desde la raíz del repositorio en Garnatxa), una cadena en un nodo Intel y otra en un nodo AMD; pueden correr a la vez (32 CPU como mucho):
```bash
NODE=cn08 CHAIN=1 bash physispatial_tools/garnatxa/submit_bench.sh
NODE=cn12 CHAIN=1 bash physispatial_tools/garnatxa/submit_bench.sh
```
`CHAIN=1` sin `NODE` da error y no lanza nada: sin nodo fijo, cada combinación caería en un nodo distinto.
Duración: las ocho combinaciones del primer estudio sumaron 5,6 h en nodos mezclados; con el código nuevo deberían quedar en unas 2,5 h o menos, más la espera en cola del nodo. Cada trabajo tiene 4 h de límite. Otros usuarios pueden compartir el nodo; para una medida más limpia, `SBATCH_EXTRA=--exclusive` reserva el nodo entero, pero cuenta todas sus CPU en el límite de 200 por usuario.

**Analizar**, con las horas por simulación para 15.000, 20.000 y 30.000 min simulados (20.000: la duración fija T de la ruta B, decidida el 4-12-2026; 30.000: las réplicas del bloque B1 y el piloto), escaladas con `--cells` a las 2.016 células iniciales del tejido de θ_ref (las simulaciones del estudio empiezan con 1.872), la QoS en la que irá la producción y su tiempo máximo por trabajo (`--max-wall`, en horas). Según la documentación de Garnatxa (garnatxadoc.uv.es, 3-12-2026), `short` permite 24 h por trabajo y 200 CPU por usuario, sumando todas las QoS (se comprueba con `sacctmgr show qos short`):
```bash
$PYTHON physispatial_tools/garnatxa/analyze_bench.py --root $RUNS_ROOT/bench_yz60_cn08 --minutes 15000 20000 30000 --cells 2016 --qos short --max-wall 24 --out rendimiento_cn08.md
$PYTHON physispatial_tools/garnatxa/analyze_bench.py --root $RUNS_ROOT/bench_yz60_cn12 --minutes 15000 20000 30000 --cells 2016 --qos short --max-wall 24 --out rendimiento_cn12.md
```
La primera línea del informe dice el nodo y la CPU; si sale un AVISO de varios nodos, la cadena no se ha quedado en un solo nodo. Para cada duración da los segundos por minuto simulado, las horas por simulación, el `--time` recomendado (1,5 veces la duración, en horas enteras) y si cabe en `--max-wall`, y las simulaciones al día con `--cpu-limit` CPU a la vez (200 por defecto); sólo recomienda combinaciones que caben. `--validation-root $RUNS_ROOT/validate_fast_yz60` añade la duración media de las paradas en el estacionario (14.833 min, hechas con el código anterior). La extrapolación supone la misma velocidad que en los 2.000 min medidos.

## Prueba de arranque en caliente (3-12-2026)

**Por qué.** Para decidir entre la ruta A del ABC (empezar cada simulación con el tejido final de una simulación vecina) y la ruta B (tiempo fijo): ¿un tejido ya relajado se ajusta a un cambio de parámetros más deprisa que un tejido compactado, y llega al mismo d_min?

**Qué.** `plans/hot_start.txt` (lo genera `make_plans.py`), 12 simulaciones de 1 hilo, 30.000 min, sin `--stop-at-ss`, todas en el prisma de 640 µm (dominio en x de -180 a 580 µm, el de `long_near_C1.2e-6`):

| Simulaciones | Tejido inicial | C |
|---|---|---|
| `hot_C<C>_s42`, `hot_C<C>_s43` | células vivas de `long_near_C1.2e-6_s42` y `_s43` a los 30.000 min (1.245 y 1.216 células), en `plans/tissues/` | 1e-6, 1,2e-6, 1,5e-6 |
| `cold_C<C>_s42`, `cold_C<C>_s43` | compactado con el frente 50 µm más cerca de la fuente que la ley (2.016, 1.872 y 1.728 células) | 1e-6, 1,2e-6, 1,5e-6 |

C = 1,2e-6 en `hot` es el control: mide si el reinicio por sí solo mueve el frente, porque `--cells-file` sólo pasa posiciones y tipo (la red booleana, el compromiso de muerte y el volumen empiezan de cero). C = 1e-6 y 1,5e-6 mueven el frente de la ley unos 20 µm hacia la fuente y unos 25 µm hacia atrás, del orden de un paso entre partículas del ABC. `cold_C1.2e-6_s42` y `_s43` tienen el mismo `config/run.xml` y las mismas entradas que `long_near_C1.2e-6_s42` y `_s43`: con el mismo ejecutable repiten esas simulaciones estado a estado. La tanda del 3-12-2026 corrió con el ejecutable de `88294fe`, el mismo de `long_fast`, `validate_fast_yz60` y `ref_yz60`, así que se puede comparar con ellas estado a estado; con un ejecutable posterior (`743d1dd`, `614b463`) sólo se puede comparar estadísticamente. Los tejidos son las células vivas de esas simulaciones a los 30.000 min, en el formato de `--cells-file` (posición y tipo). Comprobado en local: 100 min de `hot_C1.2e-6_s42` cargan las 1.245 células, sin ninguna fuera del tubo y con un desplazamiento máximo de 9,5 µm.

**Lanzar** (desde la raíz del repositorio en Garnatxa, porque las rutas de `--cells-file` son relativas a ella; 6 trabajos de 2 CPU con dos simulaciones por núcleo, 12 CPU):
```bash
sbatch --array=0-5 --job-name=hot_start physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/hot_start.txt
```
Con el ejecutable de `88294fe` (sin el arreglo de la búsqueda de vecinas) y dos simulaciones por núcleo: de 8 a 12 h en un nodo EPYC (cn11 a cn13) y hasta unas 22 h en un Xeon (cn00 a cn08), justo por debajo de las 24 h de `validate_fast_config.sbatch`; si cae en un Xeon, mejor `--time=36:00:00`. Con el arreglo, unas 2,3 a 2,6 veces menos.

**Estado y análisis:**
```bash
$PYTHON physispatial_tools/garnatxa/batch.py status physispatial_tools/garnatxa/plans/hot_start.txt --root $RUNS_ROOT/hot_start
$PYTHON -B physispatial_tools/steady_state.py $RUNS_ROOT/hot_start/* --csv hot_start.csv --series-dir series_hot_start
```
Lo que hay que mirar: si `hot` y `cold` con la misma C y semilla acaban en el mismo d_min (a menos de unos 3 µm), cuánto tarda cada una en quedarse quieta, y cuánto se mueve el control `hot_C1.2e-6` por el reinicio.

## Piloto de la ruta B con el código nuevo (4-12-2026)

**Por qué.** Antes de lanzar el ABC con la ruta B (tiempo fijo, T = 20.000 min) y el código nuevo (`614b463`), comprobar: (a) que el código nuevo da en el θ de referencia el mismo d_min, estadísticamente, que el anterior; (b) que a T = 20.000 min el frente ya está estabilizado también en los extremos del rango que admite el prisma; (c) que colocar el tejido con C* = 0,145·θ_d funciona.

**Qué.** `plans/pilot_route_b.txt` (lo genera `make_plans.py`), 10 simulaciones de la configuración rápida, C = 1,2e-6, sin `--stop-at-ss`, 30.000 min (se lee a 20.000 y a 30.000), 1 hilo, semillas 42 y 43:

| Simulaciones | Cambio | Frente de la ley | Frente inicial | Prisma |
|---|---|---|---|---|
| `pilot_ref_s42`, `_s43` | ninguno: mismo manifest que `long_near_C1.2e-6` (lo comprueba `test_garnatxa.py`) | 486,5 µm | 436,5 µm | 640 µm |
| `pilot_D115_*` | D = 115 (λ = 33,9 µm), `--c-star 1.45e-8` | 149,8 µm | 99,8 µm | 300 µm |
| `pilot_D3600_*` | D = 3.600 (λ = 189,7 µm), `--c-star 1.45e-8` | 837,9 µm | 787,9 µm | 1.000 µm |
| `pilot_hm2.2e-6_*` | θ_d = 2,2e-6, `--c-star 3.19e-7` | 148,1 µm | 98,1 µm | 300 µm |
| `pilot_hm4.5e-9_*` | θ_d = 4,5e-9, `--c-star 6.525e-10` | 840,4 µm | 790,4 µm | 1.000 µm |

El extremo lejano queda en unos 840 µm porque con `--tissue-depth 200` el prisma no puede pasar de 1.000 µm. Comprobado en local: 100 min de los cuatro extremos cargan todas las células, sin ninguna fuera del tubo, con las fuentes a C.

**Lanzar** (desde la raíz del repositorio en Garnatxa; 5 trabajos de 2 CPU con dos simulaciones por núcleo, 10 CPU, QoS `medium`):
```bash
sbatch --array=0-4 --time=36:00:00 --job-name=pilot_route_b physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/pilot_route_b.txt
```
`--time=36:00:00` porque cuando se lanzó (4-12-2026) la velocidad del código nuevo en Garnatxa aún no estaba medida: con el código anterior, 30.000 min con dos por núcleo podían pasar de 20 h en un Xeon. Con el código actual bastan 9 h (tabla de `--time`).

**Antes de analizar**, comprobar en el `run_manifest.json` de cada simulación que `executable_sha256` no es el del código anterior (`ed18112e251e…`).

## Bloque B1: 40 réplicas en θ_ref (4-12-2026)

**Qué.** `plans/b1_ref_replicas.txt` (lo genera `make_plans.py`): 40 simulaciones `b1_ref_s101` a `b1_ref_s140` en θ_ref (D = 1.250, k = 0,1, θ_d = 1e-7, Hill 2, `apoptosis_rate` 6e-5, C = 1,2e-6), con la configuración rápida exactamente como la usará el ABC: los cuatro parámetros explícitos, `--initial-tissue compact --tissue-front-from-law --c-star 1.45e-08 --tissue-depth 200` (C* = 0,145·θ_d, la regla del ABC), 1 hilo, guardado cada 100 min, `--drug-time 0 --no-svg`, sin `--stop-at-ss`, hasta 30.000 min. Frente inicial a 443,7 µm, prisma de 660 µm, 2.016 células iniciales. Semillas de 101 a 140, distintas de 42, 43 y 44 (las de `ref_yz60`, `long_fast`, `hot_start` y el piloto): ninguna réplica repite una simulación ya hecha. La semilla cambia la dinámica y la pequeña perturbación (1 µm) del tejido compactado.

**Lanzar** (desde la raíz del repositorio en Garnatxa; 20 trabajos de 2 CPU con dos simulaciones por núcleo, 40 CPU, QoS `medium`; el `--exclude=cn08,cn12` sólo hacía falta el 4-12-2026, mientras corría el estudio de rendimiento):
```bash
sbatch --array=0-19 --time=36:00:00 --exclude=cn08,cn12 --job-name=b1_ref physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/b1_ref_replicas.txt
```

**Resúmenes por réplica** (una fila por simulación, CSV; con `steady_state.py`, que tiene `--until`, `--e2-csv` y `--drug-csv` desde el commit `7e52f4a`):
```bash
# Ruta B: la ventana que acaba a los 20.000 min (d_min, células vivas, conteos por columna con media y desviación típica, y perfil de drug_A por columna con P)
$PYTHON -B physispatial_tools/steady_state.py $RUNS_ROOT/b1_ref_replicas/b1_ref_s* --until 20000 --csv b1_resumen_T20000.csv --counts-csv b1_conteos_T20000.csv --drug-csv b1_farmaco_T20000.csv
# Hasta 30.000 min: criterio E2, d_min a 20.000 y 30.000 y la deriva de 20.000 a 30.000 de cada réplica (equivalencia del conjunto), y las series
$PYTHON -B physispatial_tools/steady_state.py $RUNS_ROOT/b1_ref_replicas/b1_ref_s* --csv b1_resumen_T30000.csv --e2-csv b1_e2.csv --series-dir series_b1
```
Antes de analizar, comprobar en el `run_manifest.json` de cada réplica que `executable_sha256` no es el del código anterior (`ed18112e251e…`).

## Esquina λ = 140 µm del rango previsto de los parámetros (4-12-2026)

**Por qué.** El piloto de la ruta B validó λ hasta 111,8 µm. Con λ = 189,7 µm falló: el tejido se va eliminando hacia la tapa del prisma. El rango previsto de λ llega a 140 µm. Con θ_d = 10^-7,5 es la esquina más lejana: frente de la ley a 779,4 µm y prisma de 940 µm. Según el campo del fármaco calculado sin células, en esa esquina el campo es más plano en el frente que en θ_ref (longitud local de decaimiento de unos 159 µm, frente a 117 µm), y el frente podría tardar más en asentarse.

**Qué.** `plans/corner_lambda140.txt` (lo genera `make_plans.py`): 2 simulaciones, `corner_l140_s42` y `corner_l140_s43`. Usan la configuración del ABC, como el bloque B1, salvo en estos valores:
- D = 1.565,248 y k = 0,07985957, que dan λ = 140 µm con s = s_ref = √125;
- θ_d = 3,162278e-8;
- `--c-star 4.585303e-09`, es decir, 0,145·θ_d.

El resto: 200 µm de tejido (2.016 células), C = 1,2e-6, 1 hilo, hasta 30.000 min y sin `--stop-at-ss`.

Opcional: `plans/corner_lambda140_depth260.txt`, lo mismo con `--tissue-depth 260`. Es el máximo que cabe con ese frente: prisma de 1.000 µm y 2.448 células. Sirve para ver si alejar la tapa cambia el frente.

Comprobado en local con 100 min de la semilla 42 de cada plan:
- se cargan todas las células;
- ninguna queda fuera del tubo;
- desplazamiento máximo de 9 a 10 µm;
- los 100 vóxeles de la placa están a C;
- d_min inicial de 729,6 y 729,8 µm, igual al frente inicial (729,4 µm).

**Lanzar** desde la raíz del repositorio en Garnatxa: 1 trabajo de 2 CPU con dos simulaciones por núcleo, QoS `short`:
```bash
sbatch --array=0 --qos=short --time=14:00:00 --job-name=corner_l140 physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/corner_lambda140.txt
```
Opcional:
```bash
sbatch --array=0 --qos=short --time=14:00:00 --job-name=corner_l140_dep260 physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/corner_lambda140_depth260.txt
```

**Por qué `--time=14:00:00`.** Sale del ajuste del coste del piloto (código `614b463`, AMD EPYC 9355, dos por núcleo): s por minuto simulado = 0,044 + 0,286·(células vivas medias/1.000) + 0,066·(prisma/1.000 µm).
- En el peor caso, que el tejido no pierda ninguna célula, serían 5,7 h (200 µm) y 6,8 h (260 µm) en un EPYC.
- En un Xeon (cn00 a cn08), con el factor de 1,24 medido con el código nuevo (estudio de rendimiento en un solo nodo, 4-12-2026), serían 7,1 h y 8,4 h.
- 14 h es 1,5 veces el peor caso, dentro de las 24 h de `short`.

**Analizar** igual que el piloto. Antes, comprobar en el `run_manifest.json` que `executable_sha256` no es el del código anterior (`ed18112e…`).
```bash
$PYTHON -B physispatial_tools/steady_state.py $RUNS_ROOT/corner_lambda140/corner_l140_s* --until 20000 --csv corner_resumen_T20000.csv --counts-csv corner_conteos_T20000.csv --drug-csv corner_farmaco_T20000.csv
$PYTHON -B physispatial_tools/steady_state.py $RUNS_ROOT/corner_lambda140/corner_l140_s* --csv corner_resumen_T30000.csv --e2-csv corner_e2.csv --series-dir series_corner
```

## Resto del bloque 1: θ_A y θ_B (4-12-2026)

**Qué.** Dos planes que genera `make_plans.py`. Usan la configuración del ABC de B1, salvo λ (D = λ·s, k = s/λ, `--c-star` = 0,145·θ_d):

| Plan | Simulaciones | θ | Hasta | Semillas |
|---|---|---|---|---|
| `plans/b1_A_replicas.txt` | `b1_A_s201` a `b1_A_s240` (40) | λ = 40 µm, s = √125, θ_d = 1e-7 (D = 447,2136, k = 0,2795085; ley a 176,6 µm, prisma de 340 µm) | 30.000 min | 201 a 240 |
| `plans/b1_B_replicas.txt` | `b1_B_s301` a `b1_B_s340` (40) | λ = 140 µm, s = √125, θ_d = 1e-7 (D = 1.565,248, k = 0,07985957; ley a 618,2 µm, prisma de 780 µm) | 30.000 min | 301 a 340 |

- **Semillas:** un bloque de cien por grupo. Así ninguna simulación del ABC comparte semilla con otra ni con las ya hechas: 42 a 44 (`ref_yz60`, `long_fast`, `hot_start`, el piloto y la esquina) y 101 a 140 (B1). Las de 401 a 480 quedan para el diseño de la semana 4.
- **Comprobaciones de `test_garnatxa.py`:** `run.py` acepta las 80 líneas; θ_A y θ_B son iguales que B1 salvo D, k y la semilla; las 120 semillas del ABC (B1, θ_A y θ_B) son distintas y nuevas.

**El diseño de la semana 4 está en su propia sección, al final.** Con s alto, BioFVM deja el campo del fármaco hasta un 30 % por debajo del continuo, porque aplica las condiciones de Dirichlet de la placa entre los barridos del solver (sección siguiente). θ_A y θ_B, con s = s_ref, no están afectados.

**Lanzar** desde la raíz del repositorio en Garnatxa: 40 trabajos de 2 CPU con dos simulaciones por núcleo, 80 CPU en total. Todos en QoS `short`:
```bash
sbatch --array=0-19 --qos=short --time=11:00:00 --job-name=b1_A physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/b1_A_replicas.txt
sbatch --array=0-19 --qos=short --time=11:00:00 --job-name=b1_B physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/b1_B_replicas.txt
```

**Por qué esos `--time`.** Salen del ajuste del coste del piloto (código `614b463`, AMD EPYC 9355, dos por núcleo): s por minuto simulado = 0,044 + 0,286·(células vivas medias/1.000) + 0,066·(prisma/1.000 µm). Para los Xeon se usa el factor de 1,24 medido con el código nuevo. En el peor caso, que el tejido no pierda ninguna célula:

| Plan | En un EPYC | En un Xeon | `--time` |
|---|---|---|---|
| θ_A | 5,4 h | 6,6 h | 11 h |
| θ_B | 5,6 h | 6,9 h | 11 h |

El `--time` es 1,5 veces el peor caso en un Xeon. Si hay otros trabajos del usuario en marcha y se pasa de 200 CPU, los que sobran esperan en la cola (QOSMaxCpuPerUserLimit); no fallan.

**Analizar.** Antes, comprobar en el `run_manifest.json` que `executable_sha256` es el de `614b463` (f0fcd57599af en Garnatxa). Después, lo mismo que B1 con `steady_state.py` (commit `7e52f4a`).

## Validación de la compensación del sesgo de BioFVM (4-12-2026)

**Por qué.** BioFVM impone las condiciones de Dirichlet de la placa de fuentes entre los barridos x, y, z de su solver LOD. Dentro de cada barrido, la placa pierde fármaco, y el campo estacionario queda multiplicado por un factor f(D, k) < 1: 0,9856 en θ_ref y unos 0,70 con s = s_ref·10^1,5.

**La compensación elegida:** multiplicar C y C* por f(θ_ref)/f(θ). Así el campo de cada θ tiene el mismo factor que θ_ref, y la ley coloca el tejido igual.

**Qué se comprueba.** `plans/comp_validation.txt` (lo genera `make_plans.py`) tiene 4 simulaciones:
- `comp_l40_s42` y `comp_l40_s43`: λ = 40 µm, compensadas con C = 1,546067e-6 y C* = 1,868164e-8;
- `comp_l140_s42` y `comp_l140_s43`: λ = 140 µm, compensadas con C = 1,682034e-6 y C* = 2,032458e-8.

Todas con s = s_ref·10^1,5 = 353,55, θ_d = 1e-7, hasta 30.000 min, y lo demás como θ_A y θ_B. Sólo se diferencian de θ_A y θ_B en s, así que, compensadas, deberían dar el mismo frente que sus 40 réplicas; sin compensar quedarían a -10 y -47 µm. `test_garnatxa.py` comprueba que C y C* llevan el mismo factor y que la geometría es la de θ_A y θ_B.

**Lanzar** desde la raíz del repositorio en Garnatxa: 2 trabajos de 2 CPU con dos simulaciones por núcleo, QoS `short`, con el `RUNS_ROOT` por defecto, junto a θ_A y θ_B:
```bash
sbatch --array=0-1 --qos=short --time=11:00:00 --job-name=comp_val physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/comp_validation.txt
```

## Diseño de la semana 4: 80 θ con s ≤ s_ref (5-12-2026)

**Por qué con s ≤ s_ref.** La validación de la compensación del sesgo de BioFVM (sección anterior) no pasó el criterio que se fijó antes de lanzarla. Por eso el diseño usa la opción (a): s de s_ref·10^-1,5 a s_ref, sin compensación. En ese rango el sesgo es como mucho el de θ_ref: f de 0,985 a 0,9995.

**Qué.** `plans/w4_lhs_design.txt` (lo genera `make_plans.py`): 80 θ, de `w4_001_s401` a `w4_080_s480`, por hipercubo latino en escala log. De 200 candidatos, se queda con el de mayor distancia mínima entre puntos (semilla fija).
- λ de 34 a 140 µm, s de 0,354 a 11,18 y θ_d de 3,16e-8 a 3,16e-7.
- Una réplica por θ, hasta 20.000 min.
- Configuración del ABC de B1: C = 1,2e-6, C* = 0,145·θ_d y 200 µm de tejido.

Resultado del diseño:
- D va de 16,2 a 1.213 µm²/min y k, de 0,0037 a 0,265 1/min.
- El frente de la ley queda de 129 a 704 µm.
- Los θ están en `plans/w4_lhs_design_thetas.csv`.

`test_garnatxa.py` comprueba:
- que cada eje tiene un punto en cada uno de los 80 tramos;
- que el CSV coincide con lo que recibe `run.py`;
- que las 200 semillas del ABC (B1, θ_A, θ_B y el diseño) son distintas y nuevas.

**La compensación no se aceptó** (validación ampliada, decisión del 8-12-2026), así que el diseño se queda con s ≤ s_ref. `make_plans.py` conserva la variante compensada (`PLANS_W4_VARIANT=compensated`: los mismos 80 puntos con s hasta s_ref·10^1,5, y C y C* multiplicados por F_REF/f(θ)), pero necesita `dirichlet_bias.py`, que no está en el repositorio.

**Lanzar** desde la raíz de la copia del repositorio (`$REPO`), con `REPO`, `PYTHON` y `RUNS_ROOT` en el entorno (paso 2 de "Antes de lanzar"). Son 40 trabajos de 2 CPU con dos simulaciones por núcleo (80 CPU), en QoS `short`:
```bash
sbatch --array=0-39 --qos=short --time=11:00:00 --job-name=w4_lhs physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/w4_lhs_design.txt
```
**Por qué `--time=11:00:00`.** Es el tiempo para trabajos de dos simulaciones de 20.000 min, sacado del coste medido en producción con los nodos llenos (análisis de coste del bloque 1, fuera del repositorio): θ_A tardó en los Xeon una media de 6,5 h por simulación de 20.000 min, y hasta 7,3 h. Con 7 h se habrían cortado trabajos. Para 30.000 min, `--time=15:00:00`.


## Ampliación de la validación de la compensación (5-12-2026)

**Qué.** `plans/comp_validation_ext.txt` (lo genera `make_plans.py`): 16 simulaciones con la misma configuración que `comp_validation.txt`.
- `comp_l40_s601` a `comp_l40_s608` (λ = 40 µm);
- `comp_l140_s611` a `comp_l140_s618` (λ = 140 µm).

En todas: s = s_ref·10^1,5, θ_d = 1e-7, C y C* compensados y hasta 30.000 min. Con las dos de `comp_validation.txt` son 10 por configuración. `test_garnatxa.py` comprueba que son iguales que las de `comp_validation.txt` salvo la semilla, y que sus semillas no las usa ninguna otra simulación.

Si el plan aún no está en el repositorio, se copia a mano a `physispatial_tools/garnatxa/plans/` del clon; queda sin seguimiento y hay que borrarlo antes del `git pull` que lo añada.

**Lanzar** desde la raíz de la copia del repositorio (`$REPO`), con `REPO`, `PYTHON` y `RUNS_ROOT` en el entorno (paso 2 de "Antes de lanzar"). Son 8 trabajos de 2 CPU con dos simulaciones por núcleo (16 CPU), en QoS `short`, y `--time=15:00:00` porque son 30.000 min:
```bash
sbatch --array=0-7 --qos=short --time=15:00:00 --job-name=comp_val_ext physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/comp_validation_ext.txt
```
Los resultados quedan en `$RUNS_ROOT/comp_validation_ext`. El criterio de decisión está escrito antes de lanzar, fuera del repositorio.

## Poda de la salida del banco (`--keep-last`, decidida el 7-12-2026)

Para que el banco del ABC quepa en el disco compartido, cada simulación del banco guarda sólo la ventana de 30 estados que acaba en T y el microentorno del último estado: unos 50 MB en lugar de 400 a 500 MB. La activa la opción `--keep-last 30` en la línea del plan; es una opción de `batch.py`, que la quita antes de llamar a `run.py`. Ningún plan del bloque 1, del diseño ni de las validaciones la lleva (lo comprueba `test_garnatxa.py`).

- **Cuándo:** al acabar la simulación, sólo si está en `FINISHED`, llegó a `max_time` y están los 30 últimos estados (`.xml` y `_cells.mat`) y el `_microenvironment0.mat` del último. Si falla, se corta o le falta algo de la ventana, no se borra nada (y queda `"pruned": false` en `batch_info.json`).
- **Qué borra**, sólo dentro de `output/` y por patrones explícitos: los estados anteriores, los demás `_microenvironment0.mat`, `*_graph.txt`, `*_boolean_intracellular.csv`, `*.svg`, `initial_*` y `final_*` (el mismo estado que el último). Se quedan los metadatos pequeños (`PhysiCell_settings.xml`, `dictionaries.txt`, `rules.*`...) y todo lo que está fuera de `output/` (`config/`, `run_manifest.json`, `batch_info.json`, `simulation.log`). Lo guardado y lo borrado queda en `pruned.json`.
- **Después:** `$PYTHON physispatial_tools/garnatxa/batch.py prune PLAN --root $RUNS_ROOT/<plan> [--dry-run]` poda las simulaciones terminadas de las líneas con `--keep-last` que aún no lo estén (no repite nada). `batch.py status` marca las podadas.
- **El 5 % que se guarda entero:** `plans/bank.py` (`choose_keep_all`) elige el 5 % de los θ del banco con una semilla fija (`BANK_KEEP_SEED`); sus réplicas van sin `--keep-last` y el CSV de θ lleva la columna `keep_all`. `bank_lines` admite un número de réplicas distinto por θ. El plan del banco lo generará `make_plans.py` cuando se conozca m* (D1).
- **Los 500 θ con 4 réplicas** (decidido el 7-12-2026): si m* = 2, `replicas_per_theta` elige 500 θ del banco con otra semilla fija (`BANK_M4_SEED`, distinta de `BANK_KEEP_SEED`) y les da 4 réplicas, para el punto m = 4 del barrido en m; el resto lleva 2. Si m* = 4, todos llevan 4 y no hay subconjunto. El CSV de θ lleva la columna `n_replicas` (`with_bank_columns`). Las dos elecciones son independientes y pueden solaparse: un θ puede guardarse entero y llevar 4 réplicas. Con 1.200 θ, por ejemplo, coinciden 23 de los 60 que se guardan enteros (al azar se esperan 25).
- **Análisis con la salida podada** (comprobado con cuatro réplicas de θ_ref cortadas a 20.000 min y podadas): `steady_state.py --until 20000 --counts-csv --drug-csv` y `replicate_noise.py replicas` dan los mismos resúmenes del ABC, conteos, variabilidad y suelo de ruido que con la salida completa. El perfil del fármaco usa sólo el último estado, con una diferencia relativa de 5e-5 como mucho. Cambian, como es lógico, las columnas que miran la serie entera (`n_states`, `initial_live_cells`, `minimum_live_cells`, `net_change_pct`, `first_ss_time`, `sustained_ss_time`) y `mean_live` de `cost.csv`, que sale de la ventana: para el coste, usar los agentes de `simulation.log`. La etiqueta E2 (`--e2-csv`) necesita 100 estados y no se puede calcular.

## Ruido de log d_min frente a θ_d (9-12-2026)

**Qué.** `plans/b1_thetad_replicas.txt` (lo genera `make_plans.py`, `THETAD`) tiene 60 simulaciones con λ = 111,8 µm y s = s_ref, como θ_ref (D = 1.250, k = 0,1):
- `b1_tdlo_s701` a `s730`, con θ_d = 10^-7,5 (frente de la ley a 622 µm, prisma de 780 µm);
- `b1_tdhi_s731` a `s760`, con θ_d = 10^-6,5 (frente de la ley a 365 µm, prisma de 520 µm).

En todas: C = 1,2e-6, C* = 0,145·θ_d, la configuración del ABC de B1 y hasta 20.000 min. Con las 40 réplicas de θ_ref en el centro, dicen si el ruido de log d_min cambia con θ_d. `test_garnatxa.py` comprueba que son θ_ref salvo θ_d (y lo que depende del frente) y que sus semillas son nuevas.

**Lanzar** desde la raíz de la copia del repositorio (`$REPO`), con `REPO`, `PYTHON` y `RUNS_ROOT` en el entorno (paso 2 de "Antes de lanzar"). Son 30 trabajos de 2 CPU con dos simulaciones por núcleo (60 CPU), en QoS `short`, con el `--time` de las simulaciones de 20.000 min:
```bash
sbatch --array=0-29 --qos=short --time=11:00:00 --job-name=b1_thetad physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/b1_thetad_replicas.txt
```
Si el plan aún no está en el repositorio, se copia a mano a `physispatial_tools/garnatxa/plans/` del clon. Queda sin seguimiento y hay que borrarlo antes del `git pull` que lo añada.
