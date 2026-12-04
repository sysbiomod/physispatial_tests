#!/bin/bash
#SBATCH --job-name=bench_threads
#SBATCH --partition=global
#SBATCH --qos=medium
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%j.out
# Una combinación del estudio de rendimiento (tarea 4.1): HILOS por simulación y SIMS_POR_NUCLEO (1 o 2).
# El trabajo pide 2·HILOS CPU (HILOS núcleos enteros):
#   1 simulación por núcleo:   una simulación de HILOS hilos, un hilo en cada núcleo;
#   2 simulaciones por núcleo: dos simulaciones de HILOS hilos a la vez, que comparten los mismos núcleos.
# Las ocho combinaciones (1, 2, 4, 8 hilos x 1, 2 por núcleo) las lanza submit_bench.sh; el análisis,
# analyze_bench.py. Cada simulación: configuración rápida con C = 1,2e-6, 2.000 min simulados (plans/bench_yz60.txt, dominio centrado).
# Uso directo:  sbatch --cpus-per-task=$((2*HILOS)) bench_threads.sbatch HILOS SIMS_POR_NUCLEO
# Resultados en $RUNS_ROOT/bench_yz60, o en $RUNS_ROOT/bench_yz60_<BENCH_TAG> si BENCH_TAG tiene valor (submit_bench.sh
# lo pone al nombre del nodo con NODE=...), para repetir el estudio sin que batch.py salte las ya terminadas.
# Partición global y QoS medium, como en los lanzamientos de referencia (sin cuenta); se pueden cambiar con sbatch --partition=... --qos=...
set -euo pipefail
# --------------------------- Variables ---------------------------
REPO="${REPO:-$HOME/physispatial_tests}"   # copia del repositorio en Garnatxa (git clone)
MODULE_COMMANDS="${MODULE_COMMANDS-module swap gnu9/9.4.0 gnu14/14.2.0}"  # comandos de módulos; por defecto, GCC 14.2 en lugar del GCC 9.4 del sistema
MODULES="${MODULES:-}"                      # módulos adicionales con module load: ninguno (el Python es el entorno virtual de abajo)
PYTHON="${PYTHON:-$HOME/venv_physispatial/bin/python}"  # Python con numpy y scipy: entorno virtual (README.md, "Antes de lanzar")
RUNS_ROOT="${RUNS_ROOT:-$HOME/physispatial_runs}"  # ejecuciones, fuera de la copia del repositorio
PLAN="${PLAN:-$REPO/physispatial_tools/garnatxa/plans/bench_yz60.txt}"
BENCH_TAG="${BENCH_TAG:-}"                  # sufijo de la carpeta de resultados (vacío: bench_yz60)
# -----------------------------------------------------------------------------
threads="${1:?HILOS}";per_core="${2:?SIMS_POR_NUCLEO}"
source "$REPO/physispatial_tools/garnatxa/common.sh"
load_environment
job_header
if [ "${SLURM_CPUS_PER_TASK:-$((2*threads))}" != "$((2*threads))" ]; then
  echo "AVISO: el trabajo tiene ${SLURM_CPUS_PER_TASK} CPU y la combinación pide $((2*threads)); lánzalo con --cpus-per-task=$((2*threads))"
fi
build_prism "${SLURM_CPUS_PER_TASK:-2}" > /dev/null
for i in $(seq 1 "$per_core"); do
  BATCH_CONCURRENT="$per_core" OMP_NUM_THREADS="$threads" "$PYTHON" -B "$REPO/physispatial_tools/garnatxa/batch.py" run "$PLAN" \
    --root "$RUNS_ROOT/bench_yz60${BENCH_TAG:+_$BENCH_TAG}" --name "bench_t${threads}_k${per_core}_$i" &
done
fail=0
for job in $(jobs -p); do wait "$job" || fail=1; done
exit $fail
