#!/bin/bash
# Lanza las ocho combinaciones del estudio de rendimiento (tarea 4.1): 1, 2, 4 y 8 hilos x 1 o 2
# simulaciones por núcleo, cada una en su trabajo con 2·hilos CPU. En total 60 CPU a la vez como mucho (2·(2+4+8+16)).
# Uso (desde la raíz del repositorio en Garnatxa):  bash physispatial_tools/garnatxa/submit_bench.sh
# Si alguna se corta, vuelve a lanzar este script: las simulaciones terminadas se saltan.
# Después:  $PYTHON physispatial_tools/garnatxa/analyze_bench.py --root $RUNS_ROOT/bench_yz60 --validation-root $RUNS_ROOT/validate_fast_yz60
# La partición (global) y la QoS (medium) ya están en los .sbatch; SBATCH_EXTRA sirve para cambiarlas o añadir opciones.
#
# En un solo nodo (para que las diferencias entre combinaciones sean sólo de hilos, no de CPU: Garnatxa mezcla nodos
# Intel Xeon Gold 6230 y AMD EPYC 9354/9355), una combinación detrás de otra para que no compitan entre ellas:
#   NODE=cn12 CHAIN=1 bash physispatial_tools/garnatxa/submit_bench.sh
# Los resultados van a $RUNS_ROOT/bench_yz60_cn12 (BENCH_TAG, por defecto el nombre del nodo), no a bench_yz60.
# Después:  $PYTHON physispatial_tools/garnatxa/analyze_bench.py --root $RUNS_ROOT/bench_yz60_cn12 --validation-root $RUNS_ROOT/validate_fast_yz60
set -euo pipefail
SBATCH_EXTRA="${SBATCH_EXTRA:-}"   # opciones extra de sbatch para todos los trabajos (vacío: ninguna)
SBATCH="${SBATCH:-sbatch}"         # para probar sin SLURM: SBATCH=echo
NODE="${NODE:-}"                   # nodo de SLURM para las ocho combinaciones (sbatch --nodelist); vacío: donde toque
CHAIN="${CHAIN:-0}"                # 1: cada combinación espera a que acabe la anterior (--dependency=afterany); exige NODE
export BENCH_TAG="${BENCH_TAG:-$NODE}"  # sufijo de la carpeta de resultados: $RUNS_ROOT/bench_yz60_<BENCH_TAG> (vacío: bench_yz60)
here="$(cd "$(dirname "$0")" && pwd)"
if [ "$CHAIN" = 1 ] && [ -z "$NODE" ]; then
  # Sin nodo fijo, cada combinación caería en un nodo distinto y se volverían a mezclar CPU Intel y AMD.
  echo "ERROR: CHAIN=1 necesita NODE=cnNN (el nodo de SLURM donde correrán las ocho combinaciones)" >&2; exit 2
fi
node_opt="";[ -n "$NODE" ] && node_opt="--nodelist=$NODE"
prev=""
for threads in 1 2 4 8; do
  for per_core in 1 2; do
    dep="";[ -n "$prev" ] && dep="--dependency=afterany:$prev"
    if [ "$CHAIN" = 1 ]; then
      # shellcheck disable=SC2086
      out=$($SBATCH $SBATCH_EXTRA $node_opt $dep --parsable --cpus-per-task=$((2*threads)) --job-name="bench_t${threads}_k${per_core}" "$here/bench_threads.sbatch" "$threads" "$per_core")
      echo "$out";prev=${out%%;*};[[ $prev =~ ^[0-9]+$ ]] || prev=PREV_JOBID   # en seco (SBATCH=echo) no hay número de trabajo
    else
      # shellcheck disable=SC2086
      $SBATCH $SBATCH_EXTRA $node_opt --cpus-per-task=$((2*threads)) --job-name="bench_t${threads}_k${per_core}" "$here/bench_threads.sbatch" "$threads" "$per_core"
    fi
  done
done
