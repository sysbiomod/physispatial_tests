#!/bin/bash
# Lanza a la vez, en paralelo, la batería que repite lo necesario con el dominio centrado (sólo simulaciones sin el
# frente torcido; el dominio por defecto está centrado en el tubo desde 88294fe):
#   1. referencias (plans/ref_yz60.txt): 18 simulaciones de 30.000 min, 8 hilos, como mucho 16 a la vez = 128 CPU;
#   2. validación de la configuración rápida (plans/validate_fast_yz60.txt): 6 simulaciones de 1 hilo, dos por núcleo = 6 CPU;
#   3. rendimiento por hilos (plans/bench_yz60.txt, submit_bench.sh): 8 trabajos, 60 CPU como mucho.
#   4. perfilado de la tarea 3: check_perf.sbatch (2 CPU, 15 min) y, cuando acaba, profile_perf.sbatch si perf funciona
#      o, si no, profile_gperftools.sbatch (si gperftools está instalado en $GPERFTOOLS) o profile_elimination.sbatch
#      (2 CPU, unas horas). SLURM cancela solo el que no hace falta.
#   Total: 196 CPU. El límite es de 200 CPU por usuario sumando todas las QoS y de 150 en la QoS medium: SLURM deja en cola
#   lo que pase de 150 hasta que haya sitio.
# Opcional, con variables de entorno:
#   PROFILE=perf|gperftools|elimination|none   fuerza un perfilado concreto sin pasar por check_perf, o ninguno (por defecto, auto);
#   SOLO=1                     añade las variantes sólo 1c y sólo 1d (12 simulaciones, 18 CPU). Sólo hacen falta si la
#                              validación falla; con ellas se pasa de 200 CPU y SLURM deja algunas en cola.
# Uso (desde la raíz del repositorio en Garnatxa):
#   bash physispatial_tools/garnatxa/submit_battery_yz60.sh
#   PROFILE=perf bash physispatial_tools/garnatxa/submit_battery_yz60.sh
# Si algo se corta, se vuelve a lanzar lo mismo: las simulaciones terminadas se saltan (batch.py). Para relanzar sólo
# unas tareas, usa la orden que imprime "batch.py status".
# Al terminar:  $PYTHON physispatial_tools/garnatxa/analyze_battery.py --root $RUNS_ROOT --out bateria_yz60.md
# La partición (global) y la QoS (medium) ya están en los .sbatch; SBATCH_EXTRA sirve para cambiarlas o añadir opciones.
set -euo pipefail
SBATCH_EXTRA="${SBATCH_EXTRA:-}"   # opciones extra de sbatch para todos los trabajos (vacío: ninguna)
SBATCH="${SBATCH:-sbatch}"         # para probar sin SLURM: SBATCH=echo
here="$(cd "$(dirname "$0")" && pwd)"
export SBATCH_EXTRA
echo "== 1. Referencias con el dominio centrado"
# shellcheck disable=SC2086
$SBATCH $SBATCH_EXTRA "$here/references_yz60.sbatch" "$here/plans/ref_yz60.txt"
echo "== 2. Validación de la configuración rápida"
# shellcheck disable=SC2086
$SBATCH $SBATCH_EXTRA --array=0-2 "$here/validate_fast_config.sbatch" "$here/plans/validate_fast_yz60.txt"
echo "== 3. Rendimiento por hilos"
SBATCH="$SBATCH" bash "$here/submit_bench.sh"
# shellcheck disable=SC2086
case "${PROFILE:-auto}" in
  auto)
    echo "== 4. Perfilado: check_perf decide (perf si funciona; si no, gperftools si está instalado o por eliminación)"
    out=$($SBATCH $SBATCH_EXTRA --parsable "$here/check_perf.sbatch");echo "$out"
    check=${out%%;*};[[ $check =~ ^[0-9]+$ ]] || check=CHECK_PERF_JOBID   # en seco (SBATCH=echo) no hay número de trabajo
    $SBATCH $SBATCH_EXTRA --dependency=afterok:$check --kill-on-invalid-dep=yes "$here/profile_perf.sbatch"
    # Sin perf: gperftools si está instalado (perfil por funciones); si no, por eliminación (sólo tiempos).
    fallback=profile_elimination.sbatch;[ -f "${GPERFTOOLS:-$HOME/gperftools}/lib/libprofiler.so" ] && fallback=profile_gperftools.sbatch
    $SBATCH $SBATCH_EXTRA --dependency=afternotok:$check --kill-on-invalid-dep=yes "$here/$fallback";;
  perf) echo "== 4. Perfilado con perf"; $SBATCH $SBATCH_EXTRA "$here/profile_perf.sbatch";;
  gperftools) echo "== 4. Perfilado con gperftools"; $SBATCH $SBATCH_EXTRA "$here/profile_gperftools.sbatch";;
  elimination) echo "== 4. Perfilado por eliminación"; $SBATCH $SBATCH_EXTRA "$here/profile_elimination.sbatch";;
  none) ;;
  *) echo "PROFILE debe ser auto, perf, gperftools, elimination o none"; exit 2;;
esac
if [ "${SOLO:-0}" = 1 ]; then
  echo "== Variantes sólo 1c y sólo 1d"
  # Sólo 1c: prisma entero (unas 6.000 células), una simulación por núcleo y 48 h. Sólo 1d: como la configuración rápida.
  # shellcheck disable=SC2086
  $SBATCH $SBATCH_EXTRA --array=0-5 --time=48:00:00 --export=ALL,PER_TASK=1 "$here/validate_fast_config.sbatch" "$here/plans/validate_solo_1c_yz60.txt"
  # shellcheck disable=SC2086
  $SBATCH $SBATCH_EXTRA --array=0-2 "$here/validate_fast_config.sbatch" "$here/plans/validate_solo_1d_yz60.txt"
fi
echo
echo "Estado:   \$PYTHON physispatial_tools/garnatxa/batch.py status PLAN --root \$RUNS_ROOT/<plan> [--per-task 1 para ref_yz60]"
echo "Análisis: \$PYTHON physispatial_tools/garnatxa/analyze_battery.py --root \$RUNS_ROOT --out bateria_yz60.md"
