#!/bin/bash
#SBATCH --job-name=validate_fast
#SBATCH --partition=global
#SBATCH --qos=medium
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=24:00:00
#SBATCH --array=0-2%50
#SBATCH --output=%x_%A_%a.out
# Array con dos simulaciones de 1 hilo por trabajo de 2 CPU (un núcleo): la única forma de tener 200
# simulaciones a la vez con el límite de 200 CPU por usuario. Cada tarea ejecuta las líneas 2·ID y 2·ID+1
# del plan, en segundo plano y con wait; cada simulación tiene su carpeta y su estado en el manifest.
# Sirve para cualquier plan de simulaciones de 1 hilo (también las del ABC); por defecto, la validación
# del frente con la configuración rápida y el dominio centrado (plans/validate_fast_yz60.txt: 3 C x 2 semillas = 6 líneas, --array=0-2).
#
# Uso:            sbatch physispatial_tools/garnatxa/validate_fast_config.sbatch [PLAN]
# Otro plan:      sbatch --array=0-$(( (LÍNEAS+1)/2 - 1 ))%50 validate_fast_config.sbatch plans/otro.txt
# Ver estado:     $PYTHON physispatial_tools/garnatxa/batch.py status PLAN --root $RUNS_ROOT/<nombre del plan>
#                 (dice qué tareas relanzar tras un apagón o un corte por tiempo: sbatch --array=1,2 ...)
# Comparar:       $PYTHON physispatial_tools/garnatxa/compare_fronts.py PLAN --root $RUNS_ROOT/<nombre del plan>
# Partición global y QoS medium, como en los lanzamientos de referencia (sin cuenta); se pueden cambiar con sbatch --partition=... --qos=...
# --time=24 h: con --stop-at-ss cada simulación dura hasta el estacionario (como mucho --max-time 30000). La configuración
# rápida (unas 1.900 células) va a 1 s por minuto simulado con un núcleo entero y a unos 1,7 s con dos por núcleo, así que
# en el peor caso son 14 h. Las variantes sólo 1c (prisma entero, unas 6.000 células) van más lentas: submit_battery_yz60.sh
# las lanza con una simulación por núcleo (PER_TASK=1) y 48 h. Si una se corta, "batch.py status" la detecta y se relanza sola.
set -euo pipefail
# --------------------------- Variables ---------------------------
REPO="${REPO:-$HOME/physispatial_tests}"   # copia del repositorio en Garnatxa (git clone)
MODULE_COMMANDS="${MODULE_COMMANDS-module swap gnu9/9.4.0 gnu14/14.2.0}"  # comandos de módulos; por defecto, GCC 14.2 en lugar del GCC 9.4 del sistema
MODULES="${MODULES:-}"                      # módulos adicionales con module load: ninguno (el Python es el entorno virtual de abajo)
PYTHON="${PYTHON:-$HOME/venv_physispatial/bin/python}"  # Python con numpy y scipy: entorno virtual (README.md, "Antes de lanzar")
RUNS_ROOT="${RUNS_ROOT:-$HOME/physispatial_runs}"  # ejecuciones, fuera de la copia del repositorio
PER_TASK="${PER_TASK:-2}"                   # simulaciones por trabajo (2 = dos por núcleo)
# -----------------------------------------------------------------------------
PLAN="$(realpath "${1:-$REPO/physispatial_tools/garnatxa/plans/validate_fast_yz60.txt}")"
source "$REPO/physispatial_tools/garnatxa/common.sh"
load_environment
job_header
root="$RUNS_ROOT/$(basename "$PLAN" .txt)"
build_prism "${SLURM_CPUS_PER_TASK:-2}" > /dev/null
task="${SLURM_ARRAY_TASK_ID:?lánzalo como array: sbatch --array=...}"
for k in $(seq 0 $((PER_TASK-1))); do
  BATCH_CONCURRENT="$PER_TASK" OMP_NUM_THREADS=1 "$PYTHON" -B "$REPO/physispatial_tools/garnatxa/batch.py" run "$PLAN" --root "$root" \
    --line $((task*PER_TASK+k)) --jobs "${SLURM_CPUS_PER_TASK:-2}" &
done
fail=0
for job in $(jobs -p); do wait "$job" || fail=1; done
"$PYTHON" -B "$REPO/physispatial_tools/garnatxa/batch.py" status "$PLAN" --root "$root" --per-task "$PER_TASK" | tail -2
exit $fail
