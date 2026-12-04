#!/bin/bash
#SBATCH --job-name=ref_yz60
#SBATCH --partition=global
#SBATCH --qos=medium
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=10G
#SBATCH --time=36:00:00
#SBATCH --array=0-17%16
#SBATCH --output=%x_%A_%a.out
# Referencias con el dominio centrado en el tubo (plans/ref_yz60.txt): sustituyen a las referencias anteriores, con el
# dominio descentrado y el frente torcido (el dominio por defecto está centrado en el tubo desde 88294fe). Configuración de referencia, prisma entero, full-section al 75 %,
# 30.000 min completos, C = 5e-7, 1,2e-6, 3e-6 (validación) y 1e-5, 2e-5, 3,5e-5 (ley del frente), semillas 42, 43 y 44.
# Una simulación de 8 hilos por trabajo: con 1 hilo tardaban de 35 a 43 h; con 8 hilos, según una prueba anterior
# (3,5 veces más rápido), unas 10 a 12 h. Como mucho 16 a la vez (%16): 128 CPU, que dejan sitio a la validación (6 CPU)
# y al estudio de rendimiento (60 CPU) dentro del límite de 200 CPU por usuario.
#
# Uso:            sbatch physispatial_tools/garnatxa/references_yz60.sbatch          (o todo junto: submit_battery_yz60.sh)
# Ver estado:     $PYTHON physispatial_tools/garnatxa/batch.py status physispatial_tools/garnatxa/plans/ref_yz60.txt --root $RUNS_ROOT/ref_yz60 --per-task 1
#                 (dice qué tareas relanzar tras un apagón o un corte por tiempo: sbatch --array=3,7 references_yz60.sbatch)
# Analizar:       $PYTHON physispatial_tools/garnatxa/analyze_battery.py --root $RUNS_ROOT
# Partición global y QoS medium, como en los lanzamientos de referencia (sin cuenta); se pueden cambiar con sbatch --partition=... --qos=...
# --time=36 h: una simulación cortada vuelve a empezar desde cero, así que el límite tiene que cubrir una entera. Con 1 hilo
# tardaban de 35 a 43 h; con 8 hilos se esperan de 10 a 14 h (la más lenta, C = 5e-7, tiene unas 6.700 células). 36 h
# deja más del doble de margen y cabe en la QoS medium (las referencias anteriores usaban 48 h). Revísalo cuando analyze_bench.py dé la velocidad.
set -euo pipefail
# --------------------------- Variables ---------------------------
REPO="${REPO:-$HOME/physispatial_tests}"   # copia del repositorio en Garnatxa (git clone)
MODULE_COMMANDS="${MODULE_COMMANDS-module swap gnu9/9.4.0 gnu14/14.2.0}"  # comandos de módulos; por defecto, GCC 14.2 en lugar del GCC 9.4 del sistema
MODULES="${MODULES:-}"                      # módulos adicionales con module load: ninguno (el Python es el entorno virtual de abajo)
PYTHON="${PYTHON:-$HOME/venv_physispatial/bin/python}"  # Python con numpy y scipy: entorno virtual (README.md, "Antes de lanzar")
RUNS_ROOT="${RUNS_ROOT:-$HOME/physispatial_runs}"  # ejecuciones, fuera de la copia del repositorio
# -----------------------------------------------------------------------------
PLAN="$(realpath "${1:-$REPO/physispatial_tools/garnatxa/plans/ref_yz60.txt}")"
source "$REPO/physispatial_tools/garnatxa/common.sh"
load_environment
job_header
build_prism "${SLURM_CPUS_PER_TASK:-8}" > /dev/null
task="${SLURM_ARRAY_TASK_ID:?lánzalo como array: sbatch --array=...}"
# Una línea del plan por tarea; los hilos de cada simulación los fija el plan (--threads 8).
"$PYTHON" -B "$REPO/physispatial_tools/garnatxa/batch.py" run "$PLAN" --root "$RUNS_ROOT/$(basename "$PLAN" .txt)" \
  --line "$task" --jobs "${SLURM_CPUS_PER_TASK:-8}"
