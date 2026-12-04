#!/bin/bash
#SBATCH --job-name=profile_elimination
#SBATCH --partition=global
#SBATCH --qos=medium
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=%x_%j.out
# Alternativa a perf: tres ejecuciones de 100 min simulados, una detrás de otra, cada una con un núcleo
# entero (1 hilo), medidas con /usr/bin/time -v (tiempo y memoria máxima):
#   normal          configuración de referencia, tejido compact de unas 6.000 células, guardado cada 100 min
#   guardado_10     igual, pero guardando cada 10 min: la diferencia con normal da el coste de cada guardado
#   mitad_celulas   igual que normal con la mitad de células en la misma geometría (paso 14,8 x 2^(1/3) = 18,65 µm)
# No hay ejecución "sin SVG": el main.cpp del prisma nunca guarda SVG durante la simulación, así que
# --no-svg no cambia el coste. Todas usan --no-svg.
# Uso:  sbatch physispatial_tools/garnatxa/profile_elimination.sbatch
# Partición global y QoS medium, como en los lanzamientos de referencia (sin cuenta); se pueden cambiar con sbatch --partition=... --qos=...
set -euo pipefail
# --------------------------- Variables ---------------------------
REPO="${REPO:-$HOME/physispatial_tests}"   # copia del repositorio en Garnatxa (git clone)
MODULE_COMMANDS="${MODULE_COMMANDS-module swap gnu9/9.4.0 gnu14/14.2.0}"  # comandos de módulos; por defecto, GCC 14.2 en lugar del GCC 9.4 del sistema
MODULES="${MODULES:-}"                      # módulos adicionales con module load: ninguno (el Python es el entorno virtual de abajo)
PYTHON="${PYTHON:-$HOME/venv_physispatial/bin/python}"  # Python con numpy y scipy: entorno virtual (README.md, "Antes de lanzar")
RUNS_ROOT="${RUNS_ROOT:-$HOME/physispatial_runs}"  # ejecuciones, fuera de la copia del repositorio
TIME_BIN="${TIME_BIN:-/usr/bin/time}"       # GNU time (check_perf.sbatch comprueba que existe)
# Parámetros (no hace falta tocarlos)
MINUTES="${MINUTES:-100}"
C="${C:-1.2e-6}"
FRONT="${FRONT:-490}"
SPACING="${SPACING:-14.8}"
HALF_SPACING="${HALF_SPACING:-18.65}"
# -----------------------------------------------------------------------------
source "$REPO/physispatial_tools/garnatxa/common.sh"
load_environment
[ -x "$TIME_BIN" ] || { echo "ERROR: no encuentro GNU time en $TIME_BIN"; exit 2; }
job_header
build_prism "${SLURM_CPUS_PER_TASK:-2}" > /dev/null
out="$RUNS_ROOT/profile_elimination_${SLURM_JOB_ID:-local}"
mkdir -p "$out"
run_case() { # nombre, opciones extra
  local name=$1;shift
  # shellcheck disable=SC2086
  "$TIME_BIN" -v -o "$out/$name.time.txt" "$PYTHON" -B "$REPO/physispatial_tools/run.py" $REFERENCE_OPTIONS --concentration "$C" --seed 42 \
    --threads 1 --max-time "$MINUTES" --initial-tissue compact --tissue-front-distance "$FRONT" --output-root "$out" --name "$name" "$@" \
    || echo "AVISO: $name terminó con error"
  mv "$out/$name.time.txt" "$out/$name/time.txt" 2>/dev/null || true
}
run_case normal --cell-spacing "$SPACING"
run_case guardado_10 --cell-spacing "$SPACING" --save-interval 10
run_case mitad_celulas --cell-spacing "$HALF_SPACING"
"$PYTHON" -B "$REPO/physispatial_tools/garnatxa/summarize_profile.py" times "$out/normal" "$out/guardado_10" "$out/mitad_celulas" --out "$out/eliminacion.md"
echo "Resultados en $out/eliminacion.md"
