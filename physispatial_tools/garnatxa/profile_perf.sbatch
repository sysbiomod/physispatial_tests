#!/bin/bash
#SBATCH --job-name=profile_perf
#SBATCH --partition=global
#SBATCH --qos=medium
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%j.out
# Perfilado con perf en las condiciones reales de producción: un núcleo entero (2 CPU) con dos
# simulaciones de 1 hilo a la vez, cada una con su perf record. Tejido realista: preset compact con
# unas 6.000 células y el frente a 490 µm, configuración de referencia y C = 1,2e-6, 100 min simulados.
# Uso:  sbatch physispatial_tools/garnatxa/profile_perf.sbatch
# Antes: check_perf.sbatch tiene que decir que perf funciona. Si no, usa profile_elimination.sbatch.
# Partición global y QoS medium, como en los lanzamientos de referencia (sin cuenta); se pueden cambiar con sbatch --partition=... --qos=...
set -euo pipefail
# --------------------------- Variables ---------------------------
REPO="${REPO:-$HOME/physispatial_tests}"   # copia del repositorio en Garnatxa (git clone)
MODULE_COMMANDS="${MODULE_COMMANDS-module swap gnu9/9.4.0 gnu14/14.2.0}"  # comandos de módulos; por defecto, GCC 14.2 en lugar del GCC 9.4 del sistema
MODULES="${MODULES:-}"                      # módulos adicionales con module load: ninguno (el Python es el entorno virtual de abajo)
PYTHON="${PYTHON:-$HOME/venv_physispatial/bin/python}"  # Python con numpy y scipy: entorno virtual (README.md, "Antes de lanzar")
RUNS_ROOT="${RUNS_ROOT:-$HOME/physispatial_runs}"  # ejecuciones, fuera de la copia del repositorio
PERF="${PERF:-perf}"                        # ruta de perf si no está en el PATH
# Parámetros del perfil (no hace falta tocarlos)
MINUTES="${MINUTES:-100}"       # minutos simulados
C="${C:-1.2e-6}"                # concentración en la fuente
FRONT="${FRONT:-490}"           # distancia del frente inicial a la fuente (µm)
SPACING="${SPACING:-14.8}"      # paso de la rejilla compactada: 14,8 µm da 5.915 células con el frente a 490 µm
PERF_EVENT="${PERF_EVENT:-cpu-clock}"  # evento de muestreo; cpu-clock funciona también sin contadores de hardware
# -----------------------------------------------------------------------------
source "$REPO/physispatial_tools/garnatxa/common.sh"
load_environment
command -v "$PERF" >/dev/null 2>&1 || { echo "ERROR: no encuentro perf ($PERF); usa profile_elimination.sbatch"; exit 2; }
job_header
EXE=$(build_prism "${SLURM_CPUS_PER_TASK:-2}" | tail -1)
out="$RUNS_ROOT/profile_perf_${SLURM_JOB_ID:-local}"
mkdir -p "$out"
for seed in 42 43; do
  # shellcheck disable=SC2086
  "$PYTHON" -B "$REPO/physispatial_tools/run.py" $REFERENCE_OPTIONS --concentration "$C" --seed "$seed" --threads 1 \
    --max-time "$MINUTES" --initial-tissue compact --cell-spacing "$SPACING" --tissue-front-distance "$FRONT" \
    --output-root "$out" --name "sim_$seed" --prepare-only
done
# Las dos simulaciones a la vez en el mismo núcleo, cada una con su perf. Se lanza el binario directamente
# (no run.py) para que perf mida sólo PhysiCell; el manifest se queda en PREPARED.
for seed in 42 43; do
  (
    cd "$out/sim_$seed"
    echo "Ejecutada fuera de run.py, con perf record, por profile_perf.sbatch (trabajo ${SLURM_JOB_ID:-local})" > profile_note.txt
    start=$SECONDS;code=0
    OMP_NUM_THREADS=1 "$PERF" record -e "$PERF_EVENT" -F 99 --call-graph dwarf -o perf.data -- "$EXE" config/run.xml > simulation.log 2> perf_record.err || code=$?
    echo "exit=$code wall_seconds=$((SECONDS-start))" > profile_exit.txt
  ) &
done
wait
for seed in 42 43; do
  cd "$out/sim_$seed"
  cat profile_exit.txt
  # Informe pedido (tiempo propio de cada función) y, aparte, el tiempo inclusivo de cada función.
  "$PERF" report -i perf.data --no-children --sort symbol --stdio > perf_report.txt 2> perf_report.err || true
  "$PERF" report -i perf.data --children --sort symbol --stdio -g none > perf_report_children.txt 2>> perf_report.err || true
done
"$PYTHON" -B "$REPO/physispatial_tools/garnatxa/summarize_profile.py" perf "$out"/sim_42 "$out"/sim_43 --out "$out/perfil.md"
echo "Resultados en $out (perfil.md, sim_*/perf_report.txt). perf.data ocupa mucho: bórralo cuando hayas revisado el informe."
