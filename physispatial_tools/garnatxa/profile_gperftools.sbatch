#!/bin/bash
#SBATCH --job-name=profile_gperftools
#SBATCH --partition=global
#SBATCH --qos=medium
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%j.out
# Perfilado con gperftools, para cuando no hay perf en los nodos de cálculo. Mismas condiciones que profile_perf.sbatch:
# un núcleo entero (2 CPU) con dos simulaciones de 1 hilo a la vez, tejido compact con unas 6.000 células y el frente a
# 490 µm, configuración de referencia, C = 1,2e-6 y 100 min simulados. libprofiler.so se carga con LD_PRELOAD sólo en el
# ejecutable (sin recompilar) y toma una muestra de la pila cada 10 ms de CPU, recorriéndola con libunwind (el binario
# se compila sin frame pointer). gperftools_report.py convierte cada perfil al formato de perf report y
# summarize_profile.py los resume por categorías, igual que con perf.
# Antes, una sola vez en el nodo de acceso (README.md):
#   $HOME/miniforge3/bin/conda create -y -p $HOME/gperftools -c conda-forge gperftools
# Uso:  sbatch physispatial_tools/garnatxa/profile_gperftools.sbatch
# Partición global y QoS medium, como en los lanzamientos de referencia (sin cuenta); se pueden cambiar con sbatch --partition=... --qos=...
set -euo pipefail
# --------------------------- Variables ---------------------------
REPO="${REPO:-$HOME/physispatial_tests}"   # copia del repositorio en Garnatxa (git clone)
MODULE_COMMANDS="${MODULE_COMMANDS-module swap gnu9/9.4.0 gnu14/14.2.0}"  # comandos de módulos; por defecto, GCC 14.2 en lugar del GCC 9.4 del sistema
MODULES="${MODULES:-}"                      # módulos adicionales con module load: ninguno (el Python es el entorno virtual de abajo)
PYTHON="${PYTHON:-$HOME/venv_physispatial/bin/python}"  # Python con numpy y scipy: entorno virtual (README.md, "Antes de lanzar")
RUNS_ROOT="${RUNS_ROOT:-$HOME/physispatial_runs}"  # ejecuciones, fuera de la copia del repositorio
GPERFTOOLS="${GPERFTOOLS:-$HOME/gperftools}"  # entorno de conda con gperftools (lib/libprofiler.so)
# Parámetros del perfil (no hace falta tocarlos)
MINUTES="${MINUTES:-100}"       # minutos simulados
C="${C:-1.2e-6}"                # concentración en la fuente
FRONT="${FRONT:-490}"           # distancia del frente inicial a la fuente (µm)
SPACING="${SPACING:-14.8}"      # paso de la rejilla compactada: 14,8 µm da 5.915 células con el frente a 490 µm
FREQUENCY="${FREQUENCY:-100}"   # muestras por segundo de CPU
# -----------------------------------------------------------------------------
source "$REPO/physispatial_tools/garnatxa/common.sh"
load_environment
PROFILER="$GPERFTOOLS/lib/libprofiler.so"
[ -f "$PROFILER" ] || { echo "ERROR: no encuentro $PROFILER; instala gperftools (cabecera de este script)"; exit 2; }
command -v nm >/dev/null 2>&1 || { echo "ERROR: falta nm (binutils), que hace falta para leer los nombres de las funciones"; exit 2; }
job_header
EXE=$(build_prism "${SLURM_CPUS_PER_TASK:-2}" | tail -1)
out="$RUNS_ROOT/profile_gperftools_${SLURM_JOB_ID:-local}"
mkdir -p "$out"
for seed in 42 43; do
  # shellcheck disable=SC2086
  "$PYTHON" -B "$REPO/physispatial_tools/run.py" $REFERENCE_OPTIONS --concentration "$C" --seed "$seed" --threads 1 \
    --max-time "$MINUTES" --initial-tissue compact --cell-spacing "$SPACING" --tissue-front-distance "$FRONT" \
    --output-root "$out" --name "sim_$seed" --prepare-only
done
# Las dos simulaciones a la vez en el mismo núcleo, cada una con su perfil. Se lanza el binario directamente (no run.py)
# para que el perfil mida sólo PhysiCell; el manifest se queda en PREPARED. El perfil se escribe al terminar el programa.
for seed in 42 43; do
  (
    cd "$out/sim_$seed"
    echo "Ejecutada fuera de run.py, con gperftools, por profile_gperftools.sbatch (trabajo ${SLURM_JOB_ID:-local})" > profile_note.txt
    start=$SECONDS;code=0
    OMP_NUM_THREADS=1 LD_PRELOAD="$PROFILER" CPUPROFILE="$PWD/cpu.prof" CPUPROFILE_FREQUENCY="$FREQUENCY" TCMALLOC_STACKTRACE_METHOD=libunwind \
      "$EXE" config/run.xml > simulation.log 2> profiler.err || code=$?
    echo "exit=$code wall_seconds=$((SECONDS-start))" > profile_exit.txt
  ) &
done
wait
for seed in 42 43; do
  cat "$out/sim_$seed/profile_exit.txt"
  "$PYTHON" -B "$REPO/physispatial_tools/garnatxa/gperftools_report.py" "$out/sim_$seed" || echo "AVISO: no se pudo leer el perfil de sim_$seed"
done
"$PYTHON" -B "$REPO/physispatial_tools/garnatxa/summarize_profile.py" gperftools "$out"/sim_42 "$out"/sim_43 --out "$out/perfil.md"
echo "Resultados en $out (perfil.md, sim_*/perf_report.txt y perf_report_children.txt)."
