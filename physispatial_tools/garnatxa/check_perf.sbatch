#!/bin/bash
#SBATCH --job-name=check_perf
#SBATCH --partition=global
#SBATCH --qos=medium
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=%x_%j.out
# Comprueba si se puede usar perf dentro de un trabajo de Garnatxa y describe el nodo.
# Uso:  sbatch physispatial_tools/garnatxa/check_perf.sbatch
# Termina con código 0 sólo si perf funciona de verdad: está en el PATH, perf_event_paranoid es 2 o menos, perf record con
# --call-graph dwarf acaba bien y perf report da muestras. La última línea de la salida es el veredicto (RESULTADO: ...).
# submit_battery_yz60.sh usa ese código para lanzar profile_perf.sbatch o, si perf no funciona, profile_elimination.sbatch.
# Partición global y QoS medium, como en los lanzamientos de referencia (sin cuenta); se pueden cambiar con sbatch --partition=... --qos=...
set -uo pipefail
# --------------------------- Variables ---------------------------
REPO="${REPO:-$HOME/physispatial_tests}"   # copia del repositorio en Garnatxa (git clone)
MODULE_COMMANDS="${MODULE_COMMANDS-module swap gnu9/9.4.0 gnu14/14.2.0}"  # comandos de módulos; por defecto, GCC 14.2 en lugar del GCC 9.4 del sistema
MODULES="${MODULES:-}"                      # módulos adicionales con module load: ninguno (el Python es el entorno virtual de abajo)
PYTHON="${PYTHON:-$HOME/venv_physispatial/bin/python}"  # Python con numpy y scipy: entorno virtual (README.md, "Antes de lanzar")
RUNS_ROOT="${RUNS_ROOT:-$HOME/physispatial_runs}"  # ejecuciones, fuera de la copia del repositorio
# -----------------------------------------------------------------------------
source "$REPO/physispatial_tools/garnatxa/common.sh"
job_header
load_modules

echo; echo '== which perf'; which perf || echo 'perf NO está en el PATH (prueba: module avail perf, module avail linux-tools)'
echo; echo '== perf --version'; perf --version 2>&1 || true
echo; echo '== /proc/sys/kernel/perf_event_paranoid'; paranoid=$(cat /proc/sys/kernel/perf_event_paranoid 2>/dev/null || echo 99); echo "$paranoid"
echo '   (-1 o 0 o 1: todo permitido; 2: sólo espacio de usuario de tus procesos, suficiente; 3 o más: perf bloqueado)'
echo; echo '== lscpu'; lscpu
echo; echo "== scontrol show node ${SLURMD_NODENAME:-$(hostname -s)}"; scontrol show node "${SLURMD_NODENAME:-$(hostname -s)}" 2>&1 || true
echo; echo '== CPU visibles para este trabajo'; nproc; grep Cpus_allowed_list /proc/self/status
echo; echo '== prueba funcional: perf record con --call-graph dwarf sobre un proceso de 2 s'
tmp=$(mktemp -d);verdict='perf no está en el PATH'
if command -v perf >/dev/null 2>&1; then
  # Un proceso de 2 s que no depende del Python del entorno virtual (por si aún no existe).
  perf record -e cpu-clock -F 99 --call-graph dwarf -o "$tmp/perf.data" -- bash -c 'end=$((SECONDS+2)); while [ $SECONDS -lt $end ]; do :; done' > "$tmp/record.log" 2>&1
  record=$?;echo "perf record: código $record"; tail -3 "$tmp/record.log"
  samples=$(perf report -i "$tmp/perf.data" --no-children --sort symbol --stdio 2>/dev/null | grep -c '%' || true)
  echo "perf report: $samples líneas con muestras"
  if [ "$paranoid" -gt 2 ]; then verdict="perf_event_paranoid=$paranoid bloquea perf"
  elif [ "$record" -ne 0 ]; then verdict="perf record falla (código $record)"
  elif [ "$samples" -eq 0 ]; then verdict='perf report no da muestras'
  else verdict=ok; fi
fi
rm -rf "$tmp"
echo; echo '== herramientas de compilación'; for t in g++ make flex bison "$PYTHON"; do printf '%-8s ' "$t"; command -v "$t" || echo 'NO'; done
"$PYTHON" -c 'import numpy, scipy; print("numpy", numpy.__version__, "scipy", scipy.__version__)' 2>&1
echo
if [ "$verdict" = ok ]; then echo 'RESULTADO: perf funciona; usa profile_perf.sbatch'; exit 0; fi
echo "RESULTADO: perf NO funciona ($verdict); usa profile_elimination.sbatch"; exit 1
