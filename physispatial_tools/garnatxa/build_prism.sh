#!/bin/bash
# Compila el prisma una vez en el nodo de acceso de Garnatxa y lo deja en la caché physispatial_work/executables, donde lo
# encuentran los trabajos. Hace falta porque los nodos de cálculo no tienen flex ni bison, que necesita MaBoSS al compilar.
# Hay que repetirlo después de cada git pull que cambie el código o la configuración del prisma (la caché depende de su
# contenido y del g++); si no ha cambiado nada, termina enseguida sin recompilar. Tarda unos minutos.
# Uso (en el nodo de acceso):  cd ~/physispatial_tests && bash physispatial_tools/garnatxa/build_prism.sh
set -euo pipefail
# --------------------------- Variables (las mismas que en los .sbatch) ---------------------------
REPO="${REPO:-$HOME/physispatial_tests}"
MODULE_COMMANDS="${MODULE_COMMANDS-module swap gnu9/9.4.0 gnu14/14.2.0}"
MODULES="${MODULES:-}"
PYTHON="${PYTHON:-$HOME/venv_physispatial/bin/python}"
RUNS_ROOT="${RUNS_ROOT:-$HOME/physispatial_runs}"
JOBS="${JOBS:-4}"   # procesos de make en paralelo
# -----------------------------------------------------------------------------
source "$REPO/physispatial_tools/garnatxa/common.sh"
load_environment
for tool in flex bison; do
  command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: falta $tool también en este nodo (prueba module avail flex bison)"; exit 2; }
done
echo "g++: $(g++ --version | head -1)"
exe=$(build_prism "$JOBS")
echo "Ejecutable listo: $exe"
