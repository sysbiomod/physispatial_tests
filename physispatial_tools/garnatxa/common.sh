# Funciones comunes de los scripts de Garnatxa. No se lanza: lo cargan los .sbatch con
#   source "$REPO/physispatial_tools/garnatxa/common.sh"
# después de definir REPO, MODULE_COMMANDS, MODULES, PYTHON y RUNS_ROOT al principio de cada script.

# Módulos: primero MODULE_COMMANDS tal cual (por defecto, el de los lanzamientos de referencia
# en Garnatxa: cambia el GCC 9.4 que hay por defecto por el GCC 14.2) y después, si hay, `module load $MODULES`
# (por ejemplo el Python con numpy y scipy). No se hace `module purge`, que también quitaría los módulos de base.
# Hay que cargarlos en cada trabajo que ejecute el binario, no sólo al compilar: el ejecutable usa las bibliotecas
# de C++ y de OpenMP de su compilador.
load_modules() {
  if [ -n "${MODULE_COMMANDS:-}${MODULES:-}" ]; then
    if ! type module >/dev/null 2>&1; then
      # /etc/profile define el comando module si el trabajo no lo trae; se carga sin set -e ni set -u, que lo cortarían en silencio.
      local flags=$-;set +eu;source /etc/profile >/dev/null 2>&1;[[ $flags == *e* ]] && set -e;[[ $flags == *u* ]] && set -u
    fi
  fi
  if [ -n "${MODULE_COMMANDS:-}" ]; then
    eval "$MODULE_COMMANDS" || { echo "ERROR: falló «$MODULE_COMMANDS» (¿existen el comando module y esos módulos? Para probar fuera de Garnatxa: MODULE_COMMANDS=\"\")"; exit 2; }
  fi
  # shellcheck disable=SC2086
  if [ -n "${MODULES:-}" ]; then module load $MODULES || { echo "ERROR: falló module load $MODULES"; exit 2; }; fi
}

# Carga los módulos y comprueba lo imprescindible, incluido que g++ sea de la versión 11 o posterior.
load_environment() {
  load_modules
  # flex y bison sólo hacen falta para compilar MaBoSS, y los nodos de cálculo de Garnatxa no los tienen: el prisma se
  # compila una vez en el nodo de acceso (build_prism.sh) y los trabajos usan el ejecutable de la caché.
  for tool in "$PYTHON" g++ make; do
    command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: falta $tool (revisa MODULE_COMMANDS y MODULES)"; exit 2; }
  done
  # run.py necesita Python 3.9 o posterior (el python3 del sistema en Garnatxa es 3.6).
  "$PYTHON" -c "import sys; sys.exit(sys.version_info < (3, 9))" 2>/dev/null || {
    echo "ERROR: $PYTHON es Python $("$PYTHON" -c "import platform; print(platform.python_version())" 2>/dev/null); hace falta 3.9 o posterior (README.md, \"Antes de lanzar\")"; exit 2; }
  "$PYTHON" -c "import numpy, scipy" 2>/dev/null || { echo "ERROR: $PYTHON no tiene numpy y scipy (README.md, \"Antes de lanzar\")"; exit 2; }
  local gcc_major;gcc_major=$(g++ -dumpversion | cut -d. -f1)
  [ "$gcc_major" -ge 11 ] || { echo "ERROR: g++ $(g++ -dumpversion) es demasiado viejo; hace falta GCC 11 o posterior (revisa MODULE_COMMANDS)"; exit 2; }
  [ -f "$REPO/physispatial_tools/run.py" ] || { echo "ERROR: REPO=$REPO no es el repositorio physispatial_tests"; exit 2; }
  mkdir -p "$RUNS_ROOT"
  # Hilos de OpenMP fijados a núcleos: con dos simulaciones en el mismo núcleo, cada una usa un hilo del núcleo.
  export OMP_PLACES=cores OMP_PROC_BIND=close
}

# Escribe la ruta del ejecutable del prisma. Si ya está compilado para esta versión del código y este g++ (caché en
# physispatial_work/executables), no compila; si no, compila, lo que necesita flex y bison. Los errores van a stderr
# para que se vean en el .out aunque quien llama descarte la salida.
build_prism() {
  local out
  if ! out=$(cd "$REPO/physispatial_tools" && "$PYTHON" -B -c "from run import build; print(build('prism','BM0',int('${1:-2}')))" 2>&1); then
    echo "$out" | tail -5 >&2
    if ! command -v flex >/dev/null 2>&1 || ! command -v bison >/dev/null 2>&1; then
      echo "ERROR: no hay ejecutable compilado para esta versión del código y en este nodo no hay flex o bison." >&2
      echo "  Compílalo una vez en el nodo de acceso: bash physispatial_tools/garnatxa/build_prism.sh" >&2
    else
      echo "ERROR: falló la compilación del prisma (mira $REPO/physispatial_work/executables/*/build.log)" >&2
    fi
    return 2
  fi
  echo "$out" | tail -1
}

# Datos del nodo para el registro de cada trabajo.
job_header() {
  echo "trabajo ${SLURM_JOB_ID:-local} tarea ${SLURM_ARRAY_TASK_ID:-} nodo $(hostname) CPU asignadas ${SLURM_CPUS_PER_TASK:-?} fecha $(date -Is)"
  echo "CPU del nodo: $(grep -m1 '^model name' /proc/cpuinfo 2>/dev/null | cut -d: -f2- | sed 's/^ *//')"
  echo "REPO=$REPO RUNS_ROOT=$RUNS_ROOT commit $(git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo '?')"
}

# Opciones de run.py de la configuración de referencia, sin tejido ni C. El dominio por defecto ya está centrado en el tubo
# (desde 88294fe).
REFERENCE_OPTIONS="--geometry prism --population BM0 --diffusion 1250 --apoptosis-rate 6e-5 --save-interval 100 --drug-time 0 --no-svg"
