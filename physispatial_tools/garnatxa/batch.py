"""Batches of prism simulations for SLURM arrays, with relaunch of only what is missing.

  batch.py run PLAN --root DIR (--line N | --name NAME) [--jobs 2]
      runs one simulation of the plan in DIR/NAME. Finished runs (FINISHED, STOPPED_AT_STEADY_STATE)
      are skipped; a run still active in another SLURM job is left alone; any other existing folder
      (cut by a power failure or the time limit, failed...) is renamed to NAME.attemptK, never deleted,
      and the simulation starts again.
  batch.py status PLAN --root DIR [--per-task 2]
      state of every line and the array task ids to relaunch (sbatch --array=...).

Plan: one simulation per line, 'NAME run.py-options...'; '#' starts a comment. --output-root and
--name are added here. An array task with --per-task 2 runs lines 2*ID and 2*ID+1."""
# Resumen en español: cada simulación del plan tiene su carpeta y su estado en run_manifest.json.
# Las tareas del array ejecutan una o dos líneas del plan (dos procesos de 1 hilo en segundo plano y
# wait, en el .sbatch). Si un apagón o el límite de tiempo cortan una simulación, su manifest se queda
# en RUNNING: "status" lo detecta (comprobando con squeue que su trabajo ya no existe) y dice qué tareas
# del array hay que relanzar; "run" aparta la carpeta cortada (la renombra, no la borra) y la repite.
import argparse,json,os,re,resource,shlex,shutil,socket,subprocess,sys,time
from pathlib import Path
TOOLS=Path(__file__).resolve().parents[1]
DONE={'FINISHED','STOPPED_AT_STEADY_STATE'}
def read_plan(path):
    """[(nombre, opciones)] en el orden del fichero."""
    plan=[];names=set()
    for number,line in enumerate(Path(path).read_text().splitlines(),1):
        words=shlex.split(line,comments=True)
        if not words:continue
        name,args=words[0],words[1:]
        if not re.fullmatch(r'[A-Za-z0-9_.+-]+',name) or name in names:raise ValueError(f'{path}:{number}: invalid or repeated name {name!r}')
        if any(a.startswith(('--output-root','--name','--prepare-only')) for a in args):raise ValueError(f'{path}:{number}: --output-root/--name/--prepare-only are set by batch.py')
        names.add(name);plan.append((name,args))
    if not plan:raise ValueError(f'{path}: empty plan')
    return plan
def manifest_state(run):
    try:return json.loads((run/'run_manifest.json').read_text())
    except (OSError,ValueError):return None
def active_job(run):
    """Id del trabajo de SLURM que ejecuta esta carpeta si sigue en cola o corriendo (y no es este mismo)."""
    try:job=(run/'slurm_job.txt').read_text().split()[0]
    except (OSError,IndexError):return None
    if job==os.environ.get('SLURM_JOB_ID') or not shutil.which('squeue'):return None
    out=subprocess.run(['squeue','-h','-j',job,'-o','%T'],capture_output=True,text=True)
    return job if out.returncode==0 and out.stdout.strip() else None
def cpu_model():
    """Modelo de CPU del nodo (primera línea 'model name' de /proc/cpuinfo): Garnatxa mezcla Intel y AMD."""
    try:
        for line in Path('/proc/cpuinfo').read_text().splitlines():
            if line.startswith('model name'):return line.split(':',1)[1].strip()
    except OSError:pass
    return None
def set_aside(run):
    k=1
    while (run.parent/f'{run.name}.attempt{k}').exists():k+=1
    target=run.parent/f'{run.name}.attempt{k}';run.rename(target);return target
def run_one(plan,root,name,jobs=2,python=sys.executable):
    args=dict(plan)[name];run=root/name
    if run.exists():
        m=manifest_state(run);state=m['state'] if m else 'NO_MANIFEST'
        if state in DONE:print(f'{name}: ya terminada ({state}), se salta');return 0
        job=active_job(run)
        if job:print(f'{name}: sigue activa en el trabajo {job}, no se toca');return 0
        print(f'{name}: estaba en {state}; se aparta a {set_aside(run).name} y se repite')
    root.mkdir(parents=True,exist_ok=True)
    subprocess.run([python,'-B',str(TOOLS/'run.py'),*args,'--output-root',str(root),'--name',name,'--prepare-only'],check=True)
    (run/'slurm_job.txt').write_text(f'{os.environ.get("SLURM_JOB_ID","local")} array {os.environ.get("SLURM_ARRAY_JOB_ID","")}_{os.environ.get("SLURM_ARRAY_TASK_ID","")} host {socket.gethostname()}\n')
    sys.path.insert(0,str(TOOLS));import run as runpy
    start=time.time();code=0
    try:runpy.execute(run,jobs)
    except (RuntimeError,ValueError,OSError,subprocess.CalledProcessError) as error:print(f'{name}: {error}',file=sys.stderr);code=1
    info=dict(host=socket.gethostname(),cpu_model=cpu_model(),slurm_job=os.environ.get('SLURM_JOB_ID'),array=os.environ.get('SLURM_ARRAY_JOB_ID'),task=os.environ.get('SLURM_ARRAY_TASK_ID'),
              cpus_per_task=os.environ.get('SLURM_CPUS_PER_TASK'),omp_places=os.environ.get('OMP_PLACES'),omp_proc_bind=os.environ.get('OMP_PROC_BIND'),
              concurrent=os.environ.get('BATCH_CONCURRENT'),wall_seconds=time.time()-start,
              max_rss_mb=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/1024,state=(manifest_state(run) or {}).get('state'))
    (run/'batch_info.json').write_text(json.dumps(info,indent=2));print(f'{name}: {info["state"]}, {info["wall_seconds"]/3600:.2f} h')
    return code
def status(plan,root,per_task):
    """Tabla de estados y conjunto de ids de tarea del array que hay que relanzar."""
    rows=[];relaunch=set()
    for i,(name,_) in enumerate(plan):
        run=root/name;m=manifest_state(run) if run.exists() else None
        state='MISSING' if not run.exists() else (m['state'] if m else 'NO_MANIFEST');job=active_job(run) if run.exists() else None
        ss=(m or {}).get('steady_state') or {};attempts=len(list(root.glob(name+'.attempt*')))
        if state not in DONE and not job:relaunch.add(i//per_task)
        rows.append(dict(line=i,task=i//per_task,name=name,state=state+(f' (trabajo {job})' if job else ''),final_time=(m or {}).get('final_time'),
                         ss_time=ss.get('ss_time'),wall_h=(m or {}).get('wall_seconds',0)/3600 if m and m.get('wall_seconds') else None,attempts=attempts))
    return rows,sorted(relaunch)
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter);sub=p.add_subparsers(dest='command',required=True)
    q=sub.add_parser('run');q.add_argument('plan');q.add_argument('--root',required=True);g=q.add_mutually_exclusive_group(required=True)
    g.add_argument('--line',type=int);g.add_argument('--name');q.add_argument('--jobs',type=int,default=2)
    q=sub.add_parser('status');q.add_argument('plan');q.add_argument('--root',required=True);q.add_argument('--per-task',type=int,default=2)
    a=p.parse_args();plan=read_plan(a.plan);root=Path(a.root).resolve()
    if a.command=='run':
        if a.name is not None and a.name not in dict(plan):p.error(f'{a.name} is not in {a.plan}')
        if a.line is not None and not 0<=a.line<len(plan):print(f'línea {a.line} fuera del plan ({len(plan)} líneas): nada que hacer');return 0
        return run_one(plan,root,a.name if a.name is not None else plan[a.line][0],a.jobs)
    rows,relaunch=status(plan,root,a.per_task)
    print(f'{"línea":>5} {"tarea":>5}  {"nombre":<32} {"estado":<34} {"t final":>9} {"t estac.":>9} {"horas":>6} {"intentos":>8}')
    f=lambda v,fmt:'' if v is None else format(v,fmt)
    for r in rows:print(f'{r["line"]:>5} {r["task"]:>5}  {r["name"]:<32} {r["state"]:<34} {f(r["final_time"],".0f"):>9} {f(r["ss_time"],".0f"):>9} {f(r["wall_h"],".2f"):>6} {r["attempts"]:>8}')
    print();print('Todo terminado.' if not relaunch else f'Relanzar sólo estas tareas:  sbatch --array={",".join(map(str,relaunch))} <script> {a.plan}')
    return 0
if __name__=='__main__':sys.exit(main())
