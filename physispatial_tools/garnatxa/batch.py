"""Batches of prism simulations for SLURM arrays, with relaunch of only what is missing.

  batch.py run PLAN --root DIR (--line N | --name NAME) [--jobs 2]
      runs one simulation of the plan in DIR/NAME. Finished runs (FINISHED, STOPPED_AT_STEADY_STATE)
      are skipped; a run still active in another SLURM job is left alone; any other existing folder
      (cut by a power failure or the time limit, failed...) is renamed to NAME.attemptK, never deleted,
      and the simulation starts again. If the plan line has --keep-last N, the output is pruned when
      the run ends well (see prune below).
  batch.py status PLAN --root DIR [--per-task 2]
      state of every line and the array task ids to relaunch (sbatch --array=...).
  batch.py prune PLAN --root DIR [--dry-run]
      prunes the finished runs of the lines with --keep-last N that are not pruned yet (idempotent).

Plan: one simulation per line, 'NAME run.py-options... [--keep-last N]'; '#' starts a comment.
--output-root and --name are added here; --keep-last is an option of batch.py, removed before run.py.
An array task with --per-task 2 runs lines 2*ID and 2*ID+1.

Pruning (--keep-last N): only if the run is FINISHED, reached max_time and its last N saved states
(.xml and _cells.mat) and the _microenvironment0.mat of the last one are there. Inside output/ only,
it deletes the earlier states, the other _microenvironment0.mat, *_graph.txt, *_boolean_intracellular.csv,
*.svg, initial_* and final_* (the same state as the last one); the small metadata files
(PhysiCell_settings.xml, dictionaries.txt, rules...) and everything outside output/ are kept.
What was kept and deleted goes to pruned.json in the run folder."""
# Resumen en español: cada simulación del plan tiene su carpeta y su estado en run_manifest.json.
# Las tareas del array ejecutan una o dos líneas del plan (dos procesos de 1 hilo en segundo plano y
# wait, en el .sbatch). Si un apagón o el límite de tiempo cortan una simulación, su manifest se queda
# en RUNNING: "status" lo detecta (comprobando con squeue que su trabajo ya no existe) y dice qué tareas
# del array hay que relanzar; "run" aparta la carpeta cortada (la renombra, no la borra) y la repite.
# Poda (banco del ABC, decidida el 7-12-2026): con --keep-last 30 en la línea del plan, al acabar bien se
# guardan sólo los 30 últimos estados (la ventana que acaba en T) y el microentorno del último; si la
# simulación falla, se corta o le falta algo de la ventana, no se borra nada.
import argparse,datetime,json,os,re,resource,shlex,shutil,socket,subprocess,sys,time
from pathlib import Path
TOOLS=Path(__file__).resolve().parents[1]
DONE={'FINISHED','STOPPED_AT_STEADY_STATE'}
BATCH_OPTIONS=('--keep-last',)
def split_batch_options(args,where='plan'):
    """(opciones de run.py, {'keep_last': N o None}): quita de la línea las opciones propias de batch.py."""
    run_args=[];opts={'keep_last':None};i=0
    while i<len(args):
        a=args[i]
        if a=='--keep-last' or a.startswith('--keep-last='):
            if '=' in a:value=a.split('=',1)[1]
            elif i+1<len(args):value=args[i+1];i+=1
            else:raise ValueError(f'{where}: --keep-last needs a number')
            if not re.fullmatch(r'[1-9][0-9]*',value):raise ValueError(f'{where}: --keep-last must be a positive integer, not {value!r}')
            if opts['keep_last'] is not None:raise ValueError(f'{where}: repeated --keep-last')
            opts['keep_last']=int(value)
        else:run_args.append(a)
        i+=1
    return run_args,opts
def parse_plan(path):
    """[(nombre, opciones de run.py, opciones de batch.py)] en el orden del fichero."""
    plan=[];names=set()
    for number,line in enumerate(Path(path).read_text().splitlines(),1):
        words=shlex.split(line,comments=True)
        if not words:continue
        name,args=words[0],words[1:]
        if not re.fullmatch(r'[A-Za-z0-9_.+-]+',name) or name in names:raise ValueError(f'{path}:{number}: invalid or repeated name {name!r}')
        if any(a.startswith(('--output-root','--name','--prepare-only')) for a in args):raise ValueError(f'{path}:{number}: --output-root/--name/--prepare-only are set by batch.py')
        args,opts=split_batch_options(args,f'{path}:{number}')
        names.add(name);plan.append((name,args,opts))
    if not plan:raise ValueError(f'{path}: empty plan')
    return plan
def read_plan(path):
    """[(nombre, opciones de run.py)] en el orden del fichero, sin las opciones de batch.py."""
    return [(name,args) for name,args,_ in parse_plan(path)]
def read_plan_options(path):
    """{nombre: {'keep_last': N o None}}."""
    return {name:opts for name,_,opts in parse_plan(path)}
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
# --------------------------------------------------------------------------------------------------------------------
# Poda: patrones explícitos, sólo dentro de output/. Lo que no case con ninguno se queda.
STATE_FILE=re.compile(r'output(\d{8})(\.xml|_cells\.mat|_microenvironment0\.mat)')
DELETE_PATTERNS=(('graph',re.compile(r'.+_graph\.txt')),('boolean',re.compile(r'.+_boolean_intracellular\.csv')),
                 ('svg',re.compile(r'.+\.svg')),('initial_final',re.compile(r'(initial|final)([._].*)?')))
def prune_selection(run,keep_last):
    """(selección, None) si se puede podar: {'window': (primer, último índice), 'keep': [...], 'delete': [...]};
    (None, motivo) si no. No toca nada."""
    m=manifest_state(run)
    if not m:return None,'sin run_manifest.json'
    if m.get('state')!='FINISHED':return None,f'estado {m.get("state")}'
    if m.get('final_time') is None or m.get('max_time') is None or float(m['final_time'])<float(m['max_time'])-1.0:
        return None,f'no llegó a max_time ({m.get("final_time")} de {m.get("max_time")} min)'
    out=run/'output'
    if not out.is_dir():return None,'sin output/'
    states={}
    for p in out.iterdir():
        s=STATE_FILE.fullmatch(p.name)
        if s and p.is_file():states.setdefault(int(s.group(1)),{})[s.group(2)]=p
    indices=sorted(i for i,f in states.items() if '.xml' in f)
    if len(indices)<keep_last:return None,f'sólo {len(indices)} estados guardados, menos de {keep_last}'
    window=indices[-keep_last:]
    if window!=list(range(window[0],window[0]+keep_last)):return None,'la ventana tiene huecos'
    for i in window:
        for suffix in ('.xml','_cells.mat'):
            p=states[i].get(suffix)
            if p is None or p.stat().st_size==0:return None,f'falta o está vacío output{i:08d}{suffix}'
    last=states[window[-1]].get('_microenvironment0.mat')
    if last is None or last.stat().st_size==0:return None,f'falta el microentorno del último estado (output{window[-1]:08d})'
    keep={states[i][suffix] for i in window for suffix in ('.xml','_cells.mat')}|{last}
    delete=[p for p in sorted(out.iterdir()) if p.is_file() and p not in keep
            and (STATE_FILE.fullmatch(p.name) or any(r.fullmatch(p.name) for _,r in DELETE_PATTERNS))]
    return dict(window=(window[0],window[-1]),keep=sorted(keep),delete=delete),None
def prune(run,keep_last,dry_run=False):
    """Poda una simulación terminada. Devuelve {'result': 'podada' | 'ya podada' | 'no se poda', 'reason', 'files', 'bytes'}."""
    run=Path(run);sel,reason=prune_selection(run,keep_last)
    if sel is None:return dict(result='no se poda',reason=reason,files=0,bytes=0)
    if not sel['delete']:return dict(result='ya podada',reason=None,files=0,bytes=0)
    kinds={}
    for p in sel['delete']:
        kind='state' if STATE_FILE.fullmatch(p.name) else next(k for k,r in DELETE_PATTERNS if r.fullmatch(p.name))
        kinds[kind]=kinds.get(kind,0)+1
    size=sum(p.stat().st_size for p in sel['delete'])
    if dry_run:return dict(result='se podaría',reason=None,files=len(sel['delete']),bytes=size)
    for p in sel['delete']:p.unlink()
    m=manifest_state(run) or {};save=m.get('save_interval')
    record=dict(keep_last=keep_last,window_states=list(sel['window']),
                window_times_min=[sel['window'][0]*save,sel['window'][1]*save] if save else None,
                kept=[p.name for p in sel['keep']],deleted_files=len(sel['delete']),deleted_bytes=size,deleted_by_kind=kinds,
                date=datetime.datetime.now().isoformat(timespec='seconds'))
    previous=run/'pruned.json'
    if previous.is_file():
        try:old=json.loads(previous.read_text());record['deleted_files']+=old.get('deleted_files',0);record['deleted_bytes']+=old.get('deleted_bytes',0)
        except ValueError:pass
    previous.write_text(json.dumps(record,indent=2))
    return dict(result='podada',reason=None,files=len(sel['delete']),bytes=size)
# --------------------------------------------------------------------------------------------------------------------
def run_one(plan,root,name,jobs=2,python=sys.executable,keep_last=None):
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
    if keep_last is not None:
        # La poda nunca hace fallar la tarea: si algo va mal, la simulación queda entera y se puede podar después.
        try:res=prune(run,keep_last) if code==0 else dict(result='no se poda',reason='la simulación no acabó bien',files=0,bytes=0)
        except Exception as error:res=dict(result='no se poda',reason=f'error al podar: {error}',files=0,bytes=0)
        info.update(pruned=res['result'] in ('podada','ya podada'),prune_note=res['reason'] or f'{res["files"]} ficheros, {res["bytes"]/1e6:.0f} MB')
        print(f'{name}: poda: {res["result"]}'+(f' ({res["reason"]})' if res['reason'] else f', {res["files"]} ficheros, {res["bytes"]/1e6:.0f} MB'))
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
        tag=(f' (trabajo {job})' if job else '')+(' (podada)' if (run/'pruned.json').is_file() else '')
        rows.append(dict(line=i,task=i//per_task,name=name,state=state+tag,final_time=(m or {}).get('final_time'),
                         ss_time=ss.get('ss_time'),wall_h=(m or {}).get('wall_seconds',0)/3600 if m and m.get('wall_seconds') else None,attempts=attempts))
    return rows,sorted(relaunch)
def prune_plan(plan_options,root,dry_run=False):
    """Poda las simulaciones terminadas de las líneas con --keep-last. [(nombre, resultado)]."""
    out=[]
    for name,opts in plan_options.items():
        if opts['keep_last'] is None:continue
        run=root/name
        if not run.is_dir():out.append((name,dict(result='no se poda',reason='sin carpeta',files=0,bytes=0)));continue
        res=prune(run,opts['keep_last'],dry_run)
        if res['result']=='podada' and (run/'batch_info.json').is_file():
            try:info=json.loads((run/'batch_info.json').read_text());info.update(pruned=True,prune_note=f'podada después con batch.py prune: {res["files"]} ficheros');(run/'batch_info.json').write_text(json.dumps(info,indent=2))
            except ValueError:pass
        out.append((name,res))
    return out
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter);sub=p.add_subparsers(dest='command',required=True)
    q=sub.add_parser('run');q.add_argument('plan');q.add_argument('--root',required=True);g=q.add_mutually_exclusive_group(required=True)
    g.add_argument('--line',type=int);g.add_argument('--name');q.add_argument('--jobs',type=int,default=2)
    q=sub.add_parser('status');q.add_argument('plan');q.add_argument('--root',required=True);q.add_argument('--per-task',type=int,default=2)
    q=sub.add_parser('prune');q.add_argument('plan');q.add_argument('--root',required=True);q.add_argument('--dry-run',action='store_true')
    a=p.parse_args();parsed=parse_plan(a.plan);plan=[(n,args) for n,args,_ in parsed];options={n:o for n,_,o in parsed};root=Path(a.root).resolve()
    if a.command=='run':
        if a.name is not None and a.name not in dict(plan):p.error(f'{a.name} is not in {a.plan}')
        if a.line is not None and not 0<=a.line<len(plan):print(f'línea {a.line} fuera del plan ({len(plan)} líneas): nada que hacer');return 0
        name=a.name if a.name is not None else plan[a.line][0]
        return run_one(plan,root,name,a.jobs,keep_last=options[name]['keep_last'])
    if a.command=='prune':
        results=prune_plan(options,root,a.dry_run)
        for name,r in results:print(f'{name}: {r["result"]}'+(f' ({r["reason"]})' if r['reason'] else f', {r["files"]} ficheros, {r["bytes"]/1e6:.0f} MB'))
        done=[r for _,r in results if r['result'] in ('podada','se podaría')]
        print(f'\n{len(done)} {"se podarían" if a.dry_run else "podadas ahora"} ({sum(r["bytes"] for r in done)/1e9:.2f} GB); '
              f'{sum(r["result"]=="ya podada" for _,r in results)} ya podadas; {sum(r["result"]=="no se poda" for _,r in results)} sin podar; '
              f'{sum(o["keep_last"] is None for o in options.values())} líneas sin --keep-last (no se tocan).')
        return 0
    rows,relaunch=status(plan,root,a.per_task)
    print(f'{"línea":>5} {"tarea":>5}  {"nombre":<32} {"estado":<34} {"t final":>9} {"t estac.":>9} {"horas":>6} {"intentos":>8}')
    f=lambda v,fmt:'' if v is None else format(v,fmt)
    for r in rows:print(f'{r["line"]:>5} {r["task"]:>5}  {r["name"]:<32} {r["state"]:<34} {f(r["final_time"],".0f"):>9} {f(r["ss_time"],".0f"):>9} {f(r["wall_h"],".2f"):>6} {r["attempts"]:>8}')
    print();print('Todo terminado.' if not relaunch else f'Relanzar sólo estas tareas:  sbatch --array={",".join(map(str,relaunch))} <script> {a.plan}')
    return 0
if __name__=='__main__':sys.exit(main())
