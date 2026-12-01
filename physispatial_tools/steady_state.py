"""Steady state of a prism run: per-state summaries and the agreed stationarity criterion.

Offline:  python3 physispatial_tools/steady_state.py <run_folder> [<run_folder> ...] [--csv out.csv]
writes one row per run with the same columns as Rafa's resultados_ss.csv.
run.py --stop-at-ss uses the same functions, through Monitor, while the simulation runs.
Needs numpy and scipy (scipy.io.loadmat); it does not use pcdl."""
# Resumen en español (tarea 2 del traspaso sobre el coste de las simulaciones):
# - Se leen los estados guardados outputNNNNNNNN.xml (no initial.xml ni final.xml) con su _cells.mat,
#   usando las etiquetas de columnas del propio XML.
# - Por estado: células vivas (dead == 0), d_min (distancia media a la fuente de las 20 células vivas
#   más cercanas) y perfil de supervivencia (células vivas por intervalos de 40 µm de distancia a la
#   fuente, divididas por las del intervalo más poblado).
# - Distancia a la fuente = source_x - x, con source_x = 510 (centro de la placa de fuentes del prisma).
# - Criterio, sobre la ventana de los últimos 30 estados guardados (2.900 min con guardado cada 100 min):
#   células vivas y d_min con CV < 5 % y |cambio por pendiente| < 5 %, donde cambio por pendiente =
#   100 · b · (t_final - t_inicial) / media y b es la pendiente de la regresión lineal frente al tiempo;
#   perfil con desviación típica < 0,05 y |b · (t_final - t_inicial)| < 0,05 en cada intervalo.
# - first_ss_time: final de la primera ventana que cumple. sustained_ss_time: final de la primera ventana
#   de la racha que llega hasta el último estado (como en el CSV de Rafa).
# - Decisiones propias, pendientes de confirmar con el script de Rafa: desviación típica con ddof=0
#   (la de numpy), distancia desde x=510 y células a más de n_bins·40 µm contadas en el último intervalo.
import argparse,csv,json,math,re,sys
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
from scipy.io import loadmat
CRITERION=dict(window=30,sustained=10,relative_threshold_pct=5.0,profile_threshold_abs=0.05,
               n_nearest=20,bin_width_um=40.0,n_bins=25,source_x=510.0,ddof=0)
STATE_FILE=re.compile(r'output(\d{8})\.xml')
FRONT_MOVE_WARNING_UM=20.0 # aviso si el frente estacionario queda a menos de esto de donde empezó el tejido
def output_states(output_dir):
    """Ficheros outputNNNNNNNN.xml ordenados por índice."""
    files=[(int(m.group(1)),p) for p in Path(output_dir).iterdir() if (m:=STATE_FILE.fullmatch(p.name))]
    return [p for _,p in sorted(files)]
def read_cells(xml_path):
    """Tiempo, etiquetas {nombre: (fila, tamaño)} y matriz de células (filas = variables, columnas = células)."""
    xml_path=Path(xml_path);root=ET.parse(xml_path).getroot()
    sd=root.find('.//cellular_information//simplified_data')
    labels={l.text.strip():(int(l.get('index')),int(l.get('size'))) for l in sd.find('labels')}
    cells=np.atleast_2d(loadmat(xml_path.parent/sd.findtext('filename').strip())['cells'])
    return float(root.findtext('metadata/current_time')),labels,cells
def summarize_cells(x,dead,cfg=CRITERION):
    """Resumen de un estado a partir de las x de las células y de su indicador de muerte."""
    x=np.asarray(x,float);live=x[np.asarray(dead)==0]
    d=np.sort(cfg['source_x']-live)
    d_min=float(d[:cfg['n_nearest']].mean()) if len(d) else math.nan
    k=np.clip(np.floor(d/cfg['bin_width_um']).astype(int),0,cfg['n_bins']-1)
    counts=np.bincount(k,minlength=cfg['n_bins'])
    profile=counts/counts.max() if counts.max()>0 else np.zeros(cfg['n_bins'])
    return dict(live=int(len(live)),d_min=d_min,profile=profile.tolist(),counts=counts.tolist())
def summarize_state(xml_path,cfg=CRITERION):
    time,labels,cells=read_cells(xml_path)
    if 'position' not in labels or 'dead' not in labels:raise ValueError(f'{xml_path}: no position/dead columns in the cell labels')
    n=cells.shape[1] if cells.size else 0
    x=cells[labels['position'][0]] if n else np.zeros(0);dead=cells[labels['dead'][0]] if n else np.zeros(0)
    return dict(time=time,**summarize_cells(x,dead,cfg))
def trend(t,y,ddof=0):
    """Media, desviación típica y cambio por pendiente (b · (t_final - t_inicial)) de una serie."""
    t=np.asarray(t,float);y=np.asarray(y,float)
    b=float(np.polyfit(t,y,1)[0]) if len(t)>1 and np.ptp(t)>0 else 0.0
    return float(y.mean()),float(y.std(ddof=ddof)),b*float(t[-1]-t[0])
def evaluate_window(states,cfg=CRITERION):
    """Criterio sobre una ventana de estados (lista de resúmenes por estado)."""
    t=[s['time'] for s in states];rel=cfg['relative_threshold_pct'];absolute=cfg['profile_threshold_abs']
    out=dict(start=t[0],end=t[-1])
    for key in ('live','d_min'):
        y=[s[key] for s in states]
        if not all(math.isfinite(v) for v in y):out[key]=dict(mean=math.nan,cv=math.nan,change=math.nan,ss=False);continue
        mean,sd,change=trend(t,y,cfg['ddof'])
        cv=100*sd/mean if mean>0 else math.nan;change_pct=100*change/mean if mean>0 else math.nan
        out[key]=dict(mean=mean,cv=cv,change=change_pct,ss=bool(cv<rel and abs(change_pct)<rel))
    bins=[]
    for k in range(cfg['n_bins']):
        mean,sd,change=trend(t,[s['profile'][k] for s in states],cfg['ddof'])
        bins.append(dict(mean=mean,sd=sd,change=change,ss=bool(sd<absolute and abs(change)<absolute)))
    out.update(bins=bins,profile_ss=all(b['ss'] for b in bins),profile_sd=max(b['sd'] for b in bins),
               profile_change=max(abs(b['change']) for b in bins))
    out['ss']=out['live']['ss'] and out['d_min']['ss'] and out['profile_ss']
    return out
class Monitor:
    """Evaluación incremental para run.py --stop-at-ss: procesa cada estado nuevo en cuanto se puede leer
    entero, evalúa la ventana que acaba en él y cuenta cuántas ventanas seguidas cumplen el criterio.
    Una ventana sólo cuenta si empieza con el fármaco ya encendido (drug_time)."""
    def __init__(self,output_dir,cfg=CRITERION,drug_time=0.0):
        self.output_dir=Path(output_dir);self.cfg=dict(cfg);self.drug_time=drug_time
        self.states=[];self.evaluations=[];self.streak=0;self.first_ss_time=None;self.streak_start=None
    def add(self,summary):
        """Añade un estado; devuelve True cuando el criterio se cumple durante cfg['sustained'] ventanas seguidas."""
        self.states.append(summary);w=self.cfg['window']
        if len(self.states)<w:return False
        e=evaluate_window(self.states[-w:],self.cfg);e['eligible']=e['start']>=self.drug_time-1e-9;e['ss']=e['ss'] and e['eligible']
        self.evaluations.append(e)
        if e['ss']:
            self.streak+=1
            if self.streak==1:self.streak_start=e['end']
            if self.first_ss_time is None:self.first_ss_time=e['end']
        else:self.streak=0;self.streak_start=None
        return self.streak>=self.cfg['sustained']
    def poll(self):
        """Lee los estados nuevos que ya estén completos. Un XML a medio escribir no se puede leer:
        se deja para la siguiente llamada. Devuelve True si hay que parar."""
        stop=False
        for path in output_states(self.output_dir)[len(self.states):]:
            assert int(STATE_FILE.fullmatch(path.name).group(1))==len(self.states),path
            try:summary=summarize_state(path,self.cfg)
            except Exception:break
            stop=self.add(summary) or stop
            if stop:break
        return stop
    def summary(self):
        """Resumen para el manifest: tiempos del criterio y valores de la última ventana."""
        last=self.evaluations[-1] if self.evaluations else None;s=self.states[-1] if self.states else None
        out=dict(criterion=self.cfg,drug_time=self.drug_time,n_states=len(self.states),last_state_time=s['time'] if s else None,
                 reached=bool(self.streak>=self.cfg['sustained']),ss_time=self.streak_start if self.streak>=self.cfg['sustained'] else None,
                 first_ss_time=self.first_ss_time,current_streak=self.streak,
                 final_live_cells=s['live'] if s else None,final_d_min=s['d_min'] if s else None,initial_d_min=self.states[0]['d_min'] if s else None)
        if last:out.update(final_window_start=last['start'],final_live_cells_mean=last['live']['mean'],final_live_cells_cv=last['live']['cv'],
                           final_live_cells_change=last['live']['change'],final_d_min_mean=last['d_min']['mean'],final_d_min_cv=last['d_min']['cv'],
                           final_d_min_change=last['d_min']['change'],final_profile_sd=last['profile_sd'],final_profile_change=last['profile_change'],
                           final_profile=[b['mean'] for b in last['bins']])
        out['warnings']=front_warnings(out)
        return out
def front_warnings(summary):
    """Aviso de la tarea 1c: si el frente estacionario queda a menos de 20 µm de donde empezó el tejido,
    puede que el tejido empezara demasiado lejos de la fuente y no haya tenido que moverse."""
    a,b=summary.get('initial_d_min'),summary.get('final_d_min_mean')
    if a is None or b is None or not (math.isfinite(a) and math.isfinite(b)) or not summary.get('reached'):return []
    if abs(b-a)<FRONT_MOVE_WARNING_UM:
        return [f'steady-state front ({b:.1f} micron) is less than {FRONT_MOVE_WARNING_UM:g} micron from the initial front ({a:.1f} micron): '
                'the tissue may have started too far from the source and never had to move']
    return []
def analyze(states,cfg=CRITERION,drug_time=0.0):
    """Evaluación de todas las ventanas de una ejecución terminada, con las mismas reglas que Monitor."""
    m=Monitor('.',cfg,drug_time)
    for s in states:m.add(s)
    sustained=None
    if m.evaluations and m.evaluations[-1]['ss']:
        i=len(m.evaluations)-1
        while i>0 and m.evaluations[i-1]['ss']:i-=1
        sustained=m.evaluations[i]['end']
    return m,sustained
RAFA_COLUMNS=(['simulation','concentration','seed','n_states','n_bins','bin_width_um','relative_threshold_pct','profile_threshold_abs',
  'final_time','initial_live_cells','final_live_cells','minimum_live_cells','net_change_pct','final_window_start','final_mean_live_cells',
  'final_cv_pct','final_d_min','final_mean_d_min','final_profile_sd','final_profile_change','final_live_cells_mean','final_live_cells_cv',
  'final_live_cells_change','final_live_cells_ss','final_d_min_mean','final_d_min_cv','final_d_min_change','final_d_min_ss']
  +[f'final_bin_{k}_{v}' for k in range(1,26) for v in ('mean','sd','change','ss')]
  +['final_profile_ss','first_ss_time','sustained_ss_time','ss_final','extinction_final'])
def rafa_row(name,concentration,seed,states,monitor,sustained,cfg=CRITERION):
    """Fila con las columnas de resultados_ss.csv de Rafa (las ventanas que faltan quedan vacías)."""
    live=[s['live'] for s in states];last=monitor.evaluations[-1] if monitor.evaluations else None
    row=dict(simulation=name,concentration=concentration,seed=seed,n_states=len(states),n_bins=cfg['n_bins'],bin_width_um=cfg['bin_width_um'],
             relative_threshold_pct=cfg['relative_threshold_pct'],profile_threshold_abs=cfg['profile_threshold_abs'],final_time=states[-1]['time'],
             initial_live_cells=live[0],final_live_cells=live[-1],minimum_live_cells=min(live),
             net_change_pct=100*(live[-1]-live[0])/live[0] if live[0] else None,final_d_min=states[-1]['d_min'],
             first_ss_time=monitor.first_ss_time,sustained_ss_time=sustained,extinction_final=live[-1]==0)
    if last:
        row.update(final_window_start=last['start'],final_mean_live_cells=last['live']['mean'],final_cv_pct=last['live']['cv'],
                   final_mean_d_min=last['d_min']['mean'],final_profile_sd=last['profile_sd'],final_profile_change=last['profile_change'],
                   final_profile_ss=last['profile_ss'],ss_final=last['ss'])
        for key,label in (('live','live_cells'),('d_min','d_min')):
            for v in ('mean','cv','change','ss'):row[f'final_{label}_{v}']=last[key][v]
        for k,b in enumerate(last['bins'][:25],1):
            for v in ('mean','sd','change','ss'):row[f'final_bin_{k}_{v}']=b[v]
    return row
def load_run(path,cfg=CRITERION):
    """Resúmenes de todos los estados de una carpeta de ejecución (con output/) o de una carpeta de salida.
    Un último estado que no se pueda leer (ejecución cortada a medio guardar) se descarta con un aviso."""
    path=Path(path);output=path/'output' if (path/'output').is_dir() else path
    files=output_states(output)
    if not files:raise ValueError(f'{path}: no outputNNNNNNNN.xml states')
    states=[]
    for i,f in enumerate(files):
        try:states.append(summarize_state(f,cfg))
        except Exception as error:
            if i==len(files)-1:print(f'WARNING: {f} could not be read and is ignored ({error})',file=sys.stderr);break
            raise
    manifest=json.loads((path/'run_manifest.json').read_text()) if (path/'run_manifest.json').is_file() else {}
    settings=output/'PhysiCell_settings.xml'
    root=ET.parse(settings).getroot() if settings.is_file() else None
    def param(key,cast):
        if key in manifest:return manifest[key]
        if root is not None and root.findtext('user_parameters/'+key):return cast(root.findtext('user_parameters/'+key).strip())
        return None
    drug=manifest.get('drug_activation_time',param('time_remove_o2',float))
    return states,dict(name=path.name,concentration=manifest.get('concentration',param('drug_conc',float)),
                       seed=manifest.get('seed',param('random_seed',int)),drug_time=drug if drug is not None else 0.0)
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('runs',nargs='+',help='run folders (with output/) or output folders')
    p.add_argument('--csv',help='write the table here instead of standard output')
    for key,value in CRITERION.items():p.add_argument('--'+key.replace('_','-'),type=type(value),default=value,help=f'default {value}')
    a=p.parse_args();cfg={k:getattr(a,k) for k in CRITERION}
    rows=[]
    for run in a.runs:
        states,info=load_run(run,cfg);monitor,sustained=analyze(states,cfg,info['drug_time'])
        for w in front_warnings(dict(monitor.summary(),reached=sustained is not None,
                                     final_d_min_mean=monitor.evaluations[-1]['d_min']['mean'] if monitor.evaluations else None)):
            print(f'WARNING {info["name"]}: {w}',file=sys.stderr)
        rows.append(rafa_row(info['name'],info['concentration'],info['seed'],states,monitor,sustained,cfg))
    out=open(a.csv,'w',newline='') if a.csv else sys.stdout
    writer=csv.DictWriter(out,fieldnames=RAFA_COLUMNS,lineterminator='\n');writer.writeheader()
    for row in rows:writer.writerow({k:('' if row.get(k) is None else row.get(k)) for k in RAFA_COLUMNS})
    if a.csv:out.close()
if __name__=='__main__':main()
