"""Steady state of a prism run: per-state summaries and the agreed stationarity criterion.

Offline:  python3 physispatial_tools/steady_state.py <run_folder> [<run_folder> ...] [--csv out.csv]
writes one row per run with the same columns as the reference analysis (resultados_ss.csv).
run.py --stop-at-ss uses the same functions, through Monitor, while the simulation runs.
Needs numpy and scipy (scipy.io.loadmat); it does not use pcdl."""
# Resumen en español.
# Definiciones del análisis de referencia (scripts summaries.py y analizar_ss.py, versión del 1-12-2026),
# con las que se calculó resultados_ss.csv. Implementación propia, sin pandas ni pcdl.
# - Se leen los estados guardados outputNNNNNNNN.xml (no initial.xml ni final.xml) con su _cells.mat,
#   usando las etiquetas de columnas del propio XML.
# - Células vivas: dead == 0.
# - d_min: para cada vóxel fuente (centro 3D a partir del fichero de fuentes y del dominio de run.xml), media
#   de la distancia euclídea de sus 20 células vivas más cercanas; d_min es la menor de esas medias.
#   Sin células vivas, d_min es NaN ("censurado"). d_min_plane (distancia en x a x=510 de las 20 células
#   más avanzadas) se guarda sólo como diagnóstico: da de 1,5 a 4 µm menos.
# - Perfil de supervivencia: células vivas por intervalos de 40 µm de |x - 510| entre 0 y 1.000 µm, cerrados
#   por la derecha ((0,40], ..., (960,1000], con el 0 en el primero); las que quedan a más de 1.000 µm no
#   cuentan. Se divide por el intervalo más poblado.
# - Criterio, sobre la ventana de los últimos 30 estados guardados (2.900 min con guardado cada 100 min):
#   células vivas y d_min con CV < 5 % y |cambio por pendiente| < 5 %, donde cambio por pendiente =
#   100 · b · (t_final - t_inicial) / media y b es la pendiente de la regresión lineal frente al tiempo;
#   perfil con desviación típica < 0,05 y |b · (t_final - t_inicial)| < 0,05 en cada intervalo, y además
#   células vivas en todos los estados de la ventana. Desviaciones típicas con ddof = 1.
# - first_ss_time: final de la primera ventana que cumple. sustained_ss_time: final de la primera ventana
#   de la racha que llega hasta el último estado.
# - Para el ABC (decidido el 1-12-2026) se usa el conteo de células vivas por columna de x, sin normalizar
#   (counts_summary): el perfil normalizado depende del intervalo del fondo, que está un 5 a 10 % por encima de sus
#   vecinos y cambia con el prisma recortado o el tejido compactado. El perfil normalizado sigue en el criterio.
# - Una diferencia a propósito: el fichero de fuentes se lee como lo lee custom.cpp (siempre se salta la
#   primera línea). Con las fuentes tube, que llevan cabecera, es lo mismo que hace el análisis de referencia; así también
#   funciona con las fuentes originales, que no la llevan.
import argparse,csv,json,math,re,sys
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
from scipy.io import loadmat
from scipy.spatial import cKDTree
from scipy.stats import chi2
CRITERION=dict(window=30,sustained=10,relative_threshold_pct=5.0,profile_threshold_abs=0.05,
               n_nearest=20,bin_width_um=40.0,n_bins=25,source_x=510.0,ddof=1,d_min_threshold_pct=5.0)
BAND_UM=10.0 # banda de analizar_reduccion_tiempo.py (análisis de referencia): d_min a menos de 10 µm de su valor final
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
def source_positions(run_dir):
    """Centros 3D (µm) de los vóxeles fuente de una ejecución: user_parameters/blood_source_file y el dominio de
    config/run.xml (o, si no está, de output/PhysiCell_settings.xml). Centro = mínimo del dominio + (índice + 0,5)·dx.
    El fichero se lee como custom.cpp: se salta la primera línea y los índices se truncan a enteros."""
    run_dir=Path(run_dir)
    xml=next((p for p in (run_dir/'config/run.xml',run_dir/'output/PhysiCell_settings.xml') if p.is_file()),None)
    if xml is None:raise ValueError(f'{run_dir}: no config/run.xml or output/PhysiCell_settings.xml to locate the drug sources')
    root=ET.parse(xml).getroot();path=run_dir/root.findtext('user_parameters/blood_source_file').strip()
    lines=[l for l in path.read_text().split('\n')[1:] if l.strip()]
    index=np.array([[int(float(v)) for v in l.split('\t')[:3]] for l in lines],float)
    origin=np.array([float(root.findtext('domain/'+k)) for k in ('x_min','y_min','z_min')])
    spacing=np.array([float(root.findtext('domain/'+k)) for k in ('dx','dy','dz')])
    return origin+(index+0.5)*spacing
def profile_counts(distance,cfg=CRITERION):
    """Células por intervalo de distancia, como pandas.cut(..., include_lowest=True): intervalos cerrados por la
    derecha y el primero también por la izquierda; las distancias fuera de [0, n_bins·ancho] no cuentan."""
    edges=np.linspace(0,cfg['n_bins']*cfg['bin_width_um'],cfg['n_bins']+1);d=np.asarray(distance,float)
    i=np.searchsorted(edges,d,side='left');i[d==edges[0]]=1
    keep=(i>=1)&(i<=cfg['n_bins'])
    return np.bincount(i[keep]-1,minlength=cfg['n_bins'])
def summarize_cells(positions,dead,sources,cfg=CRITERION):
    """Resumen de un estado a partir de las posiciones (n x 3), del indicador de muerte y de los centros de las fuentes."""
    positions=np.asarray(positions,float).reshape(-1,3);live=positions[np.asarray(dead)==0]
    if len(live):
        k=min(cfg['n_nearest'],len(live))
        distances,_=cKDTree(live).query(np.asarray(sources,float),k=k)
        d_min=float(np.asarray(distances).reshape(len(sources),k).mean(axis=1).min())
        d_min_plane=float(np.sort(cfg['source_x']-live[:,0])[:cfg['n_nearest']].mean())
    else:d_min=d_min_plane=math.nan
    counts=profile_counts(np.abs(live[:,0]-cfg['source_x']),cfg)
    profile=counts/counts.max() if counts.max()>0 else np.zeros(cfg['n_bins'])
    return dict(live=int(len(live)),d_min=d_min,d_min_plane=d_min_plane,profile=profile.tolist(),counts=counts.tolist())
def summarize_state(xml_path,sources,cfg=CRITERION):
    time,labels,cells=read_cells(xml_path)
    if 'position' not in labels or 'dead' not in labels:raise ValueError(f'{xml_path}: no position/dead columns in the cell labels')
    n=cells.shape[1] if cells.size else 0;i=labels['position'][0]
    positions=cells[i:i+3].T if n else np.zeros((0,3));dead=cells[labels['dead'][0]] if n else np.zeros(0)
    return dict(time=time,**summarize_cells(positions,dead,sources,cfg))
def trend(t,y,ddof=1):
    """Media, desviación típica y cambio por pendiente (b · (t_final - t_inicial)) de una serie."""
    t=np.asarray(t,float);y=np.asarray(y,float)
    b=float(np.polyfit(t-t[0],y,1)[0]) if len(t)>1 and np.ptp(t)>0 else 0.0
    return float(y.mean()),float(y.std(ddof=ddof)),b*float(t[-1]-t[0])
def band_entry(times,d_min,reference,tolerance=BAND_UM):
    """Como analizar_reduccion_tiempo.py del análisis de referencia: primera vez que d_min entra en la banda reference ± tolerance
    y momento desde el que ya no sale (el estado siguiente a la última salida). NaN si no entra o si sale al final."""
    t=np.round(np.asarray(times,float),2);d=np.asarray(d_min,float)
    inside=np.isfinite(d)&(np.abs(d-reference)<tolerance);ins=np.flatnonzero(inside);out=np.flatnonzero(~inside)
    first=float(t[ins[0]]) if len(ins) else math.nan
    if not len(out):sustained=float(t[0])
    elif out[-1]==len(t)-1:sustained=math.nan
    else:sustained=float(t[out[-1]+1])
    return first,sustained
def evaluate_window(states,cfg=CRITERION):
    """Criterio sobre una ventana de estados (lista de resúmenes por estado)."""
    t=[s['time'] for s in states];rel=cfg['relative_threshold_pct'];absolute=cfg['profile_threshold_abs']
    out=dict(start=t[0],end=t[-1])
    for key in ('live','d_min'):
        # El umbral de d_min se puede separar del de las células vivas (por defecto, el mismo 5 % acordado).
        rel=cfg['relative_threshold_pct'] if key=='live' else cfg.get('d_min_threshold_pct',cfg['relative_threshold_pct'])
        y=[s[key] for s in states]
        if not all(math.isfinite(v) for v in y):out[key]=dict(mean=math.nan,cv=math.nan,change=math.nan,ss=False);continue
        mean,sd,change=trend(t,y,cfg['ddof'])
        cv=100*sd/mean if mean>0 else math.nan;change_pct=100*change/mean if mean>0 else math.nan
        out[key]=dict(mean=mean,cv=cv,change=change_pct,ss=bool(cv<rel and abs(change_pct)<rel))
    bins=[]
    for k in range(cfg['n_bins']):
        mean,sd,change=trend(t,[s['profile'][k] for s in states],cfg['ddof'])
        bins.append(dict(mean=mean,sd=sd,change=change,ss=bool(sd<absolute and abs(change)<absolute)))
    # Como en el análisis de referencia: el perfil sólo cuenta como estacionario si hay células vivas en todos los estados de la ventana.
    out.update(bins=bins,profile_ss=all(b['ss'] for b in bins) and min(s['live'] for s in states)>0,
               profile_sd=max(b['sd'] for b in bins),profile_change=max(abs(b['change']) for b in bins))
    out['ss']=out['live']['ss'] and out['d_min']['ss'] and out['profile_ss']
    return out
class Monitor:
    """Evaluación incremental para run.py --stop-at-ss: procesa cada estado nuevo en cuanto se puede leer
    entero, evalúa la ventana que acaba en él y cuenta cuántas ventanas seguidas cumplen el criterio.
    Una ventana sólo cuenta si empieza con el fármaco ya encendido (drug_time)."""
    def __init__(self,output_dir,cfg=CRITERION,drug_time=0.0,sources=None):
        self.output_dir=Path(output_dir);self.cfg=dict(cfg);self.drug_time=drug_time;self.sources=sources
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
        if self.sources is None:self.sources=source_positions(self.output_dir.parent)
        for path in output_states(self.output_dir)[len(self.states):]:
            assert int(STATE_FILE.fullmatch(path.name).group(1))==len(self.states),path
            try:summary=summarize_state(path,self.sources,self.cfg)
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
                 final_live_cells=s['live'] if s else None,final_d_min=s['d_min'] if s else None,initial_d_min=self.states[0]['d_min'] if s else None,
                 final_d_min_plane=s.get('d_min_plane') if s else None)
        if last:out.update(final_window_start=last['start'],final_live_cells_mean=last['live']['mean'],final_live_cells_cv=last['live']['cv'],
                           final_live_cells_change=last['live']['change'],final_d_min_mean=last['d_min']['mean'],final_d_min_cv=last['d_min']['cv'],
                           final_d_min_change=last['d_min']['change'],final_profile_sd=last['profile_sd'],final_profile_change=last['profile_change'],
                           final_profile=[b['mean'] for b in last['bins']])
        if len(self.states)>=self.cfg['window']:out.update(counts_summary(self.states,self.cfg))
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
SUMMARY_COLUMNS=(['simulation','concentration','seed','n_states','n_bins','bin_width_um','relative_threshold_pct','profile_threshold_abs',
  'final_time','initial_live_cells','final_live_cells','minimum_live_cells','net_change_pct','final_window_start','final_mean_live_cells',
  'final_cv_pct','final_d_min','final_mean_d_min','final_profile_sd','final_profile_change','final_live_cells_mean','final_live_cells_cv',
  'final_live_cells_change','final_live_cells_ss','final_d_min_mean','final_d_min_cv','final_d_min_change','final_d_min_ss']
  +[f'final_bin_{k}_{v}' for k in range(1,26) for v in ('mean','sd','change','ss')]
  +['final_profile_ss','first_ss_time','sustained_ss_time','ss_final','extinction_final'])
def summary_row(name,concentration,seed,states,monitor,sustained,cfg=CRITERION):
    """Fila con las columnas de resultados_ss.csv del análisis de referencia (las ventanas que faltan quedan vacías)."""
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
    sources=source_positions(output.parent);states=[]
    for i,f in enumerate(files):
        try:states.append(summarize_state(f,sources,cfg))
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
    return states,dict(name=(path if output!=path else path.parent).name,concentration=manifest.get('concentration',param('drug_conc',float)),
                       seed=manifest.get('seed',param('random_seed',int)),drug_time=drug if drug is not None else 0.0)
def counts_summary(states,cfg=CRITERION):
    """Resumen para el ABC (decidido el 1-12-2026): células vivas por columna de x (los mismos intervalos de 40 µm
    que el perfil, sin normalizar), media y desviación típica en la última ventana. A diferencia del perfil normalizado,
    no depende del intervalo más poblado, así que se puede comparar entre configuraciones (prisma recortado, tejido
    compactado). El perfil normalizado se sigue usando para el criterio de estacionario."""
    window=states[-cfg['window']:];c=np.array([s['counts'] for s in window],float)
    return dict(final_counts_mean=c.mean(axis=0).tolist(),final_counts_sd=c.std(axis=0,ddof=cfg['ddof']).tolist() if len(c)>1 else [0.0]*c.shape[1],
                final_counts_window=[window[0]['time'],window[-1]['time']])
COUNT_COLUMNS=['simulation','concentration','seed','n_states','window_start','window_end','final_mean_live_cells','final_mean_d_min']+\
    [f'count_{k}_{v}' for k in range(1,26) for v in ('mean','sd')]
def counts_row(name,concentration,seed,states,monitor,cfg=CRITERION):
    """Fila del resumen de conteos por columna para el ABC (vacía si no hay una ventana completa)."""
    row=dict(simulation=name,concentration=concentration,seed=seed,n_states=len(states))
    if len(states)<cfg['window']:return row
    s=counts_summary(states,cfg);last=monitor.evaluations[-1]
    row.update(window_start=s['final_counts_window'][0],window_end=s['final_counts_window'][1],final_mean_live_cells=last['live']['mean'],final_mean_d_min=last['d_min']['mean'])
    for k,(m,sd) in enumerate(zip(s['final_counts_mean'][:25],s['final_counts_sd'][:25]),1):row[f'count_{k}_mean']=m;row[f'count_{k}_sd']=sd
    return row
def write_series(states,path,cfg=CRITERION):
    """Serie por estado: las columnas de los serie_*.csv del análisis de referencia que hacen falta (perfil normalizado bin_k), más
    d_min_plane y el conteo de células vivas por columna (count_k)."""
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['time','live_cells','d_min','d_min_censored','d_min_plane']+[f'bin_{k}' for k in range(1,cfg['n_bins']+1)]+[f'count_{k}' for k in range(1,cfg['n_bins']+1)])
        for s in states:w.writerow([s['time'],s['live'],'' if not math.isfinite(s['d_min']) else s['d_min'],not math.isfinite(s['d_min']),
                                    '' if not math.isfinite(s['d_min_plane']) else s['d_min_plane']]+s['profile']+s['counts'])
# ----------------------------------------------------------------------------------------------------------------------------
# Criterio E2 (4-12-2026), calibrado con el ruido. Va al lado del criterio del análisis de referencia, que no cambia (resultados_ss.csv, Monitor y
# run.py --stop-at-ss siguen igual). Los resúmenes se calculan siempre; el criterio es sólo una etiqueta.
# - Ventana de 30 estados (2.900 min). Cumple si: |cambio por pendiente de d_min| < d_min_drift_um; |cambio por pendiente de las
#   células vivas| < live_drift_sqrtN·sqrt(N); y Q = suma sobre las columnas de x con n_j >= count_min de
#   (cambio por pendiente_j / (count_noise_factor·sqrt(n_j)))² por debajo del cuantil profile_quantile de chi² con J columnas.
#   Sin el CV: mide el ruido, no si la serie se mueve.
# - Histéresis: estable tras on ventanas seguidas que cumplen; deja de serlo tras off ventanas seguidas que fallan.
# - Modo lento, prueba de EQUIVALENCIA (TOST) sobre los últimos slow_states estados (9.900 min), para d_min, las células vivas y
#   cada columna de x con n_j >= count_min: pendiente b por mínimos cuadrados y su error típico con ruido AR(1) (sigma de los residuos
#   del tramo, rho fija calibrada). Pasa si |b|·H + equiv_z·error·H < tolerancia, con H = slow_horizon_min (10.000 min): la deriva
#   que acumularía en los próximos 10.000 min, con un 95 % de confianza por cada lado, no llega a una desviación típica entre semillas
#   (seed_sd_*). El perfil pasa si pasan todas sus columnas (intersección-unión). Al lado, la versión de SIGNIFICACIÓN, sólo para
#   comparar (slow_sig_ok): |b|/error < sig_z en d_min y en células vivas, y suma de (b_j/error_j)² por debajo del cuantil 0,95 de chi².
# - Estacionaria en un estado = estable por histéresis y equivalencia en el modo lento (stationary_sig: con la significación). "Desde":
#   el último momento en que empezaron, sin interrumpirse, las dos cosas (el final de la primera ventana de la racha que dio la
#   estabilidad, como sustained_ss_time).
# Calibración (38 simulaciones del 1 al 4-12-2026, residuos sin tendencia cuadrática desde los
# 15.000 min, autocorrelación de d_min a 100 min de 0,93): deriva nula de d_min en una ventana de 2,36 µm (mediana) y en 100 estados
# de 1,92 µm con un AR(1); de las células vivas, 0,56·sqrt(N); de los conteos, 0,70·sqrt(n_j). Umbrales = 2,5 desviaciones típicas:
# con 2, una serie estacionaria sintética con ese ruido sólo salía estacionaria el 86 a 88 % de las veces; con 2,5, el 97 %.
# Ruido entre semillas de la media de una ventana (15 grupos de semillas, a los 20.000, 25.000 y 30.000 min): d_min de 2,2 a 2,7 µm,
# células vivas de 0,58 a 0,73·sqrt(N), una columna de 0,55 a 0,77·sqrt(n_j). Tolerancias: 2,5 µm (0,25 µm por 1.000 min), 0,65·sqrt(N)
# y 0,65·sqrt(n_j) en 10.000 min.
E2=dict(window=30,on=10,off=5,d_min_drift_um=6.0,live_drift_sqrtN=1.4,count_noise_factor=0.70,count_min=5.0,profile_quantile=0.999,
        slow_states=100,slow_horizon_min=10000.0,seed_sd_d_min_um=2.5,seed_sd_live_sqrtN=0.65,seed_sd_count_sqrtn=0.65,
        ar_rho_d_min=0.93,ar_rho_live=0.90,ar_rho_count=0.90,equiv_z=1.645,sig_z=1.96)
_AR1_FACTOR={}
def ar1_slope_se(t,y,rho):
    """Pendiente por mínimos cuadrados (por minuto) y su error típico con ruido AR(1): sigma de los residuos del ajuste lineal y la
    autocorrelación rho entre estados consecutivos (fija, calibrada). Tiempos equiespaciados."""
    t=np.asarray(t,float);y=np.asarray(y,float);x=t-t.mean();b=float(x@(y-y.mean())/(x@x));res=y-y.mean()-b*x
    sigma=float(res.std(ddof=2)) if len(y)>2 else 0.0;key=(len(t),round(rho,6))
    if key not in _AR1_FACTOR:
        u=np.arange(len(t),dtype=float);u-=u.mean();w=u/(u@u);i=np.arange(len(t));_AR1_FACTOR[key]=float(w@(rho**np.abs(i[:,None]-i[None,:]))@w)
    dt=(t[-1]-t[0])/(len(t)-1) if len(t)>1 else 1.0
    return b,sigma*math.sqrt(_AR1_FACTOR[key])/dt
def e2_slow(states,cfg=E2):
    """Prueba del modo lento sobre un tramo de estados: equivalencia (y significación, para comparar) para d_min, células vivas y
    columnas de x. Devuelve las pendientes en µm (o células) por 1.000 min, la deriva en H con su semiintervalo y los aciertos."""
    t=[s['time'] for s in states];d=[s['d_min'] for s in states];live=[float(s['live']) for s in states];H=cfg['slow_horizon_min']
    if not all(math.isfinite(v) for v in d) or min(live)<=0:return dict(slow_ok=False,slow_sig_ok=False,d_min_rate=math.nan,d_min_halfwidth=math.nan)
    out={}
    b,se=ar1_slope_se(t,d,cfg['ar_rho_d_min']);out.update(d_min_rate=1000*b,d_min_halfwidth=1000*cfg['equiv_z']*se,
        d_min_eq=abs(b)*H+cfg['equiv_z']*se*H<cfg['seed_sd_d_min_um'],d_min_sig=(abs(b)<cfg['sig_z']*se) if se>0 else b==0)
    b,se=ar1_slope_se(t,live,cfg['ar_rho_live']);N=sum(live)/len(live)
    out.update(live_rate=1000*b,live_eq=abs(b)*H+cfg['equiv_z']*se*H<cfg['seed_sd_live_sqrtN']*math.sqrt(N),live_sig=(abs(b)<cfg['sig_z']*se) if se>0 else b==0)
    C=np.array([s['counts'] for s in states],float);nbar=C.mean(axis=0);cols=np.flatnonzero(nbar>=cfg['count_min']);eq=[];z2=0.0
    for j in cols:
        b,se=ar1_slope_se(t,C[:,j],cfg['ar_rho_count']);eq.append(abs(b)*H+cfg['equiv_z']*se*H<cfg['seed_sd_count_sqrtn']*math.sqrt(nbar[j]))
        z2+=(b/se)**2 if se>0 else 0.0
    out.update(profile_eq=bool(cols.size) and all(eq),profile_eq_fraction=(sum(eq)/len(eq)) if eq else math.nan,
               profile_sig=bool(cols.size) and z2<chi2.ppf(0.95,len(cols)))
    out['slow_ok']=out['d_min_eq'] and out['live_eq'] and out['profile_eq'];out['slow_sig_ok']=out['d_min_sig'] and out['live_sig'] and out['profile_sig']
    return out
E2_TIMES=(15000.0,20000.0,25000.0,30000.0)
def e2_window(states,cfg=E2):
    """Criterio E2 sobre una ventana de estados (lista de resúmenes por estado, con time, live, d_min y counts)."""
    t=[s['time'] for s in states];d=[s['d_min'] for s in states];live=[float(s['live']) for s in states]
    out=dict(start=t[0],end=t[-1])
    if not all(math.isfinite(v) for v in d) or min(live)<=0:
        out.update(d_min_drift=math.nan,live_drift=math.nan,profile_Q=math.nan,profile_J=0,ok=False);return out
    out['d_min_drift']=trend(t,d)[2];out['live_drift']=trend(t,live)[2];N=sum(live)/len(live)
    C=np.array([s['counts'] for s in states],float);nbar=C.mean(axis=0);cols=np.flatnonzero(nbar>=cfg['count_min'])
    Q=float(sum((trend(t,C[:,j])[2]/(cfg['count_noise_factor']*math.sqrt(nbar[j])))**2 for j in cols));J=len(cols)
    out.update(profile_Q=Q,profile_J=J,profile_threshold=float(chi2.ppf(cfg['profile_quantile'],J)) if J else math.nan)
    out['d_min_ok']=abs(out['d_min_drift'])<cfg['d_min_drift_um'];out['live_ok']=abs(out['live_drift'])<cfg['live_drift_sqrtN']*math.sqrt(N)
    out['profile_ok']=bool(J) and Q<out['profile_threshold'];out['ok']=out['d_min_ok'] and out['live_ok'] and out['profile_ok']
    return out
def e2_hysteresis(oks,on,off):
    """Histéresis sobre la secuencia de ventanas que cumplen (True) o no: estable tras on seguidas que cumplen, deja de serlo tras off
    seguidas que fallan. Devuelve, para cada ventana, (estable, índice de la primera ventana de la racha que dio la estabilidad o None)."""
    out=[];passes=fails=0;stable=False;start=None
    for i,ok in enumerate(oks):
        passes,fails=(passes+1,0) if ok else (0,fails+1)
        if not stable and passes>=on:stable=True;start=i-on+1
        elif stable and fails>=off:stable=False;start=None
        out.append((stable,start))
    return out
def e2_analyze(states,cfg=E2):
    """Evalúa E2 en cada estado desde el primero con una ventana completa. Una entrada por estado evaluado."""
    W,n=cfg['window'],cfg['slow_states'];slow_since=since=None
    evals=[e2_window(states[i-W+1:i+1],cfg) for i in range(W-1,len(states))]
    for e,(stable,start) in zip(evals,e2_hysteresis([e['ok'] for e in evals],cfg['on'],cfg['off'])):e['stable']=stable;e['stable_since']=None if start is None else evals[start]['end']
    for i,e in zip(range(W-1,len(states)),evals):
        e.update(e2_slow(states[i-n+1:i+1],cfg) if i>=n-1 else dict(slow_ok=False,slow_sig_ok=False,d_min_rate=math.nan,d_min_halfwidth=math.nan))
        slow_since=(slow_since if slow_since is not None else e['end']) if e['slow_ok'] else None
        e.update(stationary=e['stable'] and e['slow_ok'],stationary_sig=e['stable'] and e['slow_sig_ok'])
        since=(since if since is not None else max(e['stable_since'],slow_since)) if e['stationary'] else None
        e['since']=since
    return evals
def e2_at(evals,T):
    """Evaluación del estado que acaba en T (el último con end <= T + 1 min), o None si la simulación no llega a T. El minuto de
    margen es porque PhysiCell guarda en tiempos como 29.999,99 o 30.000,01."""
    ok=[e for e in evals if e['end']<=T+1.0]
    return ok[-1] if ok and evals[-1]['end']>=T-1.0 else None
def e2_columns(times=E2_TIMES):
    return (['simulation','concentration','seed','n_states','final_time','d_min_window_mean','live_window_mean','stationary','stationary_since',
             'stationary_sig','stable','d_min_drift_um','live_drift','profile_Q','profile_J','profile_threshold','d_min_rate_um_per_1000min',
             'd_min_halfwidth_um_per_1000min','d_min_eq','live_rate_per_1000min','live_eq','profile_eq_fraction','profile_eq']
            +[f'{k}_{T:g}' for T in times for k in ('d_min','stationary','stationary_sig','since','d_min_rate_um_per_1000min')])
def e2_row(name,concentration,seed,states,evals,times=E2_TIMES,cfg=E2):
    """Fila de E2: resúmenes de la última ventana (siempre), la etiqueta al final y, para cada T, d_min de la ventana que acaba en T y la etiqueta."""
    W=cfg['window'];row=dict(simulation=name,concentration=concentration,seed=seed,n_states=len(states),final_time=states[-1]['time'])
    if len(states)>=W:
        last=states[-W:];row['d_min_window_mean']=float(np.mean([s['d_min'] for s in last]));row['live_window_mean']=float(np.mean([s['live'] for s in last]))
    if evals:
        e=evals[-1];row.update(stationary=e['stationary'],stationary_since=e['since'],stationary_sig=e['stationary_sig'],stable=e['stable'],
                               d_min_drift_um=e['d_min_drift'],live_drift=e['live_drift'],profile_Q=e['profile_Q'],profile_J=e['profile_J'],
                               profile_threshold=e.get('profile_threshold'),d_min_rate_um_per_1000min=e['d_min_rate'],d_min_halfwidth_um_per_1000min=e['d_min_halfwidth'],
                               d_min_eq=e.get('d_min_eq'),live_rate_per_1000min=e.get('live_rate'),live_eq=e.get('live_eq'),
                               profile_eq_fraction=e.get('profile_eq_fraction'),profile_eq=e.get('profile_eq'))
    tt=np.array([s['time'] for s in states])
    for T in times:
        e=e2_at(evals,T)
        if e is None:continue
        i=int(np.searchsorted(tt,e['end']+1e-3))-1
        row.update({f'd_min_{T:g}':float(np.mean([s['d_min'] for s in states[i-W+1:i+1]])),f'stationary_{T:g}':e['stationary'],
                    f'stationary_sig_{T:g}':e['stationary_sig'],f'since_{T:g}':e['since'],f'd_min_rate_um_per_1000min_{T:g}':e['d_min_rate']})
    return row
# ----------------------------------------------------------------------------------------------------------------------------
# Perfil de concentración del fármaco y profundidad de penetración P (4-12-2026, resúmenes candidatos para el ABC).
# - Se lee el sustrato (drug_A) de output*_microenvironment0.mat (filas x, y, z, volumen y un sustrato por fila, en el orden de
#   <variables> del XML) en los estados de la ventana (los window últimos hasta --until).
# - Interior del tubo: vóxeles con y, z dentro de la placa de fuentes de la ejecución (en el dominio centrado, de -80 a 120 µm) y del
#   lado del tejido (x < source_x). Perfil por loncha de x (media de esos vóxeles) y por las mismas 25 columnas de 40 µm de distancia a
#   la fuente que los conteos, promediado en la ventana.
# - C de la fuente: media del sustrato en los vóxeles de la placa. P: distancia a la que el perfil por loncha cae por debajo de
#   threshold_frac·C (interpolación lineal de log c entre lonchas). Con el umbral relativo e^-3, P = 3·lambda en un campo
#   exponencial c = C·exp(-d/lambda): depende sólo de lambda = sqrt(D/k), no de C. lambda_fit: ajuste de log c entre la fuente y P.
#   e^-3 y no e^-2 (elegido el 4-12-2026, tras el piloto de la ruta B): con lambda = 34 µm, el menor valor previsto,
#   P vale 92 µm (4,6 vóxeles de 20 µm) en lugar de 60 µm (3,0 vóxeles), y con lambda = 140 µm sigue lejos de la tapa del prisma.
DRUG=dict(substrate='drug_A',threshold_frac=math.exp(-3),window=30)
def read_substrate(xml_path,name):
    """Coordenadas de los centros de vóxel y valores de un sustrato en un outputNNNNNNNN.xml."""
    xml_path=Path(xml_path);me=ET.parse(xml_path).getroot().find('.//microenvironment')
    names=[v.get('name') for v in me.find('.//variables')]
    m=loadmat(xml_path.parent/me.find('.//data').findtext('filename').strip())['multiscale_microenvironment']
    return m[0],m[1],m[2],m[4+names.index(name)]
def has_microenvironment(xml_path):
    """Si el estado tiene su fichero de microentorno (_microenvironment0.mat): las salidas podadas sólo lo guardan en el último estado."""
    xml_path=Path(xml_path);me=ET.parse(xml_path).getroot().find('.//microenvironment')
    name=me.find('.//data').findtext('filename').strip() if me is not None and me.find('.//data') is not None else None
    return bool(name) and (xml_path.parent/name).is_file()
def drug_profile(run,until=None,cfg=DRUG,source_x=CRITERION['source_x'],bin_width=CRITERION['bin_width_um'],n_bins=CRITERION['n_bins']):
    """Perfil del sustrato por columna (25 de 40 µm), su C en la fuente, P y lambda ajustada, en la ventana que acaba en until (o al final).
    Promedia los estados de la ventana que tienen microentorno: todos en una salida completa, sólo el último en una salida podada
    (el campo del fármaco es estacionario mucho antes de T, así que la diferencia es de 1e-5 relativo). window_start y window_end son los
    del primer y último estado usados."""
    run=Path(run);output=run/'output' if (run/'output').is_dir() else run
    files=[(float(ET.parse(f).getroot().findtext('metadata/current_time')),f) for f in output_states(output)]
    files=[(t,f) for t,f in files if until is None or t<=until+1.0][-cfg['window']:]
    files=[(t,f) for t,f in files if has_microenvironment(f)]
    if not files:raise ValueError(f'{run}: no state with a microenvironment file in the window for the drug profile')
    src=source_positions(output.parent);slices=None;plate=[]
    for t,f in files:
        x,y,z,c=read_substrate(f,cfg['substrate']);dx=float(np.min(np.diff(np.unique(x))))
        inside=(y>=src[:,1].min()-dx/2)&(y<=src[:,1].max()+dx/2)&(z>=src[:,2].min()-dx/2)&(z<=src[:,2].max()+dx/2)
        plate.append(float(c[inside&(np.abs(x-source_x)<dx/2)].mean()))
        xs=np.unique(x[inside&(x<source_x-dx/2)]);prof=np.array([c[inside&(x==v)].mean() for v in xs])
        slices=prof if slices is None else slices+prof
    prof=slices/len(files);d=source_x-xs;order=np.argsort(d);d,prof=d[order],prof[order];C=float(np.mean(plate))
    edges=np.linspace(0,n_bins*bin_width,n_bins+1);k=np.searchsorted(edges,d,side='left')
    cols=[float(prof[k==j].mean()) if np.any(k==j) else math.nan for j in range(1,n_bins+1)]
    thr=cfg['threshold_frac']*C;below=np.flatnonzero(prof<thr);P=math.nan;lam=math.nan
    if len(below) and below[0]>0:
        i=below[0];a,b=math.log(prof[i-1]),math.log(prof[i]);P=float(d[i-1]+(d[i]-d[i-1])*(a-math.log(thr))/(a-b))
        sel=d<=P
        if sel.sum()>=2:lam=float(-1/np.polyfit(d[sel],np.log(prof[sel]),1)[0])
    return dict(window_start=files[0][0],window_end=files[-1][0],c_source=C,threshold=thr,P_um=P,lambda_fit_um=lam,
                **{f'drug_{j}':v for j,v in enumerate(cols,1)})
DRUG_COLUMNS=['simulation','concentration','seed','window_start','window_end','c_source','threshold','P_um','lambda_fit_um']+[f'drug_{k}' for k in range(1,26)]
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('runs',nargs='+',help='run folders (with output/) or output folders')
    p.add_argument('--csv',help='write the table here instead of standard output')
    p.add_argument('--series-dir',help='also write the per-state series (time, live cells, d_min, profile, counts) as serie_<run>.csv here')
    p.add_argument('--counts-csv',help='also write the ABC summary: live cells per x column (40 micron bins), mean and sd over the last window')
    p.add_argument('--until',type=float,help='analyse only the states up to this time (min), e.g. 20000 for the route-B summaries of runs that went on to 30000')
    p.add_argument('--drug-csv',help='also write the drug_A concentration profile per x column (same 25 columns of 40 micron), C at the source and the penetration depth P, averaged over the last window (up to --until)')
    p.add_argument('--drug-threshold-frac',type=float,default=DRUG['threshold_frac'],help='P is where the profile falls below this fraction of C; default e^-3 (P = 3 lambda in an exponential field)')
    for key,value in CRITERION.items():p.add_argument('--'+key.replace('_','-'),type=type(value),default=value,help=f'default {value}')
    p.add_argument('--e2-csv',help='also write the noise-calibrated E2 criterion: last-window summaries, label, since when, and the label at --e2-times')
    p.add_argument('--e2-times',default=','.join(f'{T:g}' for T in E2_TIMES),help='comma-separated times (min) for the E2 table; default %(default)s')
    for key,value in E2.items():p.add_argument('--e2-'+key.replace('_','-'),type=type(value),default=value,help=f'E2; default {value}')
    a=p.parse_args();cfg={k:getattr(a,k) for k in CRITERION};cfg2={k:getattr(a,'e2_'+k) for k in E2};times=[float(x) for x in a.e2_times.split(',') if x]
    rows=[];counts=[];e2rows=[];drugrows=[]
    for run in a.runs:
        states,info=load_run(run,cfg)
        if a.until is not None:states=[s for s in states if s['time']<=a.until+1.0]   # +1 min: PhysiCell guarda en 19.999,99 o 20.000,01
        monitor,sustained=analyze(states,cfg,info['drug_time'])
        for w in front_warnings(dict(monitor.summary(),reached=sustained is not None,
                                     final_d_min_mean=monitor.evaluations[-1]['d_min']['mean'] if monitor.evaluations else None)):
            print(f'WARNING {info["name"]}: {w}',file=sys.stderr)
        rows.append(summary_row(info['name'],info['concentration'],info['seed'],states,monitor,sustained,cfg))
        if a.series_dir:write_series(states,Path(a.series_dir)/f'serie_{info["name"]}.csv',cfg)
        counts.append(counts_row(info['name'],info['concentration'],info['seed'],states,monitor,cfg))
        if a.e2_csv:e2rows.append(e2_row(info['name'],info['concentration'],info['seed'],states,e2_analyze(states,cfg2),times,cfg2))
        if a.drug_csv:drugrows.append(dict(simulation=info['name'],concentration=info['concentration'],seed=info['seed'],**drug_profile(run,a.until,dict(DRUG,threshold_frac=a.drug_threshold_frac))))
    if a.drug_csv:
        with open(a.drug_csv,'w',newline='') as fh:
            w=csv.DictWriter(fh,fieldnames=DRUG_COLUMNS,lineterminator='\n');w.writeheader()
            for row in drugrows:w.writerow({k:('' if row.get(k) is None else row.get(k)) for k in DRUG_COLUMNS})
    if a.e2_csv:
        with open(a.e2_csv,'w',newline='') as fh:
            w=csv.DictWriter(fh,fieldnames=e2_columns(times),lineterminator='\n');w.writeheader()
            for row in e2rows:w.writerow({k:('' if row.get(k) is None else row.get(k)) for k in e2_columns(times)})
    out=open(a.csv,'w',newline='') if a.csv else sys.stdout
    writer=csv.DictWriter(out,fieldnames=SUMMARY_COLUMNS,lineterminator='\n');writer.writeheader()
    for row in rows:writer.writerow({k:('' if row.get(k) is None else row.get(k)) for k in SUMMARY_COLUMNS})
    if a.csv:out.close()
    if a.counts_csv:
        with open(a.counts_csv,'w',newline='') as fh:
            w=csv.DictWriter(fh,fieldnames=COUNT_COLUMNS,lineterminator='\n');w.writeheader()
            for row in counts:w.writerow({k:('' if row.get(k) is None else row.get(k)) for k in COUNT_COLUMNS})
if __name__=='__main__':main()
