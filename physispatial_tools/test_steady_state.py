"""Checks for steady_state.py and run.py --stop-at-ss with synthetic series and fake PhysiCell outputs.
No simulation. Needs numpy and scipy."""
# Series sintéticas del criterio (tarea 2): meseta con ruido (se detecta), rampa lenta con CV < 5 %
# (no se detecta) y meseta corta seguida de subida (no se detecta con 10 ventanas seguidas, sí con 1).
import csv,json,subprocess,sys,tempfile
from pathlib import Path
import numpy as np
from scipy.io import savemat
from steady_state import CRITERION,RAFA_COLUMNS,Monitor,analyze,load_run,summarize_cells
from run import ROOT,prepare
PROFILE=[0.0]*12+[0.3,0.7,0.85,0.9]+[0.95]*8+[1.0]
def series(live,d_min=None,profile=None,dt=100.0):
    return [dict(time=dt*i,live=float(v),d_min=490.0 if d_min is None else d_min[i],profile=PROFILE if profile is None else profile[i]) for i,v in enumerate(live)]
def feed(states,cfg=CRITERION,drug_time=0.0):
    """Pasa los estados al Monitor uno a uno. reached es el tiempo del estado en que pediría parar (o None)."""
    m=Monitor('.',cfg,drug_time);reached=None;best=0
    for s in states:
        if m.add(s) and reached is None:reached=s['time']
        best=max(best,m.streak)
    return m,reached,best
def ramps(plateau,rate=0.3,n=100,start=40):
    """Rampas de rate por ventana de 30 estados, con una meseta de plateau estados que empieza en start."""
    v=3000.0;out=[]
    for i in range(n):
        if i<start or i>=start+plateau:v*=1+rate/29
        out.append(v)
    return out
def fake_state(folder,index,time,x,dead):
    """outputNNNNNNNN.xml y su _cells.mat con las etiquetas que usa PhysiCell 1.14 (data_version 2)."""
    labels=[('ID',1),('position',3),('total_volume',1),('dead',1)];rows=[];i=0;xml=[]
    for name,size in labels:xml.append(f'<label index="{i}" size="{size}">{name}</label>');i+=size
    n=len(x);cells=np.zeros((i,n));cells[0]=np.arange(n);cells[1]=x;cells[5]=dead
    savemat(folder/f'output{index:08d}_cells.mat',{'cells':cells})
    (folder/f'output{index:08d}.xml').write_text(f'<MultiCellDS><metadata><current_time units="min">{time}</current_time></metadata>'
        '<cellular_information><cell_populations><cell_population type="individual"><custom>'
        '<simplified_data type="matlab" source="PhysiCell" data_version="2"><labels>'+''.join(xml)+
        f'</labels><filename>output{index:08d}_cells.mat</filename></simplified_data></custom></cell_population></cell_populations></cellular_information></MultiCellDS>')
def main():
    tests={};rng=np.random.default_rng(0)
    def check(name,result):assert result,name;tests[name]='PASS'
    # Meseta con ruido: CV de un 1 % en células vivas, ±2 µm en d_min y ±0,01 en el perfil.
    flat=series(5000+50*rng.standard_normal(80),490+2*rng.standard_normal(80),[list(np.clip(np.array(PROFILE)+0.01*rng.standard_normal(25),0,None)) for _ in range(80)])
    m,reached,best=feed(flat)
    check('flat_with_noise_is_detected_after_10_windows',reached==3800 and m.first_ss_time==2900)
    # Rampa lenta: un 8 % por ventana. CV del 2 al 2,3 % (< 5 %), pero cambio por pendiente del 6,8 %.
    m,reached,best=feed(series([5000*(1+0.08*i/29) for i in range(80)]))
    check('slow_ramp_with_cv_below_5_is_not_detected',reached is None and best==0 and max(e['live']['cv'] for e in m.evaluations)<5
          and min(abs(e['live']['change']) for e in m.evaluations)>5)
    # Meseta corta (2.000 min) entre dos subidas: cumple 4 ventanas seguidas y vuelve a fallar.
    m,reached,best=feed(series(ramps(20)))
    m1,reached1,_=feed(series(ramps(20)),dict(CRITERION,sustained=1))
    check('short_plateau_then_rise_not_detected_with_10_consecutive_windows',reached is None and best==4 and reached1 is not None)
    # Perfil: un intervalo que cambia 0,06 en la ventana (> 0,05) basta para no cumplir.
    moving=[PROFILE[:20]+[0.9+0.06*i/29]+PROFILE[21:] for i in range(40)]
    m,reached,_=feed(series([5000]*40,profile=moving))
    check('one_profile_bin_moving_blocks_the_criterion',reached is None and not m.evaluations[-1]['profile_ss'] and m.evaluations[-1]['live']['ss']
          and abs(m.evaluations[-1]['profile_change']-0.06)<1e-9)
    # Las ventanas que empiezan antes de encender el fármaco no cuentan.
    m,reached,_=feed(flat,drug_time=1000)
    check('windows_before_drug_activation_are_not_eligible',reached==4800 and m.first_ss_time==3900)
    # d_min y perfil de un estado: 20 células vivas más cercanas a x=510; las muertas no cuentan.
    x=np.array([500.0-10*i for i in range(30)]+[505.0]*5);dead=np.array([0]*30+[1]*5)
    s=summarize_cells(x,dead)
    check('d_min_is_mean_of_20_nearest_live_cells',s['live']==30 and abs(s['d_min']-np.mean(10+10*np.arange(20)))<1e-9
          and s['counts'][:8]==[3,4,4,4,4,4,4,3] and max(s['profile'])==1.0)
    with tempfile.TemporaryDirectory(prefix='steady_state_') as temp:
        out=Path(temp)/'fake_run'/'output';out.mkdir(parents=True)
        for i in range(40):fake_state(out,i,100.0*i,x[:30]-rng.uniform(0,1,30),np.zeros(30))
        states,info=load_run(out.parent)
        m,sustained=analyze(states,CRITERION,info['drug_time'])
        check('reader_uses_xml_labels_and_mat',len(states)==40 and states[5]['time']==500 and states[0]['live']==30 and sustained==2900 and m.first_ss_time==2900)
        # Monitor en línea: un XML a medio escribir se deja para la siguiente lectura.
        live=Path(temp)/'live'/'output';live.mkdir(parents=True);mon=Monitor(live,dict(CRITERION,window=3,sustained=2))
        for i in range(3):fake_state(live,i,100.0*i,x[:30],np.zeros(30))
        text=(live/'output00000002.xml').read_text();(live/'output00000002.xml').write_text(text[:len(text)//2])
        first=mon.poll();n_first=len(mon.states)
        (live/'output00000002.xml').write_text(text);fake_state(live,3,300.0,x[:30],np.zeros(30))
        stop=mon.poll()
        check('monitor_waits_for_complete_states_and_stops_after_sustained_windows',not first and n_first==2 and stop and len(mon.states)==4 and mon.streak_start==200)
        # Modo fuera de línea: mismas columnas que resultados_ss.csv de Rafa.
        table=Path(temp)/'ss.csv'
        result=subprocess.run([sys.executable,'-B',str(Path(__file__).with_name('steady_state.py')),str(out.parent),'--csv',str(table)],capture_output=True,text=True)
        rows=list(csv.DictReader(table.open()))
        check('offline_csv_has_rafa_columns',result.returncode==0 and list(rows[0])==RAFA_COLUMNS and rows[0]['ss_final']=='True'
              and rows[0]['sustained_ss_time']=='2900.0' and rows[0]['n_states']=='40' and 'less than 20 micron' in result.stderr)
        # run.py: el criterio va al manifest al preparar; opciones inválidas, sin carpeta.
        run=prepare('prism','BM0',None,None,None,1,temp,'ss',None,1000,save_interval=100,stop_at_ss=True,ss_sustained=5)
        m=json.loads((run/'run_manifest.json').read_text())
        check('stop_at_ss_criterion_in_manifest',m['stop_at_ss']==dict(CRITERION,sustained=5) and not m['changed_XML_elements'].get('PhysiCell_settings/save[0]/SVG[0]/enable[0]'))
        run=prepare('prism','BM0',None,None,None,1,temp,'no_ss',.02);check('no_stop_at_ss_by_default',json.loads((run/'run_manifest.json').read_text())['stop_at_ss'] is None)
        for i,kw in enumerate([dict(ss_window=30),dict(ss_sustained=5),dict(stop_at_ss=True,ss_window=2),dict(stop_at_ss=True,ss_sustained=0),
                               dict(stop_at_ss=True,ss_window=2.5),dict(geometry='cylinder',stop_at_ss=True)]):
            geometry=kw.pop('geometry','prism')
            try:prepare(geometry,'BM0',None,None,None,1,temp,f'invalid_ss_{i}',**kw)
            except ValueError:pass
            else:raise AssertionError(('accepted',kw))
            assert not (Path(temp)/f'invalid_ss_{i}').exists(),kw
        check('invalid_stop_at_ss_options_rejected_before_creating_runs',True)
    print(json.dumps(tests,indent=2))
if __name__=='__main__':main()
