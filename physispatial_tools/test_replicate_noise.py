"""Checks for replicate_noise.py with synthetic data of known noise (no simulations)."""
# Comprueba las funciones estadísticas con datos gaussianos de sigma conocida y un caso de principio a fin con carpetas de
# ejecución falsas (las de test_steady_state.py): resúmenes por réplica, variabilidad, suelo, deriva, coste, pool y snr.
import csv,json,math,sys,tempfile
from pathlib import Path
import numpy as np
from scipy.stats import chi2
sys.path.insert(0,str(Path(__file__).resolve().parent))
from replicate_noise import drift,epsilon_floor,m_star,main as rn_main,sd_interval,se_curve,snr_table,variability
from test_steady_state import fake_config,fake_micro,fake_state
def fake_replica(root,name,seed,D=1250.0,k=0.1,front=450.0,n_states=31,post=False):
    """Una ejecución falsa: células vivas en una línea de x desde el frente hacia atrás, con un desplazamiento del frente que
    depende de la semilla; microentorno exponencial; run_manifest.json y batch_info.json como los de batch.py."""
    run=root/name;fake_config(run);out=run/'output';out.mkdir(parents=True);rng=np.random.default_rng(seed);shift=rng.normal(0,3)
    total=n_states+(100 if post else 0)
    for i in range(total):
        x=510-front-shift-np.arange(0,200,4.0)-rng.uniform(0,1,50);fake_micro(out,i,100.0*i,lam=math.sqrt(D/k));f=out/f'output{i:08d}.xml'
        micro=f.read_text();fake_state(out,i,100.0*i,x,np.zeros(len(x)))  # los dos escriben el mismo XML: se juntan sus secciones
        f.write_text(f.read_text().replace('</MultiCellDS>',micro[micro.index('<microenvironment>'):micro.index('</MultiCellDS>')]+'</MultiCellDS>'))
    (run/'run_manifest.json').write_text(json.dumps(dict(diffusion=D,decay=k,drug_half_max=1e-7,concentration=1e-6,seed=seed,state='FINISHED',
        final_time=100.0*(total-1),threads=1,tissue_front_law=dict(c_star=1.45e-8))))
    (run/'batch_info.json').write_text(json.dumps(dict(host='osd13',cpu_model='Test CPU',cpus_per_task='2',concurrent='2',wall_seconds=3600.0+seed,max_rss_mb=100.0)))
    return run
def main():
    tests={};rng=np.random.default_rng(1)
    def check(name,result):assert result,name;tests[name]='PASS'
    # Variabilidad y error típico: la media es analítica (S/sqrt(m)); la mediana, por remuestreo, ~1,2 veces la media para m = 9.
    sig=np.array([2.5,25.0,1.0,4.0,9.0]);X=rng.normal(0,1,(400,5))*sig+np.array([500,1500,10,300,400])
    var=variability(X,['a','b','c','d','e'])
    check('variability_recovers_sd_and_normality',all(abs(v['sd']/s-1)<0.1 and v['sd_low90']<v['sd']<v['sd_high90'] for v,s in zip(var,sig)) and min(v['shapiro_p'] for v in var)>0.001)
    se=se_curve(X,['a','b','c','d','e'],20,1500,rng);row=lambda n,m:next(r for r in se if r['summary']==n and r['m']==m)
    check('se_of_the_mean_is_analytic',all(math.isclose(row(n,m)['se_mean'],X[:,j].std(ddof=1)/math.sqrt(m)) for j,n in enumerate('abcde') for m in (1,4,20)))
    ratio=np.mean([row(n,9)['se_median']/row(n,9)['se_mean'] for n in 'abcde'])
    check('se_of_the_median_is_about_1_2_times_the_mean_for_m_9',1.08<ratio<1.35)
    lo,hi=sd_interval(1.0,40);check('sd_interval_chi2',lo<1<hi and math.isclose(hi,math.sqrt(39/chi2.ppf(0.05,39))))
    # Suelo: la diferencia de dos medias disjuntas de m tiene varianza 2·sigma²/m, así que con pesos 1/sigma la distancia es
    # sqrt(2/m)·chi con J grados de libertad; su mediana, sqrt(2/m)·sqrt(chi2.ppf(0,5; J)).
    eps={e['m']:e['epsilon_floor'] for e in epsilon_floor(X,sig,[1,4,16],3000,rng)}
    check('epsilon_floor_matches_the_chi_median',all(abs(eps[m]/(math.sqrt(2/m)*math.sqrt(chi2.ppf(0.5,5)))-1)<0.06 for m in (1,4,16)))
    # Deriva: nula y equivalente con tolerancia 1; +2 detectada y no equivalente.
    z=drift(rng.normal(0,0.5,40),rng.normal(0,0.5,40),1.0);p=drift(rng.normal(2,0.5,40),rng.normal(2,0.5,40),1.0)
    check('drift_equivalence',z['window']['equivalent'] and z['slope']['equivalent'] and not p['window']['equivalent'] and p['window']['low90']>1.5)
    # Señal frente a ruido: resumen = 30·log(lambda) + ruido de sigma 3 sobre un diseño en lambda; Var_entre y m* conocidos.
    lam=np.exp(rng.uniform(np.log(34),np.log(140),400));s=np.exp(rng.uniform(np.log(0.35),np.log(354),400))
    th=[dict(lambda_um=a,s=b,drug_half_max=1e-7*np.exp(rng.uniform(-1,1))) for a,b in zip(lam,s)];v=30*np.log(lam)+rng.normal(0,3,400)
    tab=snr_table(v[:,None],['x'],np.array([3.0]),th,16,(4,5,8));vb=900*np.var(np.log(lam),ddof=1)
    check('snr_between_variance_m_star_and_ridge_r2',abs(tab[0]['var_between']/vb-1)<0.1 and tab[0]['m_star_5']==math.ceil(25*9/tab[0]['var_between'])
          and tab[0]['r2_log_lambda_um']>0.9 and tab[0]['r2_log_s']<0.05 and m_star(tab,(5,),16)[0]['m_star']==tab[0]['m_star_5'])
    noisy=snr_table(rng.normal(0,3,(400,1)),['n'],np.array([3.0]),th,16,(5,));check('noise_only_summary_is_flagged',m_star(noisy,(5,),16)[0]['noise_dominated']=='n')
    # De principio a fin con carpetas falsas: 6 réplicas de un punto hasta 3.000 min (más 10.000 para la deriva) y 4 puntos de un diseño.
    with tempfile.TemporaryDirectory(prefix='replicate_noise_') as temp:
        T=Path(temp);reps=[fake_replica(T/'a',f'a_s{i}',i,post=True) for i in range(1,7)];out=T/'out_a'
        rn_main(['replicas',*map(str,reps),'--out',str(out),'--T','3000','--post-T','13000','--resamples','50','--m-max','3','--floor-m','1,2'])
        rep=list(csv.DictReader(open(out/'replicas.csv')));var=list(csv.DictReader(open(out/'variability.csv')));cost=list(csv.DictReader(open(out/'cost.csv')))
        check('end_to_end_replicas',len(rep)==6 and {'d_min','live'}<={r['summary'] for r in var} and (out/'drift.csv').is_file() and (out/'epsilon_floor.csv').is_file()
              and all(float(r['live'])==50 for r in rep) and len(cost)==6 and cost[0]['node']=='cn13' and 'front_1' in rep[0] and abs(float(rep[0]['P_um'])-3*math.sqrt(1250/0.1))<1e-6)
        try:rn_main(['replicas',str(reps[0]),str(reps[0]),*map(str,reps[1:4]),'--out',str(T/'dup'),'--T','3000','--resamples','10','--no-drug']);dup=False
        except ValueError:dup=True
        check('repeated_seeds_are_rejected',dup)
        b=[fake_replica(T/'b',f'b_s{i}',10+i,front=300.0) for i in range(1,5)];rn_main(['replicas',*map(str,b),'--out',str(T/'out_b'),'--T','3000','--resamples','20','--no-drug'])
        rn_main(['pool',str(out),str(T/'out_b'),'--out',str(T/'sigma.csv')]);pool=list(csv.DictReader(open(T/'sigma.csv')))
        check('pool_has_absolute_and_front_aligned_sigma',{'absolute','front'}<={r['kind'] for r in pool} and all(r['sigma_pooled'] for r in pool if r['summary']=='d_min'))
        design=[fake_replica(T/'d',f'd_s{i}',100+i,D=1250.0*f,front=450.0*math.sqrt(f)) for i,f in enumerate((0.25,0.5,1,2),1)]
        rn_main(['snr',*map(str,design),'--sigma',str(T/'sigma.csv'),'--out',str(T/'out_snr'),'--T','3000']);snr=list(csv.DictReader(open(T/'out_snr'/'snr.csv')))
        check('end_to_end_snr',any(r['summary']=='d_min' for r in snr) and (T/'out_snr'/'m_star.csv').is_file())
    print(json.dumps(tests,indent=2,ensure_ascii=False));print(f'{len(tests)} replicate_noise checks PASS')
if __name__=='__main__':main()
