"""Noise of the ABC summaries from replicate runs (same parameters, different seeds), and signal-to-noise over a design.

  python3 physispatial_tools/replicate_noise.py replicas RUN [RUN ...] --out DIR [--T 20000] [--post-T 30000]
  python3 physispatial_tools/replicate_noise.py pool DIR [DIR ...] --out sigma.csv
  python3 physispatial_tools/replicate_noise.py snr RUN [RUN ...] --sigma sigma.csv --out DIR

replicas: per-replica summaries at T (window of the last 30 saved states up to T, as steady_state.py --until T), the
variability table, the standard error of the mean and of the median of m replicas, the noise floor epsilon_floor(m), the
correlation between summaries, the drift after T (if the runs reach T + 10,000 min), a cost table and a check that the drug
profile does not vary between replicas. pool: sigma_j of several parameter points and their ratio (heteroscedasticity),
also for counts aligned with the front. snr: between-parameter variance over a design with one replica per point,
SNR_j(m) and m*. Needs numpy and scipy; matplotlib only for --plots."""
# Resumen en español.
# - Resúmenes retenidos (los del análisis principal): d_min, células vivas y conteos por columna de x de 40 µm con media >= 5,
#   todos como media de la ventana de 30 estados que acaba en T. Se leen con las funciones de steady_state.py, así que coinciden
#   con --counts-csv. El perfil de concentración y P (drug_profile) sólo se comprueban: no tienen ruido entre réplicas.
# - Error típico del promedio de m réplicas: para la media es S/sqrt(m) de forma analítica. Con réplicas de semillas distintas,
#   la pendiente -0,5 de log SE frente a log m está garantizada (remuestrear sin reemplazo y corregir por población finita da
#   lo mismo por construcción), así que no prueba nada; las colas se miran con la normalidad (Shapiro-Wilk) y el mayor |z|.
#   El remuestreo sólo se usa para la mediana, con la misma corrección de población finita (aproximada), y para el suelo.
# - Suelo de ruido epsilon_floor(m): mediana de la distancia euclídea ponderada (pesos 1/sigma_j) entre los promedios de dos
#   subconjuntos disjuntos de m réplicas, remuestreados. La varianza de la diferencia es 2·S²/m, exacta, sin sesgo por
#   población finita.
# - Deriva después de T: cambio de la media de la ventana entre T y post_T y pendiente entre T y post_T por (post_T - T);
#   media del conjunto con su intervalo del 90 % (t de Student) y equivalencia (TOST al 5 % por lado) frente a una tolerancia,
#   por defecto la desviación típica entre réplicas de cada resumen (el criterio de E2: una desviación típica entre semillas).
# - Conteos alineados con el frente (diagnóstico de pool): células vivas por intervalos de 40 µm de |x - 510| - d_min_plane de
#   cada estado (d_min_plane: distancia en x de las 20 células más avanzadas), de -40 a 400 µm.
import argparse,csv,json,math,sys
from pathlib import Path
import numpy as np
from scipy.stats import chi2,shapiro,skew,t as student
sys.path.insert(0,str(Path(__file__).resolve().parent))
from steady_state import CRITERION,E2,drug_profile,load_run,output_states,read_cells
WINDOW=CRITERION['window'];COUNT_MIN=5.0;FRONT_EDGES=np.arange(-40.0,400.0+1e-9,40.0)
THETA_KEYS=('diffusion','decay','drug_half_max','concentration')
# ------------------------------------------------------------------ lectura de una ejecución
def theta_of(manifest):
    """Parámetros de una ejecución: D, k, theta_d, C (la de la placa, C_ef si está compensada), C*, lambda y s."""
    D,k=manifest.get('diffusion'),manifest.get('decay');law=manifest.get('tissue_front_law') or {}
    return dict(diffusion=D,decay=k,drug_half_max=manifest.get('drug_half_max'),concentration=manifest.get('concentration'),
                c_star=law.get('c_star'),lambda_um=math.sqrt(D/k) if D and k else None,s=math.sqrt(D*k) if D and k else None)
def window(states,T):
    sel=[s for s in states if s['time']<=T+1.0][-WINDOW:]
    return sel if len(sel)==WINDOW and sel[-1]['time']>=T-1.0 else None
def front_counts(run,states,win):
    """Células vivas por intervalo de FRONT_EDGES respecto a d_min_plane de cada estado, media de la ventana."""
    output=run/'output' if (run/'output').is_dir() else run;files=output_states(output)[:len(states)];index={id(s):i for i,s in enumerate(states)};out=[]
    for s in win:
        _,labels,cells=read_cells(files[index[id(s)]]);i=labels['position'][0];dead=cells[labels['dead'][0]]
        x=cells[i][dead==0];d=np.abs(x-CRITERION['source_x'])-s['d_min_plane']
        out.append(np.histogram(d,bins=FRONT_EDGES)[0] if np.isfinite(s['d_min_plane']) else np.full(len(FRONT_EDGES)-1,np.nan))
    return np.nanmean(np.array(out,float),axis=0)
def summarize_run(run,T,post_T=None,drug=True,front=True):
    """Resúmenes de una ejecución en T (y en post_T), sus parámetros y su coste. Sin ventana completa hasta T, failed."""
    run=Path(run);manifest=json.loads((run/'run_manifest.json').read_text()) if (run/'run_manifest.json').is_file() else {}
    batch=json.loads((run/'batch_info.json').read_text()) if (run/'batch_info.json').is_file() else {}
    states,info=load_run(run);host=batch.get('host') or '';final=manifest.get('final_time')
    row=dict(simulation=info['name'],seed=info['seed'],state=manifest.get('state'),theta=theta_of(manifest),
             cost=dict(node=('cn'+host[3:]) if host.startswith('osd') else host,cpu_model=batch.get('cpu_model'),threads=manifest.get('threads'),
                       cpus_per_task=batch.get('cpus_per_task'),concurrent=batch.get('concurrent'),wall_seconds=batch.get('wall_seconds') or manifest.get('wall_seconds'),
                       max_rss_mb=batch.get('max_rss_mb'),final_time=final,mean_live=float(np.mean([s['live'] for s in states]))))
    win=window(states,T)
    if win is None:row['failed']=f'sin ventana completa hasta {T:g} min (último estado a {states[-1]["time"]:g})';return row
    d=np.array([s['d_min'] for s in win]);c=np.array([s['counts'] for s in win],float)
    row.update(failed=None,censored=not np.all(np.isfinite(d)),d_min=float(np.mean(d)),live=float(np.mean([s['live'] for s in win])),counts=c.mean(axis=0))
    if front:row['front']=front_counts(run,states,win)
    if drug:
        p=drug_profile(run,until=T);row['drug']=dict(P_um=p['P_um'],c_source=p['c_source'],**{f'drug_{j}':p[f'drug_{j}'] for j in range(1,26)})
    if post_T:
        w2=window(states,post_T)
        if w2 is not None:
            t=np.array([s['time'] for s in states]);m=(t>=T-1.0)&(t<post_T-1.0);x=t[m]-t[m].mean();H=post_T-T
            def slope(y):y=np.asarray(y,float)[m];return float(x@(y-y.mean(axis=0))/(x@x))*H if y.ndim==1 else (x@(y-y.mean(axis=0))/(x@x))*H
            row['post']=dict(d_min=float(np.mean([s['d_min'] for s in w2])),live=float(np.mean([s['live'] for s in w2])),
                             counts=np.array([s['counts'] for s in w2],float).mean(axis=0),
                             slope_d_min=slope([s['d_min'] for s in states]),slope_live=slope([s['live'] for s in states]),
                             slope_counts=slope(np.array([s['counts'] for s in states],float)))
    return row
def summary_matrix(rows,transform='none',count_min=COUNT_MIN,columns=None):
    """Matriz réplicas x resúmenes retenidos (d_min, live y count_j con media >= count_min, o las columnas dadas)."""
    counts=np.array([r['counts'] for r in rows]);tr=np.sqrt if transform=='sqrt' else (lambda v:v)
    keep=[j for j in range(counts.shape[1]) if counts[:,j].mean()>=count_min] if columns is None else [int(n.split('_')[1])-1 for n in columns if n.startswith('count_')]
    base=[n for n in ('d_min','live') if columns is None or n in columns];names=base+[f'count_{j+1}' for j in keep]
    X=np.column_stack([[r[n] for r in rows] for n in base]+[tr(counts[:,j]) for j in keep])
    return X,names
# ------------------------------------------------------------------ estadística (funciones puras, con prueba sintética)
def sd_interval(sd,n,level=0.90):
    """Intervalo de la desviación típica por chi-cuadrado (normalidad), nivel dado."""
    a=(1-level)/2;return sd*math.sqrt((n-1)/chi2.ppf(1-a,n-1)),sd*math.sqrt((n-1)/chi2.ppf(a,n-1))
def variability(X,names,censored=None):
    R=X.shape[0];out=[]
    for j,n in enumerate(names):
        v=X[:,j];m=v.mean();s=v.std(ddof=1);lo,hi=sd_interval(s,R);z=np.abs(v-m)/s if s>0 else np.zeros(R);q1,q3=np.percentile(v,[25,75])
        out.append(dict(summary=n,n=R,mean=m,sd=s,sd_low90=lo,sd_high90=hi,cv=s/m if m else math.nan,iqr=q3-q1,skewness=float(skew(v)) if s>0 else 0.0,
                        skewness_mean_of_4=float(skew(v))/2 if s>0 else 0.0,shapiro_p=float(shapiro(v).pvalue) if s>0 and R>=3 else math.nan,
                        censored_fraction=float(np.mean(censored)) if censored is not None and n=='d_min' else 0.0,max_abs_z=float(z.max()),max_z_index=int(z.argmax())))
    return out
def se_curve(X,names,m_max,resamples,rng):
    """SE de la media (analítico, S/sqrt(m), con el intervalo de S) y de la mediana (remuestreo sin reemplazo, m <= R/2,
    corregido por población finita dividiendo la varianza por 1 - m/R: exacto para la media, sólo aproximado para la mediana)."""
    R=X.shape[0];out=[]
    for j,n in enumerate(names):
        s=X[:,j].std(ddof=1);lo,hi=sd_interval(s,R)
        for m in range(1,m_max+1):
            row=dict(summary=n,m=m,se_mean=s/math.sqrt(m),se_mean_low90=lo/math.sqrt(m),se_mean_high90=hi/math.sqrt(m),se_median=math.nan)
            if m<=R//2:
                med=np.array([np.median(X[rng.choice(R,m,replace=False),j]) for _ in range(resamples)])
                row['se_median']=float(med.std(ddof=1)/math.sqrt(1-m/R)) if m<R else math.nan
            out.append(row)
    return out
def epsilon_floor(X,sigma,ms,resamples,rng):
    """Mediana (y cuantiles 10 y 90 %) de ||(mean_m - mean'_m)/sigma|| sobre pares de subconjuntos disjuntos de m réplicas."""
    R=X.shape[0];sigma=np.asarray(sigma,float);out=[]
    for m in ms:
        if 2*m>R:continue
        d=[]
        for _ in range(resamples):
            p=rng.permutation(R);d.append(float(np.sqrt(np.sum(((X[p[:m]].mean(axis=0)-X[p[m:2*m]].mean(axis=0))/sigma)**2))))
        q=np.percentile(d,[10,50,90]);out.append(dict(m=m,epsilon_floor=q[1],q10=q[0],q90=q[2],n_summaries=X.shape[1]))
    return out
def drift(change,slope,tolerance,level=0.90):
    """Deriva del conjunto: media de los cambios por réplica (ventana y pendiente), intervalo bilateral del 90 % y equivalencia."""
    R=len(change);q=student.ppf(1-(1-level)/2,R-1);out={}
    for key,v in (('window',np.asarray(change,float)),('slope',np.asarray(slope,float))):
        m=v.mean();se=v.std(ddof=1)/math.sqrt(R);out[key]=dict(mean=m,low90=m-q*se,high90=m+q*se,up=int(np.sum(v>0)),equivalent=bool(-tolerance<m-q*se and m+q*se<tolerance))
    return out
def snr_table(D,names,sigma,thetas,m_max=16,thresholds=(4,5,8)):
    """Var_total entre puntos del diseño (desviación típica y MAD), Var_entre = Var_total - sigma², SNR_j(m), m_j* por umbral
    y R² de cada resumen sobre log lambda, log s y log theta_d."""
    rows=[];u={k:np.log([t[k] for t in thetas]) for k in ('lambda_um','s','drug_half_max')}
    for j,n in enumerate(names):
        v=D[:,j];sj=sigma[j];vt=v.var(ddof=1);mad=(1.4826*np.median(np.abs(v-np.median(v))))**2;vb=vt-sj**2;vbm=mad-sj**2
        row=dict(summary=n,sigma=sj,var_total=vt,var_total_mad=mad,var_between=vb,var_between_mad=vbm)
        for th in thresholds:row[f'm_star_{th}']=math.ceil((th*sj)**2/vb) if vb>0 else math.inf
        for k,x in u.items():
            r=np.corrcoef(x,v)[0,1] if np.std(x)>0 and np.std(v)>0 else 0.0;row[f'r2_log_{k}']=r*r
        for m in range(1,m_max+1):row[f'snr_{m}']=math.sqrt(vb)/(sj/math.sqrt(m)) if vb>0 else 0.0
        rows.append(row)
    return rows
def m_star(rows,thresholds=(4,5,8),m_max=16):
    """m* único por umbral: el máximo de m_j* entre los resúmenes que no están dominados por el ruido (m_j* <= m_max)."""
    out=[]
    for th in thresholds:
        ok=[r[f'm_star_{th}'] for r in rows if r[f'm_star_{th}']<=m_max];out.append(dict(threshold=th,m_star=max(ok) if ok else math.nan,
            noise_dominated=';'.join(r['summary'] for r in rows if r[f'm_star_{th}']>m_max)))
    return out
# ------------------------------------------------------------------ salidas
def write_csv(path,rows,columns=None):
    rows=list(rows);columns=columns or list(dict.fromkeys(k for r in rows for k in r))
    with open(path,'w',newline='') as f:w=csv.DictWriter(f,columns,extrasaction='ignore');w.writeheader();w.writerows(rows)
def fmt(v,d=3):
    return '' if v is None or (isinstance(v,float) and not math.isfinite(v)) else (f'{v:.{d}g}' if isinstance(v,float) else str(v))
def same_theta(rows):
    ref=rows[0]['theta'];bad=[r['simulation'] for r in rows if any(not (r['theta'][k]==ref[k] or (r['theta'][k] and ref[k] and math.isclose(r['theta'][k],ref[k],rel_tol=1e-9))) for k in THETA_KEYS)]
    seeds=[r['seed'] for r in rows]
    if bad:raise ValueError(f'replicas with other parameters than {rows[0]["simulation"]}: {", ".join(bad)}')
    if len(set(seeds))!=len(seeds):raise ValueError('repeated seeds: replicas must be independent')
def cmd_replicas(a):
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True);rng=np.random.default_rng(a.seed)
    rows=[summarize_run(r,a.T,a.post_T,drug=not a.no_drug,front=True) for r in a.runs];failed=[r for r in rows if r['failed']];good=[r for r in rows if not r['failed']]
    if len(good)<4:raise SystemExit(f'only {len(good)} usable replicas')
    same_theta(good);X,names=summary_matrix(good,a.transform);cens=np.array([r['censored'] for r in good]);R=len(good)
    sigma=X.std(axis=0,ddof=1)
    if a.sigma:
        ext={r['summary']:float(r['sigma_pooled']) for r in csv.DictReader(open(a.sigma)) if r.get('sigma_pooled')};sigma=np.array([ext.get(n,s) for n,s in zip(names,sigma)])
    (out/'theta.json').write_text(json.dumps(dict(good[0]['theta'],replicas=R,T=a.T,post_T=a.post_T,transform=a.transform),indent=1))
    per=[dict(simulation=r['simulation'],seed=r['seed'],censored=r['censored'],**dict(zip(names,X[i])),**{f'front_{k}':v for k,v in enumerate(r['front'])},**(r.get('drug') or {})) for i,r in enumerate(good)]
    write_csv(out/'replicas.csv',per)
    var=variability(X,names,cens);[v.update(max_z_replica=good[v.pop('max_z_index')]['simulation']) for v in var];write_csv(out/'variability.csv',var)
    write_csv(out/'se_vs_m.csv',se_curve(X,names,min(a.m_max,R),a.resamples,rng))
    live_cols=[i for i in range(X.shape[1]) if X[:,i].std(ddof=1)>0 and sigma[i]>0];flat=[names[i] for i in range(X.shape[1]) if i not in live_cols]  # sin varianza: fuera del suelo y de las correlaciones
    eps=epsilon_floor(X[:,live_cols],sigma[live_cols],[int(m) for m in a.floor_m.split(',')],a.resamples,rng);write_csv(out/'epsilon_floor.csv',eps)
    nv=[names[i] for i in live_cols];C=np.corrcoef(X[:,live_cols].T) if len(live_cols)>1 else np.ones((1,1))
    write_csv(out/'correlation.csv',[dict(summary=n,**{m:C[i,k] for k,m in enumerate(nv)}) for i,n in enumerate(nv)])
    high=[(nv[i],nv[k],C[i,k]) for i in range(len(nv)) for k in range(i) if abs(C[i,k])>0.9]
    cost=[dict(simulation=r['simulation'],**r['cost'],seconds_per_sim_min=(r['cost']['wall_seconds']/r['cost']['final_time']) if r['cost']['wall_seconds'] and r['cost']['final_time'] else None) for r in rows]
    write_csv(out/'cost.csv',cost)
    md=[f'# Ruido entre réplicas: {R} réplicas usadas de {len(rows)}','',
        'Parámetros: '+', '.join(f'{k} = {fmt(v,6)}' for k,v in good[0]['theta'].items())+f'. Ventana de {WINDOW} estados que acaba en T = {a.T:g} min.','']
    if failed:md+=['**Ejecuciones descartadas:** '+'; '.join(f"{r['simulation']} ({r['failed']})" for r in failed),'']
    md+=['## Variabilidad por resumen','','| Resumen | Media | Desviación típica (90 %) | CV | Asimetría | Shapiro-Wilk p | Mayor \\|z\\| |','|---|---|---|---|---|---|---|']
    md+=[f"| {v['summary']} | {fmt(v['mean'],6)} | {fmt(v['sd'])} ({fmt(v['sd_low90'])} a {fmt(v['sd_high90'])}) | {fmt(v['cv'],2)} | {fmt(v['skewness'],2)} | {fmt(v['shapiro_p'],2)} | {fmt(v['max_abs_z'],3)} ({v['max_z_replica']}) |" for v in var]
    md+=['','El error típico de la media de m réplicas es S/√m: con réplicas de semillas distintas, la pendiente -0,5 está garantizada y no prueba nada. Las colas se miran con la normalidad (Shapiro-Wilk, y la asimetría del promedio de 4, que es la de una réplica dividida por 2) y con el mayor |z|. La curva de la mediana (se_vs_m.csv) sí sale del remuestreo, con la corrección por población finita 1 - m/R, que es exacta para la media y sólo aproximada para la mediana.','',
         '## Suelo de ruido ε_floor(m)','',f"Pesos 1/σ_j ({'de ' + a.sigma if a.sigma else 'de estas réplicas'}), {len(live_cols)} resúmenes, {a.resamples} pares de subconjuntos disjuntos."+(f" Sin varianza entre réplicas, fuera del suelo: {', '.join(flat)}." if flat else ''),'','| m | ε_floor (mediana) | Cuantil 10 % | Cuantil 90 % |','|---|---|---|---|']
    md+=[f"| {e['m']} | {fmt(e['epsilon_floor'])} | {fmt(e['q10'])} | {fmt(e['q90'])} |" for e in eps]
    md+=['','**Pares con |r| > 0,9:** '+('; '.join(f'{x} y {y} ({r:+.2f})' for x,y,r in high) if high else 'ninguno'),'']
    post=[r for r in good if r.get('post')]
    if post and len(post)==R:
        tol=X.std(axis=0,ddof=1) if a.tolerance=='sd' else np.array([E2['seed_sd_d_min_um'] if n=='d_min' else (E2['seed_sd_live_sqrtN'] if n=='live' else E2['seed_sd_count_sqrtn'])*(1 if n=='d_min' else math.sqrt(max(X[:,i].mean(),0))) for i,n in enumerate(names)])
        if a.transform=='sqrt' and a.tolerance=='e2':raise SystemExit('--tolerance e2 is defined on raw counts: use --transform none')
        tr=np.sqrt if a.transform=='sqrt' else (lambda v:v);dr=[]
        for i,n in enumerate(names):
            if n=='d_min':ch=[r['post']['d_min']-r['d_min'] for r in good];sl=[r['post']['slope_d_min'] for r in good]
            elif n=='live':ch=[r['post']['live']-r['live'] for r in good];sl=[r['post']['slope_live'] for r in good]
            else:
                j=int(n.split('_')[1])-1;ch=[tr(r['post']['counts'][j])-tr(r['counts'][j]) for r in good];sl=[r['post']['slope_counts'][j] for r in good]
                if a.transform=='sqrt':sl=[s/(2*math.sqrt(max(r['counts'][j],1e-12))) for s,r in zip(sl,good)]
            res=drift(ch,sl,tol[i]);dr.append(dict(summary=n,tolerance=tol[i],**{f'{k}_{q}':v for k,d in res.items() for q,v in d.items()}))
        write_csv(out/'drift.csv',dr)
        md+=[f'## Deriva de {a.T:g} a {a.post_T:g} min (media de las réplicas, intervalo del 90 %)','',f"Tolerancia: {'la desviación típica entre réplicas' if a.tolerance=='sd' else 'las de E2 v2'}.",'',
             '| Resumen | Cambio de ventana | Pendiente × (post_T - T) | Tolerancia | Equivalente (ventana / pendiente) | Suben |','|---|---|---|---|---|---|']
        md+=[f"| {d['summary']} | {d['window_mean']:+.3g} ({d['window_low90']:+.3g} a {d['window_high90']:+.3g}) | {d['slope_mean']:+.3g} ({d['slope_low90']:+.3g} a {d['slope_high90']:+.3g}) | ±{d['tolerance']:.3g} | {'sí' if d['window_equivalent'] else 'no'} / {'sí' if d['slope_equivalent'] else 'no'} | {d['window_up']} de {R} |" for d in dr]
        md.append('')
    groups={}
    for c in cost:groups.setdefault((c['cpu_model'] or c['node'],c['threads'],c['concurrent']),[]).append(c)
    md+=['## Coste','','| CPU (nodos) | Hilos | Simulaciones por trabajo | n | Horas de pared: media (desviación típica) | s por minuto simulado | Memoria máxima (MB) | Células vivas medias |','|---|---|---|---|---|---|---|---|']
    for (cpu,th,conc),g in groups.items():
        w=np.array([c['wall_seconds'] or np.nan for c in g],float)/3600;sp=np.array([c['seconds_per_sim_min'] or np.nan for c in g],float);mem=np.array([c['max_rss_mb'] or np.nan for c in g],float)
        md.append(f"| {cpu} ({', '.join(sorted({c['node'] for c in g}))}) | {th} | {conc} | {len(g)} | {np.nanmean(w):.2f} ({np.nanstd(w,ddof=1) if len(g)>1 else 0:.2f}) | {np.nanmean(sp):.3f} | {np.nanmax(mem):.0f} | {np.mean([c['mean_live'] for c in g]):.0f} |")
    if not a.no_drug:
        P=np.array([r['drug']['P_um'] for r in good]);prof=np.array([[r['drug'][f'drug_{j}'] for j in range(1,26)] for r in good]);ok=np.isfinite(prof).all(axis=0)&(prof.mean(axis=0)>0)
        rel=float(np.max(prof[:,ok].std(axis=0,ddof=1)/prof[:,ok].mean(axis=0))) if ok.any() else math.nan
        md+=['','## Perfil del fármaco (comprobación)','',f'P = {np.mean(P):.4f} µm (desviación típica {np.std(P,ddof=1):.2g}); variación relativa máxima del perfil por columna entre réplicas: {rel:.2g}. Por debajo de 2e-5, el perfil y P no tienen ruido entre réplicas.']
    (out/'resumen.md').write_text('\n'.join(md)+'\n')
    if a.plots:plots(out,X,names,var,eps)
    print(f'{R} replicas -> {out}')
def cmd_pool(a):
    """sigma_j de cada punto y agrupada (media cuadrática), cociente máximo/mínimo; lo mismo para los conteos alineados con el frente."""
    pts=[]
    for d in map(Path,a.dirs):
        th=json.loads((d/'theta.json').read_text());var={r['summary']:float(r['sd']) for r in csv.DictReader(open(d/'variability.csv'))}
        rep=list(csv.DictReader(open(d/'replicas.csv')));fr={k:np.std([float(r[k]) for r in rep],ddof=1) for k in rep[0] if k.startswith('front_')}
        pts.append((d.name,th,var,fr))
    rows=[]
    for kind,idx in (('absolute',2),('front',3)):
        for n in dict.fromkeys(k for p in pts for k in p[idx]):
            v=[p[idx].get(n) for p in pts];f=[x for x in v if x is not None and math.isfinite(x) and x>0]
            rows.append(dict(summary=n,kind=kind,**{f'sigma_{p[0]}':x for p,x in zip(pts,v)},sigma_pooled=math.sqrt(np.mean(np.square(f))) if f else math.nan,
                             ratio_max_min=max(f)/min(f) if len(f)>1 else math.nan,n_points=len(f)))
    write_csv(a.out,rows);md=['| Resumen | Tipo | '+' | '.join(f'σ en {p[0]}' for p in pts)+' | Agrupada | Máximo/mínimo |','|---|---|'+'---|'*(len(pts)+2)]
    md+=[f"| {r['summary']} | {'x absoluta' if r['kind']=='absolute' else 'respecto al frente'} | "+' | '.join(fmt(r.get(f'sigma_{p[0]}')) for p in pts)+f" | {fmt(r['sigma_pooled'])} | {fmt(r['ratio_max_min'],2)} |" for r in rows]
    Path(a.out).with_suffix('.md').write_text('\n'.join(md)+'\n');print(f'{len(rows)} summaries -> {a.out}')
def cmd_snr(a):
    sig={r['summary']:float(r[a.sigma_column]) for r in csv.DictReader(open(a.sigma)) if r['kind']=='absolute' and r.get(a.sigma_column) and math.isfinite(float(r[a.sigma_column])) and float(r[a.sigma_column])>0}
    rows=[summarize_run(r,a.T,drug=False,front=False) for r in a.runs];failed=[r for r in rows if r['failed']];good=[r for r in rows if not r['failed']]
    if len(good)<3:raise SystemExit(f'only {len(good)} usable design points ('+'; '.join(f"{r['simulation']}: {r['failed']}" for r in failed[:3])+')')
    names=[n for n in sig if n in ('d_min','live') or n.startswith('count_')];X,names=summary_matrix(good,a.transform,columns=names)
    th=[r['theta'] for r in good];ths=[int(x) for x in a.thresholds.split(',')]
    tab=snr_table(X,names,np.array([sig[n] for n in names]),th,a.m_max,ths);ms=m_star(tab,ths,a.m_max);out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    write_csv(out/'design.csv',[dict(simulation=r['simulation'],seed=r['seed'],**r['theta'],**dict(zip(names,X[i]))) for i,r in enumerate(good)])
    write_csv(out/'snr.csv',tab);write_csv(out/'m_star.csv',ms)
    md=[f'# Señal frente a ruido: {len(good)} puntos del diseño (de {len(rows)})','',f'σ_j: columna {a.sigma_column} de {Path(a.sigma).name}.','']
    if failed:md+=['**Descartadas:** '+'; '.join(f"{r['simulation']} ({r['failed']})" for r in failed),'']
    md+=['| Resumen | σ_j | Var_entre (desviación típica / MAD) | '+' | '.join(f'm* (umbral {t})' for t in ths)+' | R² log λ | R² log s | R² log θ_d |','|---|---|---|'+'---|'*(len(ths)+3)]
    md+=[f"| {r['summary']} | {fmt(r['sigma'])} | {fmt(r['var_between'])} / {fmt(r['var_between_mad'])} | "+' | '.join(fmt(r[f'm_star_{t}']) for t in ths)+f" | {r['r2_log_lambda_um']:.2f} | {r['r2_log_s']:.2f} | {r['r2_log_drug_half_max']:.2f} |" for r in tab]
    md+=['']+[f"m* con umbral {m['threshold']}: {fmt(m['m_star'])}"+(f" (dominados por el ruido: {m['noise_dominated']})" if m['noise_dominated'] else '') for m in ms]
    (out/'resumen.md').write_text('\n'.join(md)+'\n');print(f'{len(good)} design points -> {out}')
def plots(out,X,names,var,eps):
    try:import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    except ImportError:print('matplotlib not available: no plots',file=sys.stderr);return
    fig,ax=plt.subplots(1,len(names),figsize=(2*len(names),3))
    for i,n in enumerate(names):ax[i].violinplot(X[:,i]);ax[i].set_title(n,fontsize=8);ax[i].set_xticks([])
    fig.tight_layout();fig.savefig(out/'fig_3_1_distribuciones.png',dpi=120);plt.close(fig)
    se=list(csv.DictReader(open(out/'se_vs_m.csv')));fig,ax=plt.subplots(1,len(names),figsize=(2*len(names),3))
    for i,n in enumerate(names):
        r=[x for x in se if x['summary']==n];m=[int(x['m']) for x in r];ax[i].loglog(m,[float(x['se_mean']) for x in r],'-',label='media')
        ax[i].fill_between(m,[float(x['se_mean_low90']) for x in r],[float(x['se_mean_high90']) for x in r],alpha=0.3)
        mm=[(int(x['m']),float(x['se_median'])) for x in r if x['se_median'] not in ('','nan')];ax[i].loglog(*zip(*mm),'o',ms=3,label='mediana') if mm else None;ax[i].set_title(n,fontsize=8)
    ax[0].legend(fontsize=7);fig.tight_layout();fig.savefig(out/'fig_3_2_se_frente_a_m.png',dpi=120);plt.close(fig)
    fig,ax=plt.subplots(figsize=(4,3));ax.errorbar([e['m'] for e in eps],[e['epsilon_floor'] for e in eps],yerr=[[e['epsilon_floor']-e['q10'] for e in eps],[e['q90']-e['epsilon_floor'] for e in eps]],fmt='o-')
    ax.set_xscale('log',base=2);ax.set_xlabel('m');ax.set_ylabel('ε_floor');fig.tight_layout();fig.savefig(out/'fig_3_3_epsilon_floor.png',dpi=120);plt.close(fig)
def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter);sub=p.add_subparsers(dest='cmd',required=True)
    r=sub.add_parser('replicas',help='noise of the summaries from replicas of one parameter point');r.add_argument('runs',nargs='+');r.add_argument('--out',required=True)
    r.add_argument('--T',type=float,default=20000.0);r.add_argument('--post-T',type=float,help='also the drift from T to this time (e.g. 30000)')
    r.add_argument('--m-max',type=int,default=20);r.add_argument('--floor-m',default='1,2,4,8');r.add_argument('--resamples',type=int,default=2000)
    r.add_argument('--sigma',help='weights 1/sigma_j for epsilon_floor from this pool CSV (column sigma_pooled); default: these replicas')
    r.add_argument('--transform',choices=('none','sqrt'),default='none',help='sqrt: square root of the counts');r.add_argument('--tolerance',choices=('sd','e2'),default='sd')
    r.add_argument('--seed',type=int,default=0);r.add_argument('--no-drug',action='store_true');r.add_argument('--plots',action='store_true');r.set_defaults(func=cmd_replicas)
    q=sub.add_parser('pool',help='sigma_j of several points and their ratio');q.add_argument('dirs',nargs='+');q.add_argument('--out',required=True);q.set_defaults(func=cmd_pool)
    s=sub.add_parser('snr',help='signal-to-noise over a design with one replica per point');s.add_argument('runs',nargs='+');s.add_argument('--sigma',required=True)
    s.add_argument('--sigma-column',default='sigma_pooled');s.add_argument('--out',required=True);s.add_argument('--T',type=float,default=20000.0)
    s.add_argument('--thresholds',default='4,5,8');s.add_argument('--m-max',type=int,default=16);s.add_argument('--transform',choices=('none','sqrt'),default='none');s.set_defaults(func=cmd_snr)
    a=p.parse_args(argv);a.func(a)
if __name__=='__main__':main()
