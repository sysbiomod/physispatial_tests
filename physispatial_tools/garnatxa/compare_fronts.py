"""Steady-state fronts of the fast configuration against reference runs and the front law (task 4.2).

  compare_fronts.py PLAN --root DIR [--reference-plan plans/ref_yz60.txt --reference-root DIR] [--out frentes.md] [--csv frentes.csv]

With --reference-plan the reference is the mean steady-state d_min per C of those runs and the law is refitted
from them (centred domain). Without it, the earlier reference values are used: they were obtained with the off-centre domain.

For each run of the plan: d_min at steady state (mean over the last window). Runs stopped by
--stop-at-ss use the summary in the manifest; the others are analysed with steady_state.py and flagged.
Acceptance: |mean d_min per C - reference| <= 15 micron for every C, and the law refitted with these runs
gives L between 105 and 122 micron."""
# Resumen en español. Valores de referencia anteriores (resultados_ss.csv del 30-11-2026, llenado del 75 %, semilla 42,
# media de d_min en la última ventana): 392,83 µm con C = 5e-7, 490,82 con 1,2e-6 y 595,21 con 3e-6.
# Ley ajustada con ellos: d_min = 113,6 · ln(C / 1,546e-8). El reajuste es una regresión lineal de d_min
# frente a ln C con todas las ejecuciones que llegaron al estacionario: pendiente L y C* = exp(-a/L).
import argparse,csv,json,math,statistics,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent));sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from batch import read_plan
REFERENCE_OFFCENTRE={5e-7:392.83,1.2e-6:490.82,3e-6:595.21};LAW_L=113.6;LAW_C_STAR=1.546e-8
TOLERANCE=15.0;L_RANGE=(105.0,122.0)
def law(C,L=LAW_L,c_star=LAW_C_STAR):return L*math.log(C/c_star)
def front(run):
    """d_min estacionario y datos de una ejecución (None si no hay salidas)."""
    m=json.loads((run/'run_manifest.json').read_text());ss=m.get('steady_state') or {}
    out=dict(name=run.name,C=m['concentration'],seed=m['seed'],state=m['state'],initial_front=m.get('tissue_front_distance'),prism_length=m.get('prism_length'),
             wall_h=m.get('wall_seconds',0)/3600 if m.get('wall_seconds') else None,ss_time=ss.get('ss_time'),stop_time=ss.get('last_state_time'),
             reached=bool(ss.get('reached')),warnings=list(ss.get('warnings',[])))
    if m['state']=='STOPPED_AT_STEADY_STATE' or (ss.get('reached') and ss.get('final_d_min_mean') is not None):
        out['d_min']=ss['final_d_min_mean']
    else:
        import steady_state
        states,info=steady_state.load_run(run)
        monitor,sustained=steady_state.analyze(states,m.get('stop_at_ss') or steady_state.CRITERION,info['drug_time'])
        if not monitor.evaluations:return None
        out.update(d_min=monitor.evaluations[-1]['d_min']['mean'],reached=sustained is not None,ss_time=sustained,stop_time=states[-1]['time'])
        out['warnings'].append('sin parada por estacionario: d_min es la media de la última ventana'+('' if sustained is not None else ' y la ventana no cumple el criterio'))
    return out
def fit(points):
    """Regresión d = a + L·ln C: devuelve L, C* y R²."""
    x=[math.log(c) for c,_ in points];y=[d for _,d in points]
    if len(set(x))<2:return None  # hacen falta al menos dos concentraciones distintas
    mx,my=statistics.mean(x),statistics.mean(y);sxx=sum((v-mx)**2 for v in x)
    L=sum((a-mx)*(b-my) for a,b in zip(x,y))/sxx;a=my-L*mx
    ss_res=sum((b-(a+L*v))**2 for v,b in zip(x,y));ss_tot=sum((b-my)**2 for b in y)
    return L,math.exp(-a/L),1-ss_res/ss_tot if ss_tot>0 else 1.0
def reference_from_runs(plan,root):
    """Referencias a partir de ejecuciones (por ejemplo plans/ref_yz60.txt): d_min medio por C de las que llegaron al
    estacionario y ley ajustada con ellas. Devuelve ({C: d_min}, (L, C*), filas)."""
    rows=[r for r in (front(Path(root)/n) for n,_ in read_plan(plan) if has_outputs(Path(root)/n)) if r]
    by={}
    for r in rows:
        if r['reached']:by.setdefault(r['C'],[]).append(r['d_min'])
    result=fit([(C,d) for C,v in by.items() for d in v])
    return {C:statistics.mean(v) for C,v in by.items()},(result[:2] if result else None),rows
def has_outputs(run):
    return (run/'run_manifest.json').is_file() and (run/'output').is_dir() and any((run/'output').glob('output*.xml'))
def compare(rows,reference=None,law_params=None,label=None):
    """Compara los frentes con reference ({C: d_min}) y con la ley law_params = (L, C*). Sin argumentos usa los valores
    de referencia anteriores, obtenidos con el dominio descentrado (frente torcido): sólo orientativos."""
    if reference is None:reference,label=REFERENCE_OFFCENTRE,label or 'referencias anteriores (dominio descentrado, orientativo)'
    label=label or 'referencias';L0,C0=law_params or (LAW_L,LAW_C_STAR);lw=lambda C:law(C,L0,C0)
    md=['# Frente estacionario de la configuración rápida','',f'Referencia: {label}. Ley: d_min = {L0:.1f} · ln(C / {C0:.4g}).','',
        '| Ejecución | C | Semilla | Estado | Frente inicial (µm) | Prisma (µm) | d_min (µm) | Δ referencia | Δ ley | t estac. (min) | Parada (min) | Horas |',
        '|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    f=lambda v,fmt:'' if v is None else format(v,fmt)
    for r in rows:
        ref=reference.get(r['C'])
        md.append(f'| {r["name"]} | {r["C"]:g} | {r["seed"]} | {r["state"]} | {f(r["initial_front"],".1f")} | {f(r["prism_length"],"g")} | {r["d_min"]:.1f} | '
                  f'{f(ref and r["d_min"]-ref,"+.1f")} | {r["d_min"]-lw(r["C"]):+.1f} | {f(r["ss_time"],".0f")} | {f(r["stop_time"],".0f")} | {f(r["wall_h"],".1f")} |')
    md+=['','| C | Ejecuciones | d_min medio | Referencia | Δ referencia | Ley | Δ ley | ¿≤ 15 µm? |','|---:|---:|---:|---:|---:|---:|---:|---|']
    ok=True;by={}
    for r in rows:by.setdefault(r['C'],[]).append(r)
    for C,rs in sorted(by.items()):
        mean=statistics.mean(r['d_min'] for r in rs);ref=reference.get(C);delta=mean-ref if ref else None
        good=delta is not None and abs(delta)<=TOLERANCE and all(r['reached'] for r in rs);ok&=good if ref else True
        md.append(f'| {C:g} | {len(rs)} | {mean:.1f} | {f(ref,".1f")} | {f(delta,"+.1f")} | {lw(C):.1f} | {mean-lw(C):+.1f} | {"sí" if good else "NO"} |')
    missing=[C for C in REFERENCE_OFFCENTRE if C not in by]
    if missing:ok=False;md.append(f'\nFaltan ejecuciones con C = {", ".join(f"{c:g}" for c in missing)}.')
    result=fit([(r['C'],r['d_min']) for r in rows if r['reached']])
    if result:
        L,c_star,r2=result;inside=L_RANGE[0]<=L<=L_RANGE[1];ok&=inside
        md+=['',f'Ley reajustada con estas ejecuciones: L = {L:.1f} µm (aceptable de {L_RANGE[0]:g} a {L_RANGE[1]:g}: {"sí" if inside else "NO"}), C* = {c_star:.3g}, R² = {r2:.4f}. '
             f'Ley de la referencia: L = {L0:.1f}, C* = {C0:.4g}; teórico √(D/k) = 111,8 µm.']
    else:ok=False;md.append('\nNo hay ejecuciones suficientes en el estacionario para reajustar la ley.')
    warnings=[f'- {r["name"]}: {w}' for r in rows for w in r['warnings']]
    if warnings:md+=['','Avisos:','']+warnings
    md+=['',f'**Resultado: {"ACEPTADA" if ok else "NO ACEPTADA"}** (tolerancia {TOLERANCE:g} µm en las tres C y L entre {L_RANGE[0]:g} y {L_RANGE[1]:g} µm).',
         'Si no se acepta: lanza las variantes sólo 1c (sólo el tejido compactado) y sólo 1d (sólo el prisma recortado) para ver qué opción mueve el frente, y sube --tissue-depth o --front-margin. Desde la raíz del repositorio en Garnatxa:',
         '','```bash','sbatch --array=0-5 --time=48:00:00 --export=ALL,PER_TASK=1 physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/validate_solo_1c_yz60.txt','sbatch --array=0-2 physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/validate_solo_1d_yz60.txt','```']
    return '\n'.join(md)+'\n',ok
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('plan');p.add_argument('--root',required=True);p.add_argument('--out');p.add_argument('--csv')
    p.add_argument('--reference-plan',help='plan of the reference runs (plans/ref_yz60.txt); without it, the earlier off-centre reference values are used');p.add_argument('--reference-root')
    a=p.parse_args();rows=[];absent=[]
    for name,_ in read_plan(a.plan):
        run=Path(a.root)/name;r=front(run) if has_outputs(run) else None
        (rows.append(r) if r else absent.append(name))
    if not rows:p.exit(1,'No runs with outputs yet\n')
    reference=law_params=label=None
    if a.reference_plan:
        reference,law_params,_=reference_from_runs(a.reference_plan,a.reference_root or a.root);label=f'ejecuciones de {Path(a.reference_plan).name} (media por C)'
        if not reference:p.exit(1,'No reference run has reached steady state yet\n')
    text,ok=compare(rows,reference,law_params,label)
    if absent:text+=f'\nSin resultados todavía: {", ".join(absent)}.\n'
    if a.out:Path(a.out).write_text(text)
    if a.csv:
        with open(a.csv,'w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=[k for k in rows[0] if k!='warnings'],extrasaction='ignore',lineterminator='\n');w.writeheader();w.writerows(rows)
    sys.stdout.write(text);return 0 if ok else 3
if __name__=='__main__':sys.exit(main())
