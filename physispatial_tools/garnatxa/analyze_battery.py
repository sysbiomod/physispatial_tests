"""Analysis of the centred-domain battery (submit_battery_yz60.sh).

  analyze_battery.py --root RUNS_ROOT [--out bateria_yz60.md] [--csv-dir DIR] [--tolerance 15]

1. Reference runs (plans/ref_yz60.txt): steady-state d_min per run (steady_state.py, the reference analysis definitions), first and
   sustained steady-state times, +-10 micron band times, spread of d_min between seeds per concentration, and the
   front law refitted with them. The rows are also written with the columns of the reference resultados_ss.csv.
2. Fast configuration (plans/validate_fast_yz60.txt and, if present, the solo variants): compared with these
   references and this law, with compare_fronts.py.
Runs that are missing or still running are listed. Read-only: nothing is written in the run folders."""
# Resumen en español: análisis de la batería con el dominio centrado (sólo simulaciones sin el frente torcido).
# La variabilidad de d_min entre semillas es la tolerancia real de la validación: si el rango entre semillas
# pasa de --tolerance (15 µm, la acordada), avisa.
import argparse,csv,math,statistics,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));sys.path.insert(0,str(HERE.parent))
from batch import read_plan
from compare_fronts import compare,fit,front,has_outputs,L_RANGE
from steady_state import CRITERION,SUMMARY_COLUMNS,analyze,band_entry,e2_analyze,e2_at,load_run,summary_row
def analyse(run,cfg=CRITERION):
    """Resumen del criterio de referencia de una ejecución y los tiempos de la banda de ±10 µm alrededor del d_min final y del medio."""
    states,info=load_run(run,cfg);monitor,sustained=analyze(states,cfg,info['drug_time'])
    row=summary_row(info['name'],info['concentration'],info['seed'],states,monitor,sustained,cfg)
    t=[s['time'] for s in states];d=[s['d_min'] for s in states]
    row['band_final']=band_entry(t,d,d[-1]) if math.isfinite(d[-1]) else (math.nan,math.nan)
    row['band_mean']=band_entry(t,d,row['final_mean_d_min']) if row.get('final_mean_d_min') is not None else (math.nan,math.nan)
    return row
PLANS=HERE/'plans'
def e2_label(run):
    """Criterio E2 (calibrado con el ruido) a los 20.000 y a los 30.000 min y desde cuándo es estacionaria al final."""
    states,_=load_run(run);ev=e2_analyze(states)
    lab=lambda T:'' if e2_at(ev,T) is None else ('sí' if e2_at(ev,T)['stationary'] else 'no')
    return lab(20000.0),lab(30000.0),(ev[-1]['since'] if ev else None)
def references(root,plan,tolerance):
    # Desde el 4-12-2026 (E2, punto 1): ninguna simulación se descarta por su etiqueta de estacionario. La variabilidad entre semillas y
    # la ley usan todas las que tienen la última ventana; la etiqueta (criterio de referencia y E2) se informa al lado.
    md=['## 1. Referencias con el dominio centrado','',
        '| Ejecución | C | Semilla | Estado | t final | d_min (última ventana) | Primera ventana estacionaria (criterio de referencia) | Estacionario sostenido desde (criterio de referencia) | ±10 µm sostenido desde | E2 a 20.000 / 30.000 min | E2: estacionaria desde | Células vivas |',
        '|---|---:|---:|---|---:|---:|---:|---:|---:|---|---:|---:|']
    rows=[];missing=[];warn=[]
    f=lambda v,fmt='.0f':'' if v is None or (isinstance(v,float) and math.isnan(v)) else format(float(v),fmt)
    for name,_ in read_plan(plan):
        run=root/name
        if not has_outputs(run):missing.append(name);continue
        r=analyse(run);r['run']=name;rows.append(r);e20,e30,since=e2_label(run)
        md.append(f'| {name} | {float(r["concentration"]):g} | {r["seed"]} | {run_state(run)} | {f(r["final_time"])} | '
                  f'{f(r.get("final_mean_d_min"),".1f")} | {f(r.get("first_ss_time"))} | {f(r.get("sustained_ss_time"))} | {f(r["band_mean"][1])} | {e20} / {e30} | {f(since)} | {f(r.get("final_mean_live_cells"))} |')
    md+=['','| C | Semillas | d_min por semilla | Media | Desviación típica | Rango |','|---:|---|---|---:|---:|---:|']
    by={}
    for r in rows:
        if r.get('final_mean_d_min') is not None:by.setdefault(float(r['concentration']),[]).append(r)
    for C,rs in sorted(by.items()):
        v=[float(r['final_mean_d_min']) for r in rs];sd=statistics.stdev(v) if len(v)>1 else None;spread=max(v)-min(v)
        md.append(f'| {C:g} | {", ".join(str(r["seed"]) for r in rs)} | {", ".join(f"{x:.1f}" for x in v)} | {statistics.mean(v):.1f} | {f(sd,".1f")} | {spread:.1f} |')
        if len(v)>1 and spread>tolerance:warn.append(f'C = {C:g}: el rango entre semillas ({spread:.1f} µm) supera la tolerancia de {tolerance:g} µm.')
    law=fit([(C,float(r['final_mean_d_min'])) for C,rs in by.items() for r in rs])
    if law:
        L,c_star,r2=law
        md+=['',f'Ley del frente con estas referencias: d_min = {L:.1f} · ln(C / {c_star:.4g}), R² = {r2:.4f} '
             f'({sum(len(v) for v in by.values())} ejecuciones en {len(by)} concentraciones). Ley anterior, con el dominio descentrado: L = 113,6 µm, C* = 1,546e-8; teórico √(D/k) = 111,8 µm.']
    else:md+=['','Todavía no hay referencias suficientes (con su última ventana) para ajustar la ley.']
    md+=['']+([f'**AVISO:** {w}' for w in warn] or [f'El rango de d_min entre semillas no supera {tolerance:g} µm en ninguna C (o no hay semillas suficientes).'])
    if missing:md+=['',f'Sin resultados todavía ({len(missing)}): {", ".join(missing)}.']
    reference={C:statistics.mean(float(r['final_mean_d_min']) for r in rs) for C,rs in by.items()}
    return md,rows,reference,(law[:2] if law else None),warn
def run_state(run):
    import json
    try:return json.loads((run/'run_manifest.json').read_text())['state']
    except (OSError,ValueError,KeyError):return '?'
def fast(root,plan,reference,law):
    rows=[];missing=[]
    for name,_ in read_plan(plan):
        run=root/name;r=front(run) if has_outputs(run) else None
        (rows.append(r) if r else missing.append(name))
    if not rows:return [f'## {plan.stem}','','Sin resultados todavía.',''],None
    text,ok=compare(rows,reference or None,law,'referencias con el dominio centrado (media por C)' if reference else None)
    text=text.replace('# Frente estacionario de la configuración rápida',f'## {plan.stem}')
    if missing:text+=f'\nSin resultados todavía: {", ".join(missing)}.\n'
    return text.splitlines(),ok
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--root',required=True,help='RUNS_ROOT: contains ref_yz60/, validate_fast_yz60/, ...');p.add_argument('--out');p.add_argument('--csv-dir')
    p.add_argument('--tolerance',type=float,default=15.0)
    a=p.parse_args();root=Path(a.root)
    md=['# Batería con el dominio centrado (sólo simulaciones sin el frente torcido)','']
    ref_md,ref_rows,reference,law,warn=references(root/'ref_yz60',PLANS/'ref_yz60.txt',a.tolerance);md+=ref_md+['','## 2. Configuración rápida frente a las referencias','']
    if not reference:md+=['Sin referencias todavía: la comparación usa los valores de referencia anteriores (dominio descentrado), sólo orientativos.','']
    verdicts={}
    for name in ('validate_fast_yz60','validate_solo_1c_yz60','validate_solo_1d_yz60'):
        if (root/name).is_dir() or name=='validate_fast_yz60':
            lines,ok=fast(root/name,PLANS/f'{name}.txt',reference,law);md+=lines+[''];verdicts[name]=ok
    md+=['## Resumen','']+[f'- {k}: {"aceptada" if v else "no aceptada" if v is not None else "sin resultados"}' for k,v in verdicts.items()]
    md+=[f'- Referencias: {"AVISO, rango entre semillas mayor que la tolerancia" if warn else "rango entre semillas dentro de la tolerancia"}']
    if verdicts.get('validate_fast_yz60') is False and not (root/'validate_solo_1c_yz60').is_dir():
        md+=['','**La configuración rápida no se acepta.** Siguiente paso: las variantes sólo 1c y sólo 1d (12 simulaciones), para ver qué opción mueve el frente:',
             '','```bash','sbatch --array=0-5 --time=48:00:00 --export=ALL,PER_TASK=1 physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/validate_solo_1c_yz60.txt','sbatch --array=0-2 physispatial_tools/garnatxa/validate_fast_config.sbatch physispatial_tools/garnatxa/plans/validate_solo_1d_yz60.txt','```']
    text='\n'.join(md)+'\n'
    if a.out:Path(a.out).write_text(text)
    if a.csv_dir and ref_rows:
        Path(a.csv_dir).mkdir(parents=True,exist_ok=True)
        with open(Path(a.csv_dir)/'referencias_yz60.csv','w',newline='') as fh:
            w=csv.DictWriter(fh,fieldnames=SUMMARY_COLUMNS,lineterminator='\n',extrasaction='ignore');w.writeheader()
            for r in ref_rows:w.writerow({k:('' if r.get(k) is None else r.get(k)) for k in SUMMARY_COLUMNS})
    sys.stdout.write(text);return 0 if verdicts.get('validate_fast_yz60') and not warn else 3
if __name__=='__main__':sys.exit(main())
