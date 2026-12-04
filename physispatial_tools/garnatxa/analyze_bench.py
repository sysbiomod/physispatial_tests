"""Analysis of the thread benchmark (task 4.1): bench_t<threads>_k<sims per core>_<i> runs.

  analyze_bench.py --root RUNS_ROOT/bench [--minutes MIN [MIN ...]] [--validation-root DIR]
                   [--qos NAME] [--cpu-limit 200] [--max-wall HOURS] [--out rendimiento.md]

Seconds per simulated minute come from simulation.log (without start-up); a full run is extrapolated
as start-up + s/min x minutes, for each duration given with --minutes (e.g. 15000 30000) and for the
mean stop time of the validation runs (--validation-root). At least one of the two is needed.
Standard library only."""
# Resumen en español: dos tablas, porque los objetivos son distintos.
# 1) Validaciones y referencias (pocas simulaciones): horas por simulación completa con 1, 2, 4 y 8 hilos,
#    y cuánto más rápido que con 1 hilo. Referencia: 35 a 43 h con la configuración actual y 1 hilo por núcleo.
# 2) ABC (muchas simulaciones): simulaciones por hora con el límite de 200 CPU por usuario (contando CPU
#    asignadas: un trabajo de h hilos pide 2·h CPU) y días para 300, 1.000 y 10.000 simulaciones, contando
#    por tandas: número de tandas (simulaciones / simulaciones a la vez) por la duración de cada tanda.
#    Referencia: unas 75 al día con la configuración actual (1 hilo, dos por núcleo).
import argparse,json,math,re,statistics,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from summarize_profile import loop_speed
CPU_LIMIT=200;SIZES=(300,1000,10000)
REFERENCE_HOURS=(34+50/60,43+3/60);REFERENCE_PER_DAY=75
NAME=re.compile(r'bench_t(\d+)_k(\d+)_(\d+)')
def collect(root):
    """{(hilos, sims por núcleo): [dict(s_per_min, startup, cells...)]} de las ejecuciones terminadas."""
    out={}
    for run in sorted(Path(root).iterdir()):
        m=NAME.fullmatch(run.name)
        if not m or not (run/'simulation.log').is_file():continue
        manifest=json.loads((run/'run_manifest.json').read_text());speed=loop_speed(run/'simulation.log',manifest.get('final_time'))
        if manifest.get('state') not in ('FINISHED','STOPPED_AT_STEADY_STATE') or not speed:continue
        out.setdefault((int(m.group(1)),int(m.group(2))),[]).append(dict(name=run.name,s_per_min=speed['s_per_min'],
            startup=max(manifest['wall_seconds']-speed['loop_seconds'],0),cells=speed['agents_end'],start_cells=speed['agents_start'],minutes=speed['minutes']))
    return out
def nodes(root):
    """{nodo: [modelo de CPU, simulaciones]} de las ejecuciones terminadas, según batch_info.json (las antiguas no tienen modelo)."""
    out={}
    for run in sorted(Path(root).iterdir()):
        if not NAME.fullmatch(run.name):continue
        try:info=json.loads((run/'batch_info.json').read_text())
        except (OSError,ValueError):continue
        if info.get('state') not in ('FINISHED','STOPPED_AT_STEADY_STATE'):continue
        entry=out.setdefault(info.get('host') or '?',[info.get('cpu_model'),0]);entry[1]+=1
    return out
def nodes_lines(found):
    """Líneas del informe sobre los nodos; aviso si hay más de un nodo, porque entonces se mezclan hilos y CPU."""
    if not found:return []
    text='; '.join(f'{h} ({c or "modelo de CPU no registrado"}): {n}' for h,(c,n) in sorted(found.items()))
    lines=[f'Nodos de las simulaciones medidas: {text}.']
    if len(found)>1:lines.append(f'AVISO: las simulaciones corrieron en {len(found)} nodos distintos; las diferencias entre combinaciones '
                                 'mezclan el número de hilos con la CPU de cada nodo. Repite el estudio en un solo nodo (NODE=cnNN CHAIN=1 submit_bench.sh; '
                                 'el nodo que aquí sale como osdNN es cnNN para SLURM).')
    return lines+['']
def minutes_from_validation(root):
    """Minutos simulados hasta la parada en las ejecuciones de validación que pararon en el estacionario."""
    values=[]
    for manifest in Path(root).glob('*/run_manifest.json'):
        m=json.loads(manifest.read_text())
        if m.get('state')=='STOPPED_AT_STEADY_STATE':values.append(m['steady_state']['last_state_time'])
    if not values:raise ValueError(f'{root}: no run stopped at steady state yet')
    return statistics.mean(values),len(values)
def tables(data,minutes,cpu_limit=CPU_LIMIT,cells=None):
    """Una fila por combinación para una duración de minutes min simulados. time_h: --time recomendado (1,5 veces la
    duración prevista, en horas enteras hacia arriba, como mínimo 1). Con cells, el s/min y el arranque se escalan por
    cells / células iniciales de las simulaciones medidas (coste proporcional al número de células)."""
    rows=[]
    for (t,k),sims in sorted(data.items()):
        measured=statistics.mean(s['s_per_min'] for s in sims)
        start=statistics.mean(s['start_cells'] for s in sims) if all(s.get('start_cells') for s in sims) else None
        factor=cells/start if cells and start else 1.0
        spm=measured*factor;startup=statistics.mean(s['startup'] for s in sims)*factor
        full=startup+spm*minutes;cpus=2*t;jobs=cpu_limit//cpus;at_once=jobs*k
        rows.append(dict(threads=t,per_core=k,n=len(sims),s_per_min=spm,measured_s_per_min=measured,start_cells=start,factor=factor,
                         startup=startup,full_h=full/3600,cpus=cpus,jobs=jobs,at_once=at_once,
                         per_hour=at_once*3600/full,days={n:math.ceil(n/at_once)*full/86400 for n in SIZES},
                         time_h=max(1,math.ceil(1.5*full/3600)),cells=statistics.mean(s['cells'] for s in sims)))
    return rows
def section(minutes,source,rows,qos=None,cpu_limit=CPU_LIMIT,max_wall_h=None):
    """Tablas y recomendaciones para una duración. Con max_wall_h, sólo se recomiendan combinaciones cuyo --time cabe."""
    q=f' en la QoS {qos}' if qos else '';fits=lambda r:max_wall_h is None or r['time_h']<=max_wall_h
    md=[f'## {minutes:.0f} min simulados ({source})','']
    base=next((r for r in rows if r['threads']==1 and r['per_core']==1),None)
    scaled=any(abs(r['factor']-1)>1e-9 for r in rows)
    head=('| Hilos | Sims por núcleo | CPU del trabajo |'+(' s/min medido | s/min escalado |' if scaled else ' s/min simulado |')
          +' Arranque (s) | Horas por simulación | Más rápido que 1 hilo | --time recomendado |')
    md+=['### Validaciones y referencias: horas por simulación','',head+(' ¿Cabe? |' if max_wall_h else ''),
         '|---:|---:|---:|---:|'+('---:|' if scaled else '')+'---:|---:|---:|---:|'+('---|' if max_wall_h else '')]
    for r in rows:
        speed=f'{base["full_h"]/r["full_h"]:.2f} veces' if base else ''
        spm=f'{r["measured_s_per_min"]:.2f} | {r["s_per_min"]:.2f}' if scaled else f'{r["s_per_min"]:.2f}'
        md.append(f'| {r["threads"]} | {r["per_core"]} | {r["cpus"]} | {spm} | {r["startup"]:.0f} | {r["full_h"]:.1f} | {speed} | {r["time_h"]} h |'
                  +((' sí |' if fits(r) else ' no |') if max_wall_h else ''))
    ok=[r for r in rows if fits(r)]
    if ok:
        best=min(ok,key=lambda r:(round(r['full_h'],1),r['cpus']))
        md+=['',f'Recomendación para validaciones: {best["threads"]} hilos, {best["per_core"]} por núcleo ({best["full_h"]:.1f} h por simulación, '
             f'{best["cpus"]} CPU por trabajo, --time={best["time_h"]}:00:00).']
    else:md+=['',f'Ninguna combinación cabe en {max_wall_h:g} h{q}: hace falta otra QoS o una simulación más corta.']
    md+=['',f'### ABC: simulaciones con {cpu_limit} CPU a la vez{q}','',
         '| Hilos | Sims por núcleo | Trabajos a la vez | Sims a la vez | Sims por hora | Sims por día | '+' | '.join(f'Días para {n}' for n in SIZES)+' |',
         '|---:|---:|---:|---:|---:|---:|'+'---:|'*len(SIZES)]
    for r in rows:
        md.append(f'| {r["threads"]} | {r["per_core"]} | {r["jobs"]} | {r["at_once"]} | {r["per_hour"]:.1f} | {24*r["per_hour"]:.0f} | '+' | '.join(f'{r["days"][n]:.1f}' for n in SIZES)+' |')
    if ok:
        top=max(ok,key=lambda r:r['per_hour'])
        md+=['',f'Recomendación para el ABC: {top["threads"]} hilo(s), {top["per_core"]} por núcleo: {24*top["per_hour"]:.0f} simulaciones al día'
             f'{q}, con --time={top["time_h"]}:00:00 (duración prevista {top["full_h"]:.1f} h).']
    return md+['']
def report(sections,found=None,qos=None,cpu_limit=CPU_LIMIT,max_wall_h=None):
    """sections: [(minutos simulados, de dónde sale esa duración, filas de tables)]."""
    q=f' en la QoS {qos}' if qos else ''
    md=['# Rendimiento por hilos (configuración rápida)','']+nodes_lines(found)
    md+=[f'Límite: {cpu_limit} CPU de SLURM a la vez{q}. Cada CPU de SLURM es un hilo de hardware y SLURM asigna núcleos enteros '
         '(2 CPU), así que un trabajo de h hilos de OpenMP pide 2·h CPU, con una o dos simulaciones por núcleo.'
         +(f' Tiempo máximo por trabajo{q}: {max_wall_h:g} h.' if max_wall_h else ''),
         '--time recomendado: 1,5 veces la duración prevista (arranque + s/min x minutos), redondeado hacia arriba a horas enteras.',
         f'Referencia anterior: de {REFERENCE_HOURS[0]:.0f} a {REFERENCE_HOURS[1]:.0f} h por simulación con 1 hilo y un núcleo, '
         f'y unas {REFERENCE_PER_DAY} simulaciones al día (1 hilo, dos por núcleo).','']
    rows=sections[0][2];factors=[r['factor'] for r in rows]
    if any(abs(f-1)>1e-9 for f in factors):
        target=rows[0]['factor']*rows[0]['start_cells'];start=statistics.mean(r['start_cells'] for r in rows)
        md+=[f'Escalado a {target:.0f} células iniciales: las simulaciones medidas empiezan con {start:.0f} (factor {target/start:.3f} sobre el s/min '
             'y el arranque). Supone que el coste por minuto simulado es proporcional al número de células; no escala el tamaño del prisma '
             '(la difusión depende del dominio, no de las células).','']
    for minutes,source,rows_m in sections:md+=section(minutes,source,rows_m,qos,cpu_limit,max_wall_h)
    md.append('Simulaciones medidas: '+', '.join(f'{r["threads"]}h x{r["per_core"]}: {r["n"]} (unas {r["cells"]:.0f} células al final)' for r in rows)
              +'. La extrapolación supone la misma velocidad que en los 2.000 min medidos.')
    return '\n'.join(md)+'\n'
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--root',required=True);p.add_argument('--minutes','--minutes-to-ss',dest='minutes',type=float,nargs='+',default=[])
    p.add_argument('--validation-root');p.add_argument('--qos');p.add_argument('--cpu-limit',type=int,default=CPU_LIMIT)
    p.add_argument('--max-wall',type=float,help='tiempo máximo por trabajo en la QoS, en horas')
    p.add_argument('--cells',type=float,help='células iniciales de la simulación de producción, para escalar el s/min (proporcional)');p.add_argument('--out')
    a=p.parse_args()
    if not a.minutes and not a.validation_root:p.error('give --minutes and/or --validation-root')
    data=collect(a.root)
    if not data:p.exit(1,f'{a.root}: no finished bench_t*_k*_* runs\n')
    durations=[]
    if a.validation_root:
        minutes,n=minutes_from_validation(a.validation_root);durations.append((minutes,f'media de {n} ejecuciones de validación paradas en el estacionario'))
    durations+=[(m,'duración fija') for m in a.minutes]
    sections=[(m,src,tables(data,m,a.cpu_limit,a.cells)) for m,src in durations]
    text=report(sections,nodes(a.root),a.qos,a.cpu_limit,a.max_wall)
    if a.out:Path(a.out).write_text(text)
    sys.stdout.write(text)
if __name__=='__main__':main()
