"""Summaries of the Garnatxa profiling runs (task 3).

  summarize_profile.py perf|gperftools  RUN_DIR [RUN_DIR ...] [--out perfil.md]
      groups the symbols of perf_report.txt (perf report --no-children --sort symbol --stdio) into
      categories and gives the percentage of each; with perf_report_children.txt also the inclusive time
      of the main-loop functions. Reads simulation.log for seconds per simulated minute. With gperftools, the
      reports are the ones written by gperftools_report.py, in the same format.
  summarize_profile.py times RUN_DIR [RUN_DIR ...] [--out eliminacion.md]
      table of the profile_elimination.sbatch runs (/usr/bin/time -v in time.txt).
Standard library only."""
# Resumen en español: agrupa las funciones del informe de perf en categorías (mecánica, transporte del
# fármaco, red booleana, difusión, guardado, fenotipo, sistema y otros) y da el porcentaje de cada una.
# Las expresiones de CATEGORIES se pueden ampliar si en "otros" aparecen funciones que pesan; el informe
# lista las más pesadas de cada categoría para revisarlo. También calcula los segundos de pared por
# minuto simulado (sin contar el arranque) a partir de simulation.log y los compara con la configuración
# de referencia: de 35 h 50 min a 43 h 3 min para 30.000 min con unas 5.500 a 6.700 células al final.
import argparse,json,math,re,statistics,sys
from pathlib import Path
# Orden importante: gana la primera categoría cuya expresión aparece en el nombre del símbolo.
CATEGORIES=[
  ('transporte del fármaco',r'drug_transport_model|calculate_diffusion_flux'),
  ('red booleana (MaBoSS)',r'MaBoSS|MaBEst|CTBNDL|StochasticSimulation|NetworkState|\bNetwork::|\bNode::|Expression|IStateGroup|PopNetwork|RunConfig|SymbolTable|'
                           r'update_boolean_model|anti_node_mapping|Hill_response|update_cell_from_boolean|_update_intracellular|update_monitor_variables|PhysiBoSS'),
  # Operaciones con vectores de BioFVM (norm, +, -): las usan sobre todo la mecánica y el transporte; quién las llama se ve en el tiempo inclusivo.
  ('aritmética de vectores (BioFVM::norm, operadores)',r'BioFVM::norm|BioFVM::operator'),
  ('difusión (BioFVM)',r'diffusion_decay_solver|[Tt]homas|simulate_diffusion_decay|[Dd]irichlet|simulate_cell_sources_and_sinks|simulate_secretion|axpy'),
  ('búsquedas por nombre (custom data, densidades)',r'find_variable_index|find_density_index|find_cell_definition|find_signal_index|find_behavior_index'),
  ('guardado (salidas)',r'save_PhysiCell|SVG|MultiCellDS|matlab|pugi|add_PhysiCell|add_BioFVM|display_simulation_status|_IO_|fwrite|ostream|printf'),
  ('mecánica',r'add_potentials|update_position|update_all_cells|custom_function|add_ecm_interaction|custom_cell_ecm|contact_function|update_velocity|'
              r'update_cell_velocity|nearby_|interacting|update_voxel_in_container|update_voxel_index|domain_edge|distance_to_domain|spring|Cell_Container|'
              r'mechanics|assign_position|is_neighbor_voxel|get_current_mechanics_voxel'),
  ('fenotipo y ciclo celular',r'advance_bundled_phenotype|update_cell_and_death_parameters|update_cell_growth_parameters|pressure_effect|Cycle|Phenotype|'
                              r'Death|Volume|volume_update|advance_cycle|divide|flag_for|start_death|Cell::die|Secretion|Molecular'),
  ('OpenMP y sistema',r'gomp|GOMP|omp_|^0x|\[k\]|kernel|syscall|futex|sched_'),
  # [libc.so.6]: funciones internas de libc sin símbolo en el perfil de gperftools; casi todas son del reparto de memoria y de las copias.
  ('memoria (malloc, copias)',r'malloc|free|operator new|operator delete|memcpy|memmove|memset|_int_|cfree|realloc|\[libc'),
]
MAIN_LOOP=[('difusión: simulate_diffusion_decay o su solver','simulate_diffusion_decay|diffusion_decay_solver'),('transporte del fármaco: drug_transport_model_main','drug_transport_model_main'),
           ('células: Cell_Container::update_all_cells (mecánica, fenotipo y MaBoSS)','Cell_Container::update_all_cells'),
           ('guardado: save_PhysiCell_to_MultiCellDS_v2','save_PhysiCell_to_MultiCellDS_v2'),('Dirichlet: apply_dirichlet_conditions','apply_dirichlet_conditions'),
           ('red booleana: MaBoSSIntracellular::update','MaBoSSIntracellular::update'),
           ('mecánica a medida: custom_function (incluye find_nearby_interacting_cells)','custom_function'),
           ('arranque: MaBoSSNetwork::init_maboss (lee la red de cada célula)','MaBoSSNetwork::init_maboss')]
# Configuración de referencia: 30.000 min, 1 hilo, un núcleo por simulación.
REFERENCE=[('C = 1,2e-6 (unas 5.500 células al final)',(34*3600+50*60)/30000,5500),('C = 5e-7 (unas 6.700 células al final)',(43*3600+3*60)/30000,6700)]
LINE=re.compile(r'^\s*(\d+(?:\.\d+)?)%\s+(?:(\d+(?:\.\d+)?)%\s+)?\[(.)\]\s+(.*?)\s*$')
def classify(symbol,space='.'):
    text=symbol if space!='k' else '[k] '+symbol
    for name,pattern in CATEGORIES:
        if re.search(pattern,text):return name
    return 'otros'
def parse_report(path):
    """[(porcentaje, porcentaje propio o None, espacio, símbolo)] de las líneas de símbolos de perf report --stdio.
    Las líneas de los grafos de llamadas (con | o --) no encajan con el patrón y se ignoran."""
    rows=[]
    for line in Path(path).read_text(errors='replace').splitlines():
        if line.startswith('#'):continue
        m=LINE.match(line)
        if m:rows.append((float(m.group(1)),float(m.group(2)) if m.group(2) else None,m.group(3),m.group(4)))
    return rows
def seconds(text):
    """'0 days, 1 hours, 2 minutes, and 3.5 seconds' -> segundos."""
    d={unit:value for value,unit in re.findall(r'([\d.e+-]+) (day|hour|minute|second)',text)}
    return sum(float(v)*f for v,f in [(d.get('day',0),86400),(d.get('hour',0),3600),(d.get('minute',0),60),(d.get('second',0),1)])
def loop_speed(log,minutes=None):
    """Minutos simulados, segundos del bucle (sin el arranque) y agentes al principio y al final, de simulation.log.
    Si la simulación terminó sola, el main imprime 'Total simulation runtime' (todo el bucle, sin el arranque):
    se usa con minutes (el horizonte simulado, del manifest). Si no, la última línea de estado de un guardado."""
    t=None;agents=[];loop=None;lines=Path(log).read_text(errors='replace').splitlines()
    for i,line in enumerate(lines):
        m=re.match(r'current simulated time: ([\d.e+-]+) min',line)
        if m:t=float(m.group(1))
        m=re.match(r'total agents: (\d+)',line)
        if m:agents.append(int(m.group(1)))
        if line.startswith('total wall time:') and t is not None:loop=(t,seconds(line))
        if line.startswith('Total simulation runtime') and minutes and i+1<len(lines):loop=(float(minutes),seconds(lines[i+1]))
    if not loop or loop[0]<=0:return None
    return dict(minutes=loop[0],loop_seconds=loop[1],s_per_min=loop[1]/loop[0],agents_start=agents[0] if agents else None,agents_end=agents[-1] if agents else None)
def reference_lines(s_per_min,cells):
    out=[]
    for label,ref,ref_cells in REFERENCE:
        line=f'- frente a la referencia {label}: {ref:.2f} s/min, {s_per_min/ref:.2f} veces'
        if cells:line+=f'; por cada 1.000 células: {1000*s_per_min/cells:.3f} frente a {1000*ref/ref_cells:.3f} s/min'
        out.append(line)
    return out
def perf_summary(runs,tool='perf'):
    md=[f'# Perfil con {tool}','']
    totals={}
    for run in map(Path,runs):
        report=run/'perf_report.txt'
        if not report.is_file():md+=[f'## {run.name}','',f'Falta {report}.',''];continue
        rows=parse_report(report);cat={};top={}
        for pct,_,space,sym in rows:
            c=classify(sym,space);cat[c]=cat.get(c,0)+pct;top.setdefault(c,[]).append((pct,sym))
        md+=[f'## {run.name}','','| Categoría | % del tiempo | Funciones que más pesan |','|---|---:|---|']
        for c,v in sorted(cat.items(),key=lambda kv:-kv[1]):
            names='; '.join(f'{s[:70]} ({p:.1f} %)' for p,s in sorted(top[c],reverse=True)[:3])
            md.append(f'| {c} | {v:.1f} | {names} |');totals.setdefault(c,[]).append(v)
        md.append(f'| total de las líneas leídas | {sum(cat.values()):.1f} | |')
        children=run/'perf_report_children.txt'
        if children.is_file():
            inc=parse_report(children);md+=['','Tiempo inclusivo de las funciones del bucle principal (incluye lo que llaman):','']
            for label,key in MAIN_LOOP:
                v=max([p for p,_,_,s in inc if re.search(key,s)],default=None)
                md.append(f'- {label}: '+('no aparece' if v is None else f'{v:.1f} %'))
        manifest=json.loads((run/'run_manifest.json').read_text()) if (run/'run_manifest.json').is_file() else {}
        speed=loop_speed(run/'simulation.log',manifest.get('max_time')) if (run/'simulation.log').is_file() else None
        if speed:
            cells=statistics.mean([v for v in (speed['agents_start'],speed['agents_end']) if v]) if speed['agents_start'] else None
            md+=['',f'Velocidad: {speed["s_per_min"]:.2f} s de pared por minuto simulado ({speed["minutes"]:g} min, {speed["loop_seconds"]:.0f} s sin contar el arranque; '
                 f'células de {speed["agents_start"]} a {speed["agents_end"]}). Con el perfilador activo la ejecución va algo más lenta.']+reference_lines(speed['s_per_min'],cells)
        others=sorted(top.get('otros',[]),reverse=True)[:10]
        if others:md+=['','Lo más pesado en "otros" (si algo es claramente de una categoría, añade su nombre a CATEGORIES):','']+[f'- {p:.2f} % {s}' for p,s in others]
        md.append('')
    if len(runs)>1 and totals:
        md+=['## Media de las simulaciones','','| Categoría | % medio |','|---|---:|']+[f'| {c} | {statistics.mean(v):.1f} |' for c,v in sorted(totals.items(),key=lambda kv:-statistics.mean(kv[1]))]
    return '\n'.join(md)+'\n'
def gnu_time(path):
    """Tiempo de pared (s) y memoria máxima (MB) de un fichero de /usr/bin/time -v."""
    text=Path(path).read_text(errors='replace');wall=rss=None
    m=re.search(r'Elapsed \(wall clock\) time.*?: ([\d:.]+)',text)
    if m:
        parts=[float(p) for p in m.group(1).split(':')];wall=sum(p*60**i for i,p in enumerate(reversed(parts)))
    m=re.search(r'Maximum resident set size \(kbytes\): (\d+)',text)
    if m:rss=int(m.group(1))/1024
    return wall,rss
def times_summary(runs):
    md=['# Ejecuciones de eliminación','','| Ejecución | Células iniciales | Guardado (min) | Pared total (s) | Arranque (s) | s/min simulado | Memoria máx. (MB) |','|---|---:|---:|---:|---:|---:|---:|']
    data={}
    for run in map(Path,runs):
        m=json.loads((run/'run_manifest.json').read_text()) if (run/'run_manifest.json').is_file() else {}
        wall,rss=gnu_time(run/'time.txt') if (run/'time.txt').is_file() else (m.get('wall_seconds'),None)
        speed=loop_speed(run/'simulation.log',m.get('final_time')) if (run/'simulation.log').is_file() else None
        setup=wall-speed['loop_seconds'] if wall and speed else None
        data[run.name]=dict(manifest=m,wall=wall,rss=rss,speed=speed)
        f=lambda v,fmt:'' if v is None else format(v,fmt)
        md.append(f'| {run.name} | {m.get("initial_cells","")} | {f(m.get("save_interval"),"g")} | {f(wall,".0f")} | {f(setup,".0f")} | '
                  f'{f(speed and speed["s_per_min"],".2f")} | {f(rss,".0f")} |')
    md.append('')
    n,s,h=data.get('normal'),data.get('guardado_10'),data.get('mitad_celulas')
    if n and n['speed']:
        md+=reference_lines(n['speed']['s_per_min'],n['manifest'].get('initial_cells'))
        if s and s['speed']:
            saves=lambda d:int(d['speed']['minutes']//d['manifest']['save_interval'])+1
            extra=saves(s)-saves(n)
            if extra>0:
                per=(s['speed']['loop_seconds']-n['speed']['loop_seconds'])/extra
                md.append(f'- Coste de cada guardado: unos {per:.2f} s; con guardado cada 100 min es el {100*per/(100*n["speed"]["s_per_min"]):.2f} % del tiempo.')
        if h and h['speed']:
            ratio=h['speed']['s_per_min']/n['speed']['s_per_min'];cells=h['manifest'].get('initial_cells',0)/max(n['manifest'].get('initial_cells',1),1)
            # Exponente e de coste ∝ células^e. Ojo: mitad_celulas tiene menos densidad, así que cada célula tiene
            # menos vecinas a distancia de interacción (con la rejilla de 14,8 µm, 18; con la de 18,65 µm, 6).
            e=math.log(ratio)/math.log(cells) if 0<cells<1 and ratio>0 else math.nan
            meaning=('casi proporcional al número de células' if abs(e-1)<0.15 else
                     'crece más deprisa que el número de células: con menos densidad cada célula tiene menos vecinas y la mecánica pesa menos' if e>1 else
                     'hay una parte que no depende de las células (difusión, sobre todo)')
            md.append(f'- Con el {100*cells:.0f} % de las células, el tiempo por minuto simulado es el {100*ratio:.0f} % (coste ∝ células^{e:.2f}): {meaning}.')
    return '\n'.join(md)+'\n'
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('mode',choices=['perf','gperftools','times']);p.add_argument('runs',nargs='+');p.add_argument('--out')
    a=p.parse_args();text=times_summary(a.runs) if a.mode=='times' else perf_summary(a.runs,a.mode)
    if a.out:Path(a.out).write_text(text)
    sys.stdout.write(text)
if __name__=='__main__':main()
