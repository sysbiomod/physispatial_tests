"""Checks for the Garnatxa scripts without SLURM and without simulations (tasks 3 and 4)."""
# Comprueba la sintaxis de los scripts, que cada línea de los planes la acepta run.py, el estado y el
# relanzamiento de batch.py, el parser de perf y la aritmética de compare_fronts.py y analyze_bench.py.
import csv,json,math,os,shlex,subprocess,sys,tempfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));sys.path.insert(0,str(HERE.parent));sys.path.insert(0,str(HERE/'plans'))
from batch import cpu_model,prune,read_plan,read_plan_options,set_aside,split_batch_options,status
from bank import BANK_KEEP_SEED,BANK_M4_SEED,bank_lines,choose_keep_all,replicas_per_theta,with_bank_columns,with_keep_all_column
from summarize_profile import classify,loop_speed,parse_report,seconds
from gperftools_report import read_maps,read_profile,reports
from compare_fronts import REFERENCE_OFFCENTRE,compare,fit,law
from make_plans import plans as generated_plans
from analyze_bench import nodes,nodes_lines,tables
from analyze_bench import report as bench_report
from run import ROOT,prepare
def manifest(run,**values):
    run.mkdir(parents=True,exist_ok=True);(run/'run_manifest.json').write_text(json.dumps(values))
def main():
    tests={}
    def check(name,result):assert result,name;tests[name]='PASS'
    scripts=sorted(HERE.glob('*.sbatch'))+[HERE/'common.sh',HERE/'submit_bench.sh',HERE/'submit_battery_yz60.sh',HERE/'build_prism.sh']
    check('shell_syntax',all(subprocess.run(['bash','-n',str(s)]).returncode==0 for s in scripts))
    sbatch=[s.read_text() for s in HERE.glob('*.sbatch')]
    check('sbatch_have_partition_and_filled_variables',len(sbatch)==7 and all('#SBATCH --partition=global' in t and '#SBATCH --qos=medium' in t and 'TODO' not in t
          and all(f'{v}="${{{v}:-' in t for v in ('REPO','MODULES','PYTHON','RUNS_ROOT')) and 'MODULE_COMMANDS="${MODULE_COMMANDS-module swap' in t and 'RUNS_ROOT="${RUNS_ROOT:-$HOME/physispatial_runs}"' in t
          and 'MODULE_COMMANDS="${MODULE_COMMANDS-module swap gnu9/9.4.0 gnu14/14.2.0}"' in t for t in sbatch))
    plans={p.stem:read_plan(p) for p in (HERE/'plans').glob('*.txt')}
    names=('ref_yz60','validate_fast_yz60','validate_solo_1c_yz60','validate_solo_1d_yz60','bench_yz60','long_fast','hot_start','pilot_route_b','b1_ref_replicas','corner_lambda140','corner_lambda140_depth260','b1_A_replicas','b1_B_replicas','comp_validation','w4_lhs_design','comp_validation_ext','b1_thetad_replicas')
    check('plans_parse',set(plans)==set(names) and [len(plans[k]) for k in names]==[18,6,6,6,12,8,12,10,40,2,2,40,40,4,80,16,60])
    # Los planes son exactamente lo que genera make_plans.py, y todos usan el dominio centrado (sin frente torcido).
    check('plans_match_make_plans_and_all_use_centred_domain',all((HERE/'plans'/n).read_text()==text for n,text in generated_plans().items())
          and not any('--yz-margin' in a or '--source-footprint' in a for plan in plans.values() for _,a in plan))
    with tempfile.TemporaryDirectory(prefix='garnatxa_') as temp:
        # Cada línea de cada plan la acepta run.py tal cual (preparar sin ejecutar).
        seen={}
        for stem,plan in plans.items():
            for name,args in plan:
                # Desde la raíz del repositorio, como en Garnatxa: hot_start.txt da --cells-file con una ruta relativa a ella.
                r=subprocess.run([sys.executable,'-B',str(ROOT/'physispatial_tools/run.py'),*args,'--output-root',str(Path(temp)/stem),'--name',name,'--prepare-only'],capture_output=True,text=True,cwd=ROOT)
                assert r.returncode==0,(name,r.stderr)
                seen[name]=json.loads((Path(temp)/stem/name/'run_manifest.json').read_text())
        check('every_plan_line_prepares_with_run_py',len(seen)==362 and all(m['domain'][2:]==[-160,200,-160,200] and m['source_voxels']==100 for m in seen.values()))
        fast={n:m for n,m in seen.items() if n.startswith('fast_yz60_')}
        check('validate_fast_is_fast_config',all(m['threads']==1 and m['stop_at_ss'] and m['initial_tissue']=='compact' and m['save_interval']==100
              and m['apoptosis_rate']==6e-5 and m['diffusion']==1250 and m['drug_activation_time']==0 for m in fast.values())
              and {(m['concentration'],m['prism_length']) for m in fast.values()}=={(5e-7,540),(1.2e-6,640),(3e-6,740)})
        refs={n:m for n,m in seen.items() if n.startswith('ref_yz60_')}
        check('references_are_reference_config_centred_30000_min',len(refs)==18 and all(m['threads']==8 and m['max_time']==30000 and m['stop_at_ss'] is None
              and m['initial_tissue']=='full-section' and m['fill_fraction']==0.75 and m['prism_length'] is None and m['save_interval']==100 and m['diffusion']==1250
              and m['apoptosis_rate']==6e-5 and m['decay']==0.1 and m['drug_activation_time']==0 for m in refs.values())
              and {(m['concentration'],m['seed']) for m in refs.values()}=={(c,s) for c in (5e-7,1.2e-6,3e-6,1e-5,2e-5,3.5e-5) for s in (42,43,44)})
        check('solo_variants_isolate_1c_and_1d',all(m['prism_length'] is None and m['tissue_front_law'] for n,m in seen.items() if n.startswith('solo1c'))
              and all(m['prism_length']==seen['fast_yz60_'+n[len('solo1d_yz60_'):]]['prism_length'] and m['cell_spacing']==20 and m['tissue_front_distance']==260
                      for n,m in seen.items() if n.startswith('solo1d')))
        # E1 (horquilla): sin --stop-at-ss, 30.000 min; long_near igual que validate_fast_yz60 salvo la parada (frente 50 µm más cerca
        # que la ley); long_far con el frente 50 µm más lejos que la ley; los dos con 200 µm de tejido y las mismas células.
        near={n[len('long_near_'):]:m for n,m in seen.items() if n.startswith('long_near_')};far={n[len('long_far_'):]:m for n,m in seen.items() if n.startswith('long_far_')}
        check('long_fast_brackets_the_law_front',set(near)==set(far)=={f'C{c}_s{s}' for c in ('5e-7','1.2e-6') for s in (42,43)}
              and all(m['stop_at_ss'] is None and m['max_time']==30000 and m['initial_tissue']=='compact' and m['tissue_depth']==200 for m in [*near.values(),*far.values()])
              and all(abs(far[k]['tissue_front_distance']-near[k]['tissue_front_distance']-100)<0.1 and far[k]['initial_cells']==near[k]['initial_cells']
                      and {x:v for x,v in near[k].items() if x!='stop_at_ss'}=={x:v for x,v in seen['fast_yz60_'+k].items() if x!='stop_at_ss'} for k in near))
        # Arranque en caliente: hot (tejido final de long_near_C1.2e-6 con la misma semilla) y cold (compactado desde la ley) en el mismo
        # prisma de 640 µm que long_near_C1.2e-6, sin --stop-at-ss, 30.000 min, 1 hilo; cada hot carga todas las células de su fichero.
        hot={n:m for n,m in seen.items() if n.startswith('hot_')};cold={n:m for n,m in seen.items() if n.startswith('cold_')}
        tissue=lambda s:ROOT/f'physispatial_tools/garnatxa/plans/tissues/long_near_C1.2e-6_s{s}_30000.csv'
        check('hot_start_pairs_hot_and_cold_in_the_same_prism',len(hot)==len(cold)==6
              and {(m['concentration'],m['seed']) for m in hot.values()}=={(m['concentration'],m['seed']) for m in cold.values()}=={(c,s) for c in (1e-6,1.2e-6,1.5e-6) for s in (42,43)}
              and all(m['prism_length']==640 and m['domain']==seen['long_near_C1.2e-6_s42']['domain'] and m['stop_at_ss'] is None and m['max_time']==30000
                      and m['threads']==1 for m in [*hot.values(),*cold.values()])
              and all(m['initial_tissue']=='custom' and m['cells_file_source']==str(tissue(m['seed']).resolve())
                      and m['initial_cells']==len(tissue(m['seed']).read_text().split()) for m in hot.values())
              and all(m['initial_tissue']=='compact' and m['tissue_front_law'] for m in cold.values()))
        # Piloto de la ruta B: pilot_ref con el mismo manifest que long_near_C1.2e-6 (sólo cambiará el ejecutable); los extremos con el frente
        # de la ley cerca de 150 y de 840 µm, el tejido colocado con C* = 0,145·theta_d y el prisma dentro de los 1.000 µm del original.
        pilot={n[len('pilot_'):]:m for n,m in seen.items() if n.startswith('pilot_')}
        ext={n:m for n,m in pilot.items() if not n.startswith('ref_')}
        check('pilot_route_b_reference_and_extremes',len(pilot)==10 and all(pilot[f'ref_s{s}']==seen[f'long_near_C1.2e-6_s{s}'] for s in (42,43))
              and all(m['concentration']==1.2e-6 and m['max_time']==30000 and m['stop_at_ss'] is None and m['threads']==1 and m['tissue_depth']==200
                      and m['prism_length']<=1000 for m in pilot.values())
              and all(math.isclose(m['tissue_front_law']['c_star'],float(f"{0.145*(m['drug_half_max'] or 1e-7):.4g}"),rel_tol=1e-9) for m in ext.values())
              and sorted(round(m['tissue_front_law']['law_front_distance']) for m in ext.values())==[148,148,150,150,838,838,840,840])
        # Bloque B1: 40 réplicas en theta_ref con la configuración del ABC (C* = 0,145·theta_d = 1,45e-8), semillas 101 a 140 (no 42, 43
        # ni 44), 30.000 min, sin --stop-at-ss, 1 hilo; todas iguales salvo la semilla (y lo que depende de ella: run.xml y el tejido).
        b1={n:m for n,m in seen.items() if n.startswith('b1_ref_')};diff=('seed','run_xml_sha256','input_sha256','changed_XML_elements')
        same=lambda m:{x:v for x,v in m.items() if x not in diff}
        check('b1_replicas_are_the_abc_configuration_with_distinct_seeds',len(b1)==40 and sorted(m['seed'] for m in b1.values())==list(range(101,141))
              and all(same(m)==same(b1['b1_ref_s101']) for m in b1.values()) and len({m['run_xml_sha256'] for m in b1.values()})==40
              and all(m['concentration']==1.2e-6 and m['diffusion']==1250 and m['decay']==0.1 and m['drug_half_max']==1e-7 and m['drug_hill']==2
                      and m['apoptosis_rate']==6e-5 and m['save_interval']==100 and m['drug_activation_time']==0 and m['threads']==1 and m['max_time']==30000
                      and m['stop_at_ss'] is None and m['tissue_depth']==200 and m['initial_tissue']=='compact'
                      and math.isclose(m['tissue_front_law']['c_star'],1.45e-8,rel_tol=1e-9) for m in b1.values()))
        # Esquina lejana del rango previsto de los parámetros: lambda = 140 µm (D = lambda·s_ref, k = s_ref/lambda), theta_d = 10^-7,5, C* = 0,145·theta_d,
        # frente de la ley a unos 779 µm; con 200 µm de tejido (prisma de 940 µm) y, en el plan opcional, 260 µm (prisma de 1.000 µm). Lo demás,
        # como B1 (configuración del ABC), salvo la semilla (42 y 43).
        corner={n:m for n,m in seen.items() if n.startswith('corner_l140')};abc=same(b1['b1_ref_s101'])
        keep=lambda m:{x:v for x,v in same(m).items() if x not in ('diffusion','decay','drug_half_max','tissue_front_law','tissue_front_distance','tissue_depth',
                       'prism_length','domain','domain_x_min','voxel_shift','end_cap_x','source_file','ecm_file','ecm_voxels','initial_cells_csv','initial_cells')}
        check('corner_lambda140_is_the_priors_corner_with_the_abc_configuration',len(corner)==4
              and all(math.isclose(math.sqrt(m['diffusion']/m['decay']),140,rel_tol=1e-6) and math.isclose(math.sqrt(m['diffusion']*m['decay']),math.sqrt(125),rel_tol=1e-6)
                      and math.isclose(m['drug_half_max'],10**-7.5,rel_tol=1e-6) and math.isclose(m['tissue_front_law']['c_star'],0.145*10**-7.5,rel_tol=1e-6)
                      and abs(m['tissue_front_law']['law_front_distance']-779.4)<0.1 and abs(m['tissue_front_distance']-729.4)<0.1 and keep(m)==keep(b1['b1_ref_s101'])
                      for m in corner.values())
              and sorted((m['tissue_depth'],m['prism_length'],m['seed']) for m in corner.values())==[(200,940,42),(200,940,43),(260,1000,42),(260,1000,43)])
        # Resto del bloque 1: theta_A y theta_B (40 réplicas, lambda = 40 y 140 µm, s = s_ref, theta_d = 1e-7, 30.000 min) iguales que B1
        # salvo D, k, la geometría que depende del frente y la semilla.
        for tag,lam in (('A',40),('B',140)):
            rep={n:m for n,m in seen.items() if n.startswith(f'b1_{tag}_')}
            check(f'block1_theta_{tag}_replicas_at_lambda_{lam}',len(rep)==40 and len({m['run_xml_sha256'] for m in rep.values()})==40
                  and all(math.isclose(math.sqrt(m['diffusion']/m['decay']),lam,rel_tol=1e-6) and math.isclose(math.sqrt(m['diffusion']*m['decay']),math.sqrt(125),rel_tol=1e-6)
                          and m['drug_half_max']==1e-7 and math.isclose(m['tissue_front_law']['c_star'],1.45e-8,rel_tol=1e-9) and keep(m)==keep(b1['b1_ref_s101'])
                          and same(m)==same(rep[f'b1_{tag}_s{min(x["seed"] for x in rep.values())}']) for m in rep.values()))
        # Validación de la compensación del sesgo de BioFVM: lambda = 40 y 140 µm con s = s_ref·10^1,5, C y C* multiplicados por el mismo
        # factor f(theta_ref)/f(theta) (así la ley coloca el tejido igual que en theta_A y theta_B, salvo el redondeo de C y C* a 7 cifras:
        # menos de 0,001 µm), y lo demás como theta_A y theta_B.
        comp={n:m for n,m in seen.items() if n.startswith('comp_') and m['seed'] in (42,43)};factor={'l40':0.985606/0.764991,'l140':0.985606/0.703153}
        ref={'l40':seen['b1_A_s201'],'l140':seen['b1_B_s301']};geo=('prism_length','domain','initial_cells','end_cap_x','voxel_shift')
        check('comp_validation_compensates_c_and_c_star_and_keeps_the_geometry',len(comp)==4 and sorted(m['seed'] for m in comp.values())==[42,42,43,43]
              and all(math.isclose(math.sqrt(m['diffusion']/m['decay']),ref[t]['diffusion']**0.5/ref[t]['decay']**0.5,rel_tol=1e-6)
                      and math.isclose(math.sqrt(m['diffusion']*m['decay']),math.sqrt(125)*10**1.5,rel_tol=1e-6) and m['drug_half_max']==1e-7
                      and math.isclose(m['concentration'],1.2e-6*factor[t],rel_tol=1e-6) and math.isclose(m['tissue_front_law']['c_star'],1.45e-8*factor[t],rel_tol=1e-6)
                      and all(m[g]==ref[t][g] for g in geo) and abs(m['tissue_front_distance']-ref[t]['tissue_front_distance'])<1e-3
                      and abs(m['tissue_front_law']['law_front_distance']-ref[t]['tissue_front_law']['law_front_distance'])<1e-3
                      and {x:v for x,v in keep(m).items() if x!='concentration'}=={x:v for x,v in keep(ref[t]).items() if x!='concentration'}
                      for n,m in comp.items() for t in [n.split('_')[1]]))
        # Ampliación de la validación: 8 semillas más por configuración (601 a 608 y 611 a 618), iguales que comp_validation salvo la semilla
        # (y lo que depende de ella), y semillas que no usa ninguna otra simulación de los planes.
        ext={n:m for n,m in seen.items() if n.startswith('comp_') and m['seed']>=600};others={m['seed'] for n,m in seen.items() if n not in ext}
        check('comp_validation_ext_is_comp_validation_with_new_seeds',len(ext)==16
              and sorted(m['seed'] for n,m in ext.items() if n.startswith('comp_l40_'))==list(range(601,609))
              and sorted(m['seed'] for n,m in ext.items() if n.startswith('comp_l140_'))==list(range(611,619))
              and all(same(m)==same(seen['comp_'+n.split('_')[1]+'_s42']) for n,m in ext.items()) and not {m['seed'] for m in ext.values()}&others)
        # Diseño de la semana 4 (opción (a), sin compensación): 80 theta, un punto por tramo en cada eje en escala log (lambda de 34 a 140 µm,
        # s de s_ref·10^-1,5 a s_ref, theta_d de 10^-7,5 a 10^-6,5), 20.000 min, C = 1,2e-6, y el CSV coincide con lo que recibe run.py.
        w4={n:m for n,m in seen.items() if n.startswith('w4_')};rows={r['simulation']:r for r in csv.DictReader((HERE/'plans'/'w4_lhs_design_thetas.csv').open())}
        compensated='comp_factor' in next(iter(rows.values()))  # variante compensada de make_plans.py (PLANS_W4_VARIANT=compensated)
        bounds={'lambda_um':(34,140),'s':(math.sqrt(125)*10**-1.5,math.sqrt(125)*(10**1.5 if compensated else 1)),'theta_d':(10**-7.5,10**-6.5)}
        strata={a:sorted(int(80*(math.log10(float(r[a]))-math.log10(lo))/(math.log10(hi)-math.log10(lo))) for r in rows.values()) for a,(lo,hi) in bounds.items()}
        check('w4_design_is_a_latin_hypercube_on_its_prior_and_matches_its_csv',len(w4)==80 and set(w4)==set(rows) and all(v==list(range(80)) for v in strata.values())
              and all(m['max_time']==20000 and math.isclose(m['concentration'],float(rows[n]['concentration']) if compensated else 1.2e-6,rel_tol=1e-9) and {x:v for x,v in keep(m).items() if x not in ('max_time','concentration')}=={x:v for x,v in keep(b1['b1_ref_s101']).items() if x not in ('max_time','concentration')}
                      and m['seed']==int(rows[n]['seed']) and m['diffusion']==float(rows[n]['D_um2_per_min']) and m['decay']==float(rows[n]['k_per_min'])
                      and math.isclose(m['drug_half_max'],float(rows[n]['theta_d']),rel_tol=1e-6) and math.isclose(m['tissue_front_law']['c_star'],0.145*m['drug_half_max']*(float(rows[n]['comp_factor']) if compensated else 1),rel_tol=1e-6)
                      and math.isclose(math.sqrt(m['diffusion']/m['decay']),float(rows[n]['lambda_um']),rel_tol=1e-6) and m['prism_length']<=1000 for n,m in w4.items()))
        # Ruido frente a theta_d: 30 réplicas en cada extremo (10^-7,5 y 10^-6,5) con lambda y s de theta_ref, C* = 0,145·theta_d, 20.000 min,
        # iguales que B1 salvo theta_d, max_time, la geometría que depende del frente y la semilla.
        td={n:m for n,m in seen.items() if n.startswith('b1_td')}
        check('b1_thetad_replicas_are_theta_ref_at_the_theta_d_extremes',len(td)==60
              and sorted(m['seed'] for n,m in td.items() if n.startswith('b1_tdlo_'))==list(range(701,731))
              and sorted(m['seed'] for n,m in td.items() if n.startswith('b1_tdhi_'))==list(range(731,761))
              and all(m['diffusion']==1250 and m['decay']==0.1 and m['max_time']==20000 and m['concentration']==1.2e-6
                      and math.isclose(m['drug_half_max'],10**(-7.5 if n.startswith('b1_tdlo_') else -6.5),rel_tol=1e-6)
                      and math.isclose(m['tissue_front_law']['c_star'],0.145*m['drug_half_max'],rel_tol=1e-6)
                      and {x:v for x,v in keep(m).items() if x!='max_time'}=={x:v for x,v in keep(b1['b1_ref_s101']).items() if x!='max_time'} for n,m in td.items()))
        # Semillas del ABC: ninguna se repite entre B1, theta_A, theta_B y el diseño, ni con 42, 43 y 44.
        abc_seeds=[m['seed'] for n,m in seen.items() if n.startswith(('b1_','w4_'))]
        check('abc_seeds_are_unique_and_new',len(abc_seeds)==260 and len(set(abc_seeds))==260 and not set(abc_seeds)&{42,43,44})
        check('bench_threads_match_names',all(m['threads']==int(n.split('_')[1][1:]) and m['max_time']==2000 for n,m in seen.items() if n.startswith('bench_')))
        # batch.py status: terminada, cortada (RUNNING sin trabajo vivo), sin empezar.
        root=Path(temp)/'status';plan=plans['validate_fast_yz60']
        manifest(root/plan[0][0],state='FINISHED',final_time=30000.0,wall_seconds=3600)
        manifest(root/plan[1][0],state='STOPPED_AT_STEADY_STATE',final_time=9000.0,wall_seconds=7200,steady_state=dict(ss_time=8100.0))
        manifest(root/plan[2][0],state='RUNNING')
        rows,relaunch=status(plan,root,2)
        check('status_relaunches_only_tasks_with_missing_runs',relaunch==[1,2] and [r['state'] for r in rows][:4]==['FINISHED','STOPPED_AT_STEADY_STATE','RUNNING','MISSING'])
        a=set_aside(root/plan[2][0]);manifest(root/plan[2][0],state='TIMEOUT');b=set_aside(root/plan[2][0])
        check('set_aside_renames_without_deleting',a.name.endswith('.attempt1') and b.name.endswith('.attempt2') and (a/'run_manifest.json').is_file()
              and status(plan,root,2)[0][2]['attempts']==2)
        # summarize_profile: parser de perf report y velocidad del log.
        report=Path(temp)/'perf_report.txt';report.write_text('# Overhead  Symbol\n    40.00%  [.] PhysiCell::Cell::add_potentials(PhysiCell::Cell*)\n            |\n            ---main\n'
            '               |--30.00%--foo\n    20.00%  [.] drug_transport_model_main(double) [clone ._omp_fn.0]\n    10.00%  [.] StochasticSimulationEngine::run(NetworkState&)\n'
            '     5.00%  [.] BioFVM::diffusion_decay_solver__constant_coefficients_LOD_3D(BioFVM::Microenvironment&, double)\n     3.00%  [k] clear_page_erms\n')
        rows=parse_report(report)
        check('perf_report_parser_and_categories',[r[0] for r in rows]==[40,20,10,5,3] and [classify(s,k) for _,_,k,s in rows]==
              ['mecánica','transporte del fármaco','red booleana (MaBoSS)','difusión (BioFVM)','OpenMP y sistema'])
        # gperftools_report: perfil sintético (cabecera, dos muestras, fin y mapa de memoria) y pilas con nombres inventados.
        import struct
        prof=Path(temp)/'cpu.prof';words=[0,3,0,10000,0, 3,2,0x1010,0x2020, 1,3,0x2020,0x3030,0x1010, 0,1,0]
        prof.write_bytes(struct.pack(f'<{len(words)}Q',*words)+b'00001000-00004000 r-xp 00000000 00:00 0 /no/existe\n')
        names={0x1010:'hoja',0x2020:'medio',0x201f:'medio',0x302f:'raiz',0x100f:'hoja'}
        period,samples,maps=read_profile(prof);own,incl,total=reports(samples,lambda pc:names.get(pc,'?'))
        check('gperftools_profile_parser',period==10000 and total==4 and own=={'hoja':3,'medio':1} and incl=={'hoja':4,'medio':4,'raiz':1}
              and read_maps(maps)==[(0x1000,0x4000,0,'/no/existe')])
        log=Path(temp)/'simulation.log';log.write_text('current simulated time: 0 min (max: 300 min)\ntotal agents: 100\ntotal wall time: 0 days, 0 hours, 0 minutes, and 1e-06 seconds\n'
            'current simulated time: 100 min (max: 300 min)\ntotal agents: 120\ntotal wall time: 0 days, 0 hours, 2 minutes, and 30 seconds\n\nTotal simulation runtime: \n0 days, 0 hours, 7 minutes, and 30 seconds \n')
        check('loop_speed_uses_total_runtime_when_finished',loop_speed(log)['s_per_min']==1.5 and loop_speed(log,300)['s_per_min']==1.5 and loop_speed(log,300)['loop_seconds']==450
              and seconds('1 days, 0 hours, 0 minutes, and 0.5 seconds')==86400.5)
    # compare_fronts: puntos sobre la ley dan L = 113,6; la tolerancia de 15 µm decide.
    L,c_star,r2=fit([(C,law(C)) for C in REFERENCE_OFFCENTRE])
    check('refit_recovers_law',abs(L-113.6)<1e-9 and abs(c_star-1.546e-8)<1e-15 and r2>0.999999)
    row=lambda C,d,seed=42:dict(name=f'fast_C{C:g}_s{seed}',C=C,seed=seed,state='STOPPED_AT_STEADY_STATE',initial_front=None,prism_length=None,wall_h=1.0,ss_time=5000.0,stop_time=5900.0,reached=True,warnings=[],d_min=d)
    good=[row(C,d+delta,s) for C,d in REFERENCE_OFFCENTRE.items() for s,delta in ((42,5),(43,-3))]
    bad=good[:-2]+[row(3e-6,REFERENCE_OFFCENTRE[3e-6]+20,42),row(3e-6,REFERENCE_OFFCENTRE[3e-6]+18,43)]
    check('compare_fronts_acceptance',compare(good)[1] and not compare(bad)[1] and not compare(good[:4])[1])
    # analyze_bench: tandas con el límite de 200 CPU.
    data={(1,2):[dict(s_per_min=2.0,startup=60.0,cells=2000,minutes=2000)]*2,(8,1):[dict(s_per_min=0.5,startup=60.0,cells=2000,minutes=2000)]}
    r={(x['threads'],x['per_core']):x for x in tables(data,6000)}
    check('bench_tables_arithmetic',r[(1,2)]['at_once']==200 and r[(8,1)]['at_once']==12 and math.isclose(r[(1,2)]['full_h'],(60+12000)/3600)
          and math.isclose(r[(1,2)]['days'][1000],5*(60+12000)/86400) and math.isclose(r[(8,1)]['per_hour'],12*3600/3060))
    # analyze_bench con dos duraciones (15.000 y 30.000 min), QoS y tiempo máximo por trabajo: --time = 1,5 veces la duración en
    # horas enteras hacia arriba; con 30.000 min la combinación de 1 hilo y 2 por núcleo (16,7 h, --time 26 h) no cabe en 24 h y
    # no se recomienda.
    secs=[(m,'duración fija',tables(data,m)) for m in (15000,30000)]
    text=bench_report(secs,{'osd08':['Intel(R) Xeon(R) Gold 6230 CPU @ 2.10GHz',2]},'short',200,24)
    r30={(x['threads'],x['per_core']):x for x in secs[1][2]};part30=text.split('## 30000 min simulados')[1]
    check('bench_report_two_durations_qos_and_time','## 15000 min simulados (duración fija)' in text and '## 30000 min simulados (duración fija)' in text
          and 'Límite: 200 CPU de SLURM a la vez en la QoS short' in text and r30[(1,2)]['time_h']==26 and r30[(8,1)]['time_h']==7
          and '| 26 h | no |' in part30 and 'Recomendación para el ABC: 8 hilo(s), 1 por núcleo' in part30
          and 'Recomendación para el ABC: 1 hilo(s), 2 por núcleo' in text.split('## 30000')[0] and 'AVISO' not in text)
    # Escalado por células (--cells): 2.000 células iniciales medidas y 2.200 en producción -> s/min y arranque x 1,1; sin
    # células iniciales registradas (datos antiguos) o sin --cells, no se escala.
    scaled_data={(1,1):[dict(s_per_min=2.0,startup=60.0,cells=1800,start_cells=2000,minutes=2000)]}
    rs=tables(scaled_data,20000,cells=2200)[0];rn=tables(scaled_data,20000)[0];ro=tables(data,20000,cells=2200)[0]
    stext=bench_report([(20000,'duración fija',[rs])])
    check('bench_scales_by_initial_cells',math.isclose(rs['factor'],1.1) and math.isclose(rs['s_per_min'],2.2) and math.isclose(rs['startup'],66.0)
          and math.isclose(rs['measured_s_per_min'],2.0) and rn['factor']==1.0 and ro['factor']==1.0
          and 'Escalado a 2200 células iniciales' in stext and '| s/min medido | s/min escalado |' in stext and '| 2.00 | 2.20 |' in stext)
    # analyze_bench: nodos de las simulaciones terminadas, con aviso si hay más de uno (Garnatxa mezcla Intel y AMD).
    with tempfile.TemporaryDirectory(prefix='bench_nodos_') as temp:
        epyc='AMD EPYC 9354 32-Core Processor'
        for name,host,cpu,state in (('bench_t1_k1_1','osd12',epyc,'FINISHED'),('bench_t8_k1_1','osd12',epyc,'FINISHED'),
                                    ('bench_t2_k1_1','osd07',None,'FINISHED'),('bench_t4_k1_1','osd13','X','RUNNING'),('otra','osd09','Y','FINISHED')):
            (Path(temp)/name).mkdir();(Path(temp)/name/'batch_info.json').write_text(json.dumps(dict(host=host,cpu_model=cpu,state=state)))
        found=nodes(temp);one={'osd12':found.get('osd12')}
        check('bench_nodes_reported_and_mixed_nodes_warned',found=={'osd12':[epyc,2],'osd07':[None,1]}
              and any(l.startswith('AVISO') for l in nodes_lines(found)) and not any(l.startswith('AVISO') for l in nodes_lines(one))
              and f'osd12 ({epyc}): 2' in nodes_lines(one)[0] and nodes_lines({})==[])
    check('batch_info_records_cpu_model',isinstance(cpu_model(),str) and cpu_model()!='')
    # submit_bench.sh en seco: por defecto, las ocho combinaciones sin nodo ni dependencias; con NODE y CHAIN, todas en ese nodo
    # y cada una esperando a la anterior; la carpeta de resultados lleva el sufijo BENCH_TAG.
    plain=subprocess.run(['bash',str(HERE/'submit_bench.sh')],env=dict(os.environ,SBATCH='echo'),capture_output=True,text=True).stdout.splitlines()
    pinned=subprocess.run(['bash',str(HERE/'submit_bench.sh')],env=dict(os.environ,SBATCH='echo',NODE='cn12',CHAIN='1'),capture_output=True,text=True).stdout.splitlines()
    check('submit_bench_node_and_chain',len(plain)==8 and not any('--nodelist' in c or '--dependency' in c for c in plain)
          and len(pinned)==8 and all(c.startswith('--nodelist=cn12 ') for c in pinned) and '--dependency' not in pinned[0]
          and all('--dependency=afterany:PREV_JOBID --parsable' in c for c in pinned[1:]) and pinned[-1].endswith('bench_threads.sbatch 8 2'))
    unpinned=subprocess.run(['bash',str(HERE/'submit_bench.sh')],env=dict(os.environ,SBATCH='echo',CHAIN='1',NODE=''),capture_output=True,text=True)
    check('submit_bench_chain_requires_node',unpinned.returncode==2 and unpinned.stdout=='' and 'CHAIN=1 necesita NODE' in unpinned.stderr)
    tag=lambda env:subprocess.run(['bash','-c','echo "$RUNS_ROOT/bench_yz60${BENCH_TAG:+_$BENCH_TAG}"'],env=dict(os.environ,RUNS_ROOT='/R',**env),capture_output=True,text=True).stdout.strip()
    check('bench_results_folder_follows_tag','--root "$RUNS_ROOT/bench_yz60${BENCH_TAG:+_$BENCH_TAG}"' in (HERE/'bench_threads.sbatch').read_text()
          and tag({'BENCH_TAG':'cn12'})=='/R/bench_yz60_cn12' and tag({'BENCH_TAG':''})=='/R/bench_yz60')
    # Lanzador de la batería en seco (SBATCH=echo): referencias, validación rápida, las 8 combinaciones de rendimiento y el
    # perfilado encadenado a check_perf (perf si acaba bien, por eliminación si no).
    dry=subprocess.run(['bash',str(HERE/'submit_battery_yz60.sh')],env=dict(os.environ,SBATCH='echo',SBATCH_EXTRA='--partition=P'),capture_output=True,text=True)
    calls=[l for l in dry.stdout.splitlines() if l.startswith('--partition=P')]
    check('battery_submits_references_validation_bench_and_profile',dry.returncode==0 and len(calls)==13 and calls[0].endswith('references_yz60.sbatch '+str(HERE/'plans/ref_yz60.txt'))
          and '--array=0-2' in calls[1] and calls[1].endswith('validate_fast_yz60.txt') and sum('bench_threads.sbatch' in c for c in calls)==8
          and calls[10].endswith('--parsable '+str(HERE/'check_perf.sbatch'))
          and calls[11].endswith('--dependency=afterok:CHECK_PERF_JOBID --kill-on-invalid-dep=yes '+str(HERE/'profile_perf.sbatch'))
          and calls[12].endswith('--dependency=afternotok:CHECK_PERF_JOBID --kill-on-invalid-dep=yes '+str(HERE/'profile_elimination.sbatch')))
    # compare_fronts con referencias propias (las del dominio centrado) en lugar de los valores de referencia anteriores.
    own={C:d+4 for C,d in REFERENCE_OFFCENTRE.items()};rows_own=[row(C,d) for C,d in own.items()]
    check('compare_fronts_with_own_references',compare(rows_own,own,(113.6,1.546e-8),'propias')[1] and 'Referencia: propias' in compare(rows_own,own,(113.6,1.546e-8),'propias')[0])
    with tempfile.TemporaryDirectory(prefix='bateria_') as temp:
        r=subprocess.run([sys.executable,'-B',str(HERE/'analyze_battery.py'),'--root',temp],capture_output=True,text=True)
        check('analyze_battery_runs_without_results',r.returncode==3 and 'Sin resultados todavía (18)' in r.stdout and 'validate_fast_yz60' in r.stdout)
    # Poda del banco (batch.py, --keep-last; decidida el 7-12-2026). Carpeta falsa con todos los ficheros de una salida de 20.000 min
    # guardada cada 100 min: estados 0 a 200 con microentorno, grafos y red booleana, svg, initial_*, final_* y los metadatos.
    META=['PhysiCell_settings.xml','dictionaries.txt','cell_rules.csv','rules.txt','rules.html','detailed_rules.txt','detailed_rules.html']
    def fake_run(root,name,state='FINISHED',final=20000.01,drop=()):
        run=Path(root)/name;out=run/'output';out.mkdir(parents=True);(run/'config').mkdir()
        for f in ('config/run.xml','simulation.log','batch_info.json','slurm_job.txt'):(run/f).write_text('x')
        (run/'run_manifest.json').write_text(json.dumps(dict(state=state,final_time=final,max_time=20000.0,save_interval=100.0)))
        for i in range(201):
            for suffix in ('.xml','_cells.mat','_microenvironment0.mat','_cell_neighbor_graph.txt','_attached_cells_graph.txt','_spring_attached_cells_graph.txt','_boolean_intracellular.csv'):
                (out/f'output{i:08d}{suffix}').write_text('x')
            (out/f'snapshot{i:08d}.svg').write_text('x')
        for f in ['initial.xml','initial_cells.mat','initial_microenvironment0.mat','initial.svg','final.xml','final_cells.mat','final_microenvironment0.mat',
                  'final.svg','final_cell_neighbor_graph.txt','final_boolean_intracellular.csv','legend.svg']+META:(out/f).write_text('x')
        for f in drop:(out/f).unlink()
        return run
    listing=lambda run:sorted(p.relative_to(run).as_posix() for p in run.rglob('*') if p.is_file())
    with tempfile.TemporaryDirectory(prefix='poda_') as temp:
        run=fake_run(temp,'ok');first=prune(run,30);kept=listing(run)
        window=[f'output/output{i:08d}{s}' for i in range(171,201) for s in ('.xml','_cells.mat')]+['output/output00000200_microenvironment0.mat']
        rec=json.loads((run/'pruned.json').read_text());second=prune(run,30)
        check('prune_keeps_the_last_30_states_the_last_microenvironment_and_the_metadata',first['result']=='podada'
              and kept==sorted(window+[f'output/{f}' for f in META]+['config/run.xml','simulation.log','batch_info.json','slurm_job.txt','run_manifest.json','pruned.json'])
              and rec['window_states']==[171,200] and rec['window_times_min']==[17100.0,20000.0] and rec['deleted_files']==201*8+11-61
              and second['result']=='ya podada' and listing(run)==kept)
        cases={'failed':dict(state='FAILED'),'running':dict(state='RUNNING'),'short':dict(final=15000.0),
               'no_cells_185':dict(drop=['output00000185_cells.mat']),'no_last_micro':dict(drop=['output00000200_microenvironment0.mat']),
               'gap_185':dict(drop=['output00000185.xml'])}
        untouched=True
        for name,kw in cases.items():
            run=fake_run(temp,name,**kw);before=listing(run);r=prune(run,30)
            untouched=untouched and r['result']=='no se poda' and listing(run)==before and not (run/'pruned.json').exists()
        check('prune_deletes_nothing_if_failed_running_short_or_window_incomplete',untouched)
        # batch.py prune en seco y de verdad: sólo las líneas con --keep-last.
        root=Path(temp)/'root';fake_run(root,'a');fake_run(root,'b')
        (Path(temp)/'p.txt').write_text('a --geometry prism --keep-last 30\nb --geometry prism\n')
        dry=subprocess.run([sys.executable,'-B',str(HERE/'batch.py'),'prune',str(Path(temp)/'p.txt'),'--root',str(root),'--dry-run'],capture_output=True,text=True)
        real=subprocess.run([sys.executable,'-B',str(HERE/'batch.py'),'prune',str(Path(temp)/'p.txt'),'--root',str(root)],capture_output=True,text=True)
        check('batch_prune_only_lines_with_keep_last',dry.returncode==0 and 'a: se podaría' in dry.stdout and real.returncode==0 and 'a: podada' in real.stdout
              and (root/'a'/'pruned.json').exists() and not (root/'b'/'pruned.json').exists() and len(listing(root/'b'))==len(listing(fake_run(Path(temp)/'c','b'))))
        # --keep-last es de batch.py: se quita antes de run.py y se valida.
        (Path(temp)/'q.txt').write_text('x --geometry prism --keep-last 30 --seed 1\ny --keep-last=5 --geometry prism\nz --geometry prism\n')
        bad=[]
        for args in (['--keep-last','0'],['--keep-last','x'],['--keep-last'],['--keep-last','3','--keep-last','4']):
            try:split_batch_options(args);bad.append(False)
            except ValueError:bad.append(True)
        check('keep_last_is_stripped_before_run_py_and_validated',read_plan(Path(temp)/'q.txt')==[('x',['--geometry','prism','--seed','1']),('y',['--geometry','prism']),('z',['--geometry','prism'])]
              and [o['keep_last'] for o in read_plan_options(Path(temp)/'q.txt').values()]==[30,5,None] and all(bad))
    check('no_existing_plan_has_keep_last',all(o['keep_last'] is None for p in (HERE/'plans').glob('*.txt') for o in read_plan_options(p).values()))
    # Banco: el 5 % de θ que se guarda entero (semilla fija, no depende del orden) y réplicas que pueden cambiar entre θ.
    ids=[f'w{i:03d}' for i in range(1,81)];keep=choose_keep_all(ids)
    lines=bank_lines(ids[:3],{ids[0]:4,ids[1]:2,ids[2]:3},lambda t,r:f'{t}_r{r} --geometry prism',keep_all=[ids[1]])
    errors=[]
    for kw in (dict(replicas=0,keep_all=[]),dict(replicas=2,keep_all=['otro'])):
        try:bank_lines(ids[:2],kw['replicas'],lambda t,r:f'{t}_{r}',kw['keep_all']);errors.append(False)
        except ValueError:errors.append(True)
    check('bank_keep_all_is_5_percent_reproducible_and_replicas_can_vary',len(keep)==4 and keep==choose_keep_all(list(reversed(ids))) and len(choose_keep_all(ids[:41]))==3
          and len(lines)==9 and all(('--keep-last' not in l)==l.startswith(ids[1]) for l in lines) and split_batch_options(shlex.split(lines[0])[1:])[1]['keep_last']==30
          and [r['keep_all'] for r in with_keep_all_column([{'theta':t} for t in ids[:3]],[ids[1]])]==[0,1,0] and all(errors))
    # Réplicas del banco (decidido el 7-12-2026): con m* = 2, 500 θ elegidos con otra semilla llevan 4 réplicas; con m* = 4, todos 4.
    big=[f't{i:04d}' for i in range(1,1201)];rep2,sub=replicas_per_theta(big,2);rep4,sub4=replicas_per_theta(big,4)
    keep_big=choose_keep_all(big);cols=with_bank_columns([{'theta':t} for t in big],keep_big,rep2)
    small_error=False
    try:replicas_per_theta(big[:400],2)
    except ValueError:small_error=True
    check('bank_500_theta_with_4_replicas_if_m_star_is_2_deterministic_and_independent_of_keep_all',
          len(sub)==500 and sum(v==4 for v in rep2.values())==500 and sum(v==2 for v in rep2.values())==700 and replicas_per_theta(list(reversed(big)),2)==(rep2,sub)
          and sub4==[] and set(rep4.values())=={4} and BANK_KEEP_SEED!=BANK_M4_SEED and len(keep_big)==60 and set(keep_big)!=set(sub[:60])
          and sum(r['n_replicas'] for r in cols)==2*700+4*500 and sum(r['keep_all'] for r in cols)==60 and small_error
          and len(bank_lines(big,rep2,lambda t,r:f'{t}_r{r} --geometry prism',keep_big))==3400)
    print(json.dumps(tests,indent=2))
if __name__=='__main__':main()
