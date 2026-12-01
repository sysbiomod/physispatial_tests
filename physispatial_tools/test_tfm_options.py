"""Checks for the TFM options of run.py (--max-time, --drug-time, --initial-tissue, --fill-fraction,
--source-footprint, --cells-file, --apoptosis-rate, --drug-half-max, --drug-hill, --decay,
--save-interval, --no-svg, compact tissue, --tissue-front-from-law, --prism-length, --tissue-depth). No simulation."""
import csv,json,math,subprocess,sys,tempfile
from pathlib import Path
import xml.etree.ElementTree as ET
from run import ROOT,prepare,sha,effective_sources,read_voxel_tsv
PRISM=ROOT/'sample_projects_intracellular/boolean/physispatial_prism/config'
def centre(index,x_min=-600):
    """Centro en µm de un vóxel (i,j,k) en un dominio con ese x_min (y,z empiezan en -180)."""
    return (x_min+10+20*index[0],-170+20*index[1],-170+20*index[2])
def ecm_centres(path,x_min):return {centre(v,x_min) for v in read_voxel_tsv(path)}
def min_ecm_distance(cells,centres):
    """Distancia mínima de cualquier centro de célula a cualquier centro de vóxel de ECM (vecindario de ±2 vóxeles)."""
    best=math.inf
    for x,y,z,_ in cells:
        cx,cy,cz=(round((x+590)/20)*20-590,round((y+170)/20)*20-170,round((z+170)/20)*20-170)
        for dx in range(-40,41,20):
            for dy in range(-40,41,20):
                for dz in range(-40,41,20):
                    if (cx+dx,cy+dy,cz+dz) in centres:best=min(best,math.dist((x,y,z),(cx+dx,cy+dy,cz+dz)))
    return best
def text_ok(path):
    """Formato que espera custom.cpp: cabecera x<TAB>y<TAB>z, tabuladores, sin salto de línea final."""
    t=Path(path).read_text();return t.startswith('x\ty\tz\n') and not t.endswith('\n') and all(len(l.split('\t'))==3 for l in t.split('\n'))
def rows(path):
    with open(path,newline='') as f:return [tuple(float(v) for v in r[:3])+(int(r[3]),) for r in csv.reader(f) if r]
def ecm_voxels():
    lines=(PRISM/'BM0/ecm_prisma.tsv').read_text().split('\n')[1:]
    return {tuple(int(v) for v in l.split('\t')[:3]) for l in lines if l.strip()}
def voxel(x,y,z):return (round((x+590)/20),round((y+170)/20),round((z+170)/20))
def main():
    tests={}
    def check(name,result):assert result,name;tests[name]='PASS'
    # Geometry facts the presets rely on, read from the shipped inputs.
    original=rows(PRISM/'BM0/cells_prisma.csv')
    lattice={(x,y,z,0) for x in range(-470,-109,20) for y in range(-70,71,20) for z in range(-70,71,20)}
    check('original_prism_tissue_is_19x8x8_lattice',len(original)==1216 and {tuple(int(v) for v in r) for r in original}==lattice)
    ecm=ecm_voxels();src=[tuple(int(v) for v in l.split('\t')) for l in (PRISM/'BM0/prisma_wall_drug_2.tsv').read_text().split('\n') if l.strip()]
    check('ecm_tube_walls_at_j_k_4_and_15_cap_at_i_4',all((4,j,k) in ecm for j in range(4,16) for k in range(4,16))
          and all((i,4,8) in ecm and (i,15,8) in ecm and (i,8,4) in ecm and (i,8,15) in ecm for i in range(5,55)))
    check('original_sources_offset_j_k_4_13_and_99_used',{s[1] for s in src}==set(range(4,14)) and effective_sources(PRISM/'BM0/prisma_wall_drug_2.tsv')==99)
    with tempfile.TemporaryDirectory(prefix='tfm_options_') as temp:
        # Defaults: same XML changes as the original run.py.
        run=prepare('prism','BM0',None,None,0,1,temp,'default',.02);m=json.loads((run/'run_manifest.json').read_text())
        check('defaults_keep_original_xml',not any(k.endswith(('time_remove_o2[0]','filename[0]','blood_source_file[0]')) for k in m['changed_XML_elements'])
              and m['drug_activation_time']==35000 and m['initial_tissue']=='original' and m['initial_cells']==1216 and m['source_voxels']==99)
        # Full-section tissue, 75 % by default, plus the aligned source plate.
        run=prepare('prism','BM1',1000,1e-5,7,2,temp,'tfm_full',None,20000,0,'full-section',None,None,'tube')
        m=json.loads((run/'run_manifest.json').read_text());tree=ET.parse(run/'config/run.xml');cells=rows(run/m['initial_cells_csv'])
        check('full_section_xml',float(tree.findtext('overall/max_time'))==20000 and float(tree.findtext('user_parameters/time_remove_o2'))==0
              and tree.findtext('initial_conditions/cell_positions/filename')=='cells_prisma_full-section_0.75.csv'
              and tree.findtext('user_parameters/blood_source_file')=='./config/BM1/prisma_wall_drug_tube.tsv')
        check('full_section_75_percent_cells',len(cells)==3800==m['initial_cells'] and m['fill_fraction']==0.75
              and min(c[0] for c in cells)==-490 and max(c[0] for c in cells)==250
              and {c[1] for c in cells}=={c[2] for c in cells}==set(range(-70,111,20)) and all(c[3]==0 for c in cells))
        check('cells_inside_tube_not_on_ecm',not any(voxel(*c[:3]) in ecm for c in cells))
        tube=(run/'config/BM1/prisma_wall_drug_tube.tsv').read_text()
        used=[tuple(int(v) for v in l.split('\t')) for l in tube.split('\n')[1:]]
        section={voxel(0,c[1],c[2])[1:] for c in cells}
        check('tube_sources_match_cell_section',tube.startswith('x\ty\tz\n') and not tube.endswith('\n') and len(used)==len(set(used))==100
              and {u[0] for u in used}=={55} and {u[1:] for u in used}==section and m['source_voxels']==100 and m['source_footprint']=='tube')
        check('originals_untouched',sha(run/'config/BM1/cells_prisma.csv')==sha(PRISM/'BM1/cells_prisma.csv')
              and sha(run/'config/BM1/prisma_wall_drug_2.tsv')==sha(PRISM/'BM1/prisma_wall_drug_2.tsv'))
        check('generated_inputs_hashed',{m['initial_cells_csv'],'./config/BM1/prisma_wall_drug_tube.tsv'}<=set(m['input_sha256']))
        run=prepare('prism','BM0',None,None,None,1,temp,'half',None,1000,0,'full-section',None,0.5)
        m=json.loads((run/'run_manifest.json').read_text())
        check('fill_fraction_0.5_is_25_slices_front_x_minus_10',m['initial_cells']==2500 and m['source_footprint']=='original')
        own=Path(temp)/'my cells.csv';own.write_text('-470,0,0,0\n-450,0,0,0\n')
        run=prepare('prism','BM2',None,None,None,1,temp,'own_cells',None,5000,1000,'original',own)
        m=json.loads((run/'run_manifest.json').read_text())
        check('cells_file_copied',m['initial_cells']==2 and m['initial_cells_csv'].endswith('custom_my_cells.csv') and m['initial_tissue']=='custom')
        bad=Path(temp)/'bad.csv';bad.write_text('x,y,z,type\n0,0,0,0\n');outside=Path(temp)/'outside.csv';outside.write_text('900,0,0,0\n')
        invalid=[dict(smoke_minutes=.02,max_time=100),dict(max_time=0),dict(drug_time=-1),dict(initial_tissue='half-volume'),
                 dict(geometry='cylinder',initial_tissue='full-section'),dict(geometry='sphere',cells_file=own),
                 dict(initial_tissue='full-section',cells_file=own),dict(cells_file=bad),dict(cells_file=outside),
                 dict(fill_fraction=0.5),dict(initial_tissue='full-section',fill_fraction=0),dict(initial_tissue='full-section',fill_fraction=1.2),
                 dict(initial_tissue='full-section',fill_fraction=0.001),dict(geometry='cylinder',source_footprint='tube'),dict(source_footprint='shifted')]
        for i,kw in enumerate(invalid):
            geometry=kw.pop('geometry','prism')
            try:prepare(geometry,'BM0',None,None,None,1,temp,f'invalid_{i}',**kw)
            except ValueError:pass
            else:raise AssertionError(('accepted',kw))
            assert not (Path(temp)/f'invalid_{i}').exists(),('left a run folder behind',kw)
        check('invalid_tfm_options_rejected_before_creating_runs',True)
        new_options(temp,check,ecm)
    print(json.dumps(tests,indent=2))
def new_options(temp,check,ecm):
    """Opciones de la tarea 1: parámetros del modelo, tejido compactado y prisma recortado."""
    load=lambda run:(json.loads((run/'run_manifest.json').read_text()),ET.parse(run/'config/run.xml'))
    original_ecm=ecm_centres(PRISM/'BM0/ecm_prisma.tsv',-600)
    # Sin opciones nuevas: el XML solo cambia en lo mismo que antes y el manifest recoge los valores originales.
    run=prepare('prism','BM0',None,None,0,1,temp,'default_new',.02);m,tree=load(run)
    check('defaults_only_original_xml_changes',set(m['changed_XML_elements'])=={'PhysiCell_settings/parallel[0]/omp_num_threads[0]',
          'PhysiCell_settings/save[0]/folder[0]','PhysiCell_settings/overall[0]/max_time[0]'}
          and m['apoptosis_rate']==6e-6 and m['drug_half_max']==1e-7 and m['drug_hill']==2 and m['decay']==0.1 and m['save_interval']==1000
          and m['svg_enabled'] is True and m['prism_length'] is None and m['domain_x_min']==-600 and m['ecm_file']=='./config/BM0/ecm_prisma.tsv' and m['ecm_voxels']==2344
          and m['cell_spacing'] is None and m['tissue_front_distance'] is None and m['end_cap_x']==-510)
    # Parámetros del modelo (1a, 1a bis, 1b) en las tres definiciones de célula y en el manifest.
    run=prepare('prism','BM1',None,None,None,1,temp,'model',None,100,apoptosis_rate=6e-5,drug_half_max=3e-7,drug_hill=1.5,decay=0.2,save_interval=100)
    m,tree=load(run);apo=[float(e.text) for e in tree.getroot().findall('cell_definitions/cell_definition/custom_data/apoptosis_rate')]
    check('model_parameters_in_xml',apo==[6e-5]*3 and float(tree.findtext('user_parameters/drug_X_half_max'))==3e-7
          and float(tree.findtext('user_parameters/drug_X_Hill_coeff'))==1.5 and float(tree.findtext('save/full_data/interval'))==100
          and float(tree.findtext('microenvironment_setup/variable[@name="drug_A"]/physical_parameter_set/decay_rate'))==0.2)
    check('model_parameters_in_manifest',m['apoptosis_rate']==6e-5 and m['drug_half_max']==3e-7 and m['drug_hill']==1.5
          and m['decay']==0.2 and m['save_interval']==100 and len([k for k in m['changed_XML_elements'] if k.endswith('apoptosis_rate[0]')])==3)
    # Alias de Rafa: prepare(decay_rate=...) y --decay-rate, con las mismas palabras clave que su simulate.py.
    run=prepare(save_interval=100,geometry='prism',population='BM0',diffusion=1250,decay_rate=0.2,drug_half_max=2e-7,concentration=1e-6,seed=42,
                threads=1,output_root=temp,name='rafa_keywords',max_time=100,drug_time=0,initial_tissue='full-section',fill_fraction=0.75,source_footprint='tube')
    m,tree=load(run);cli=subprocess.run([sys.executable,'-B',str(Path(__file__).with_name('run.py')),'--geometry','prism','--decay-rate','0.3',
                                         '--output-root',temp,'--name','rafa_cli','--prepare-only','--smoke-minutes','0.02'],capture_output=True,text=True)
    check('decay_rate_alias_for_rafa_simulate',m['decay']==0.2 and m['drug_half_max']==2e-7 and m['save_interval']==100 and cli.returncode==0
          and json.loads((Path(temp)/'rafa_cli/run_manifest.json').read_text())['decay']==0.3)
    run=prepare('cylinder','BM0',None,None,None,1,temp,'model_cylinder',.02,apoptosis_rate=1e-5,decay=0.05)
    m,tree=load(run);check('model_parameters_other_geometries',m['apoptosis_rate']==1e-5 and m['decay']==0.05)
    # --no-svg: solo save/SVG/enable (el main.cpp del prisma no escribe SVG intermedios en ningún caso).
    run=prepare('prism','BM0',None,None,None,1,temp,'no_svg',.02,no_svg=True);m,tree=load(run)
    check('no_svg_only_disables_svg_in_xml',tree.findtext('save/SVG/enable')=='false' and m['svg_enabled'] is False
          and tree.findtext('save/SVG/interval').strip()=='2000' and set(m['changed_XML_elements'])=={'PhysiCell_settings/save[0]/SVG[0]/enable[0]',
          'PhysiCell_settings/parallel[0]/omp_num_threads[0]','PhysiCell_settings/save[0]/folder[0]','PhysiCell_settings/overall[0]/max_time[0]'})
    # Tejido compactado sin recortar: rejilla de 16 µm, frente a 490 µm de la fuente (x=20), a >=20 µm del ECM.
    run=prepare('prism','BM0',1250,1.2e-6,42,1,temp,'compact',None,100,0,'compact',None,None,'tube',tissue_front_distance=490)
    m,tree=load(run);cells=rows(run/m['initial_cells_csv'])
    xs=sorted({round(c[0]) for c in cells})
    check('compact_lattice_16um_front_490',m['initial_cells']==len(cells)==32*144 and m['cell_spacing']==16 and m['tissue_front_distance']==490
          and abs(max(c[0] for c in cells)-20)<=1 and abs(min(c[0] for c in cells)+476)<=1 and m['initial_tissue']=='compact'
          and tree.findtext('initial_conditions/cell_positions/filename')==Path(m['initial_cells_csv']).name)
    check('compact_jitter_at_most_1um',all(min(abs(c[i]-g) for g in grid)<=1+1e-9 for c in cells for i,grid in
          [(0,[20-16*s for s in range(32)]),(1,[-68+16*s for s in range(12)]),(2,[-68+16*s for s in range(12)])]) and len(xs)>32)
    check('compact_cells_20um_from_ecm_and_not_on_ecm',min_ecm_distance(cells,original_ecm)>=20-1e-9 and not any(voxel(*c[:3]) in ecm for c in cells))
    again=prepare('prism','BM0',1250,1.2e-6,42,1,temp,'compact_again',None,100,0,'compact',None,None,'tube',tissue_front_distance=490)
    other=prepare('prism','BM0',1250,1.2e-6,43,1,temp,'compact_seed43',None,100,0,'compact',None,None,'tube',tissue_front_distance=490)
    name=Path(m['initial_cells_csv']).name
    check('compact_jitter_follows_run_seed',sha(again/'config/BM0'/name)==sha(run/'config/BM0'/name)!=sha(other/'config/BM0'/name))
    run=prepare('prism','BM0',None,None,1,1,temp,'compact_14',None,100,initial_tissue='compact',cell_spacing=14.8,tissue_front_distance=490)
    m,_=load(run);check('compact_spacing_14.8_gives_about_5900_cells',m['initial_cells']==35*169)
    # Frente a partir de la ley: d = sqrt(D/k)·ln(C/C*) - margen, con D, k y C efectivos.
    run=prepare('prism','BM0',1250,1.2e-6,None,1,temp,'law',None,100,initial_tissue='compact',tissue_front_from_law=True)
    m,_=load(run);law=math.sqrt(1250/0.1)*math.log(1.2e-6/1.546e-8)
    check('front_from_law_default_c_star_and_margin',abs(m['tissue_front_distance']-(law-50))<1e-9 and m['tissue_front_law']['front_margin']==50
          and abs(m['tissue_front_law']['L']-111.80339887498948)<1e-9 and m['tissue_front_law']['c_star']==1.546e-8
          and abs(max(c[0] for c in rows(run/m['initial_cells_csv']))-(510-m['tissue_front_distance']))<=1)
    run=prepare('prism','BM0',500,1e-6,None,1,temp,'law2',None,100,initial_tissue='compact',tissue_front_from_law=True,c_star=1e-8,front_margin=0,decay=0.2)
    m,_=load(run);check('front_from_law_uses_run_decay_and_options',abs(m['tissue_front_distance']-50*math.log(100))<1e-9)
    # Prisma recortado (1d): 700 µm de interior. Tapa en x=-210 (vóxel original i=19), dominio desde x=-240 (desplazamiento 18).
    run=prepare('prism','BM2',1250,1.2e-6,42,1,temp,'cut',None,100,0,'compact',None,None,'tube',tissue_front_distance=490,prism_length=700)
    m,tree=load(run);cells=rows(run/m['initial_cells_csv']);x_min=float(tree.findtext('domain/x_min'))
    expected={c for c in original_ecm if c[0]>-210}|{(-210,y,z) for (x,y,z) in original_ecm if x==-510}
    new_ecm=run/tree.findtext('user_parameters/ecm_density_file');idx=read_voxel_tsv(new_ecm)
    check('cut_domain_and_cap',x_min==-240 and m['domain_x_min']==-240 and m['voxel_shift']==18 and m['end_cap_x']==-210 and m['prism_length']==700
          and tree.findtext('user_parameters/ecm_density_file')=='./config/BM2/ecm_prisma_P700.tsv')
    check('cut_ecm_voxels_match_original_geometry_in_micron',ecm_centres(new_ecm,x_min)==expected and len(idx)==len(set(idx))==144+44*35==m['ecm_voxels']
          and min(v[0] for v in idx)==1 and max(v[0] for v in idx)==36 and all(0<=v[0]<41 for v in idx) and text_ok(new_ecm))
    src=run/tree.findtext('user_parameters/blood_source_file');sidx=read_voxel_tsv(src)
    check('cut_tube_sources_stay_at_x_510',{centre(v,x_min) for v in sidx}=={(510,y,z) for y in range(-70,111,20) for z in range(-70,111,20)}
          and {v[0] for v in sidx}=={37} and m['source_voxels']==100 and text_ok(src))
    check('cut_cells_fit_and_avoid_ecm',min(c[0] for c in cells)>=-190-1e-9 and m['initial_cells']==len(cells)==14*144
          and min_ecm_distance(cells,expected)>=20-1e-9 and not any(voxel(*c[:3]) in ecm_centres_index(expected) for c in cells))
    check('cut_original_files_untouched',sha(run/'config/BM2/ecm_prisma.tsv')==sha(PRISM/'BM2/ecm_prisma.tsv') and './config/BM2/ecm_prisma_P700.tsv' in m['input_sha256'])
    # Fuentes originales con el prisma recortado: misma geometría en µm y el mismo vóxel saltado (99 usados).
    run=prepare('prism','BM0',None,None,None,1,temp,'cut_original_sources',None,100,0,'compact',None,None,'original',tissue_front_distance=300,prism_length=400)
    m,tree=load(run);x_min=float(tree.findtext('domain/x_min'));src=run/tree.findtext('user_parameters/blood_source_file')
    orig_lines=[l.split('\t') for l in (PRISM/'BM0/prisma_wall_drug_2.tsv').read_text().split('\n') if l.strip()]
    new_lines=[l.split('\t') for l in src.read_text().split('\n')]
    # Longitud 400: tapa en el vóxel original i=34 (x=90), desplazamiento 33, dominio desde x=60.
    check('cut_original_sources_shifted_line_by_line',x_min==-600+20*33 and m['voxel_shift']==33 and m['source_voxels']==99 and not src.read_text().endswith('\n')
          and [(-590+20*int(a[0]),a[1],a[2]) for a in orig_lines]==[(x_min+10+20*int(a[0]),a[1],a[2]) for a in new_lines])
    # Longitud 1000: misma geometría en µm que el original, solo cambia el dominio (empieza un vóxel detrás de la tapa).
    run=prepare('prism','BM0',None,None,None,1,temp,'cut_1000',None,100,0,'full-section',None,0.75,'tube',prism_length=1000)
    m,tree=load(run);x_min=float(tree.findtext('domain/x_min'))
    check('length_1000_same_geometry_smaller_domain',x_min==-540 and ecm_centres(run/tree.findtext('user_parameters/ecm_density_file'),x_min)==original_ecm
          and {centre(v,x_min) for v in read_voxel_tsv(run/tree.findtext('user_parameters/blood_source_file'))}=={(510,y,z) for y in range(-70,111,20) for z in range(-70,111,20)}
          and m['initial_cells']==3800)
    # --tissue-depth: longitud = frente + profundidad, redondeada hacia arriba a 20 µm.
    run=prepare('prism','BM0',None,None,None,1,temp,'depth',None,100,initial_tissue='compact',tissue_front_distance=455,tissue_depth=150)
    m,_=load(run);cells=rows(run/m['initial_cells_csv'])
    check('tissue_depth_sets_prism_length',m['prism_length']==620 and m['end_cap_x']==-130 and m['tissue_depth']==150
          and max(c[0] for c in cells)-min(c[0] for c in cells)>=150-16-2)
    # Dominio centrado en el tubo (--yz-margin 60): 60 µm entre las paredes de ECM y el borde por los cuatro lados de y,z.
    run=prepare('prism','BM0',1250,1.2e-6,42,1,temp,'yz60',None,100,0,'full-section',None,0.75,'tube',yz_margin=60)
    m,tree=load(run);d=[float(tree.findtext('domain/'+k)) for k in ('x_min','x_max','y_min','y_max','z_min','z_max')]
    ecm_path=run/tree.findtext('user_parameters/ecm_density_file');idx=read_voxel_tsv(ecm_path)
    phys={(d[0]+10+20*i,d[2]+10+20*j,d[4]+10+20*k) for i,j,k in idx};src=read_voxel_tsv(run/tree.findtext('user_parameters/blood_source_file'))
    walls=[p[1] for p in phys]
    check('yz_margin_60_centres_domain_on_tube',d==[-600,580,-160,200,-160,200] and m['voxel_shift_yz']==[1,1] and m['yz_margin']==60
          and min(walls)-10-d[2]==60 and d[3]-(max(walls)+10)==60 and phys==original_ecm and text_ok(ecm_path) and m['initial_cells']==3800
          and {(d[0]+10+20*i,d[2]+10+20*j,d[4]+10+20*k) for i,j,k in src}=={(510,y,z) for y in range(-70,111,20) for z in range(-70,111,20)})
    run=prepare('prism','BM0',None,None,None,1,temp,'yz60_cut',None,100,0,'compact',None,None,'original',tissue_front_distance=490,tissue_depth=200,yz_margin=60)
    m,tree=load(run);d=[float(tree.findtext('domain/'+k)) for k in ('x_min','x_max','y_min','y_max','z_min','z_max')]
    phys={(d[0]+10+20*i,d[2]+10+20*j,d[4]+10+20*k) for i,j,k in read_voxel_tsv(run/tree.findtext('user_parameters/ecm_density_file'))}
    orig_lines=[l.split('\t') for l in (PRISM/'BM0/prisma_wall_drug_2.tsv').read_text().split('\n') if l.strip()]
    new_lines=[l.split('\t') for l in (run/tree.findtext('user_parameters/blood_source_file')).read_text().split('\n')]
    check('yz_margin_with_cut_prism_and_original_sources',d==[-240,580,-160,200,-160,200] and m['prism_length']==700
          and phys=={c for c in original_ecm if c[0]>-210}|{(-210,y,z) for (x,y,z) in original_ecm if x==-510} and m['source_voxels']==99
          and [(-590+20*int(a[0]),-170+20*int(a[1]),-170+20*int(a[2])) for a in orig_lines]==[(d[0]+10+20*int(a[0]),d[2]+10+20*int(a[1]),d[4]+10+20*int(a[2])) for a in new_lines])
    own=Path(temp)/'behind_cap.csv';own.write_text('-300,0,0,0\n0,0,0,0\n')
    low=Path(temp)/'low_y.csv';low.write_text('-300,-170,0,0\n')
    invalid=[dict(decay=0.1,decay_rate=0.2),dict(apoptosis_rate=0),dict(apoptosis_rate=float('nan')),dict(drug_half_max=-1),dict(drug_hill=0),dict(decay=0),dict(save_interval=0),
             dict(initial_tissue='compact'),dict(initial_tissue='compact',tissue_front_distance=400,tissue_front_from_law=True),
             dict(initial_tissue='compact',tissue_front_distance=10),dict(initial_tissue='compact',tissue_front_distance=400,cell_spacing=8),
             dict(initial_tissue='compact',tissue_front_distance=1200),dict(cell_spacing=16),dict(tissue_front_distance=400),dict(tissue_front_from_law=True),
             dict(initial_tissue='compact',tissue_front_distance=400,c_star=1e-8),dict(initial_tissue='compact',tissue_front_from_law=True,concentration=1e-8),
             dict(initial_tissue='compact',tissue_front_from_law=True,concentration=2e-8),dict(initial_tissue='compact',tissue_front_from_law=True,concentration=1e-6,front_margin=-5),
             dict(prism_length=710),dict(prism_length=1020),dict(prism_length=20),dict(prism_length=600),
             dict(initial_tissue='full-section',prism_length=980),dict(cells_file=own,prism_length=600),
             dict(initial_tissue='compact',tissue_front_distance=400,prism_length=380),dict(initial_tissue='compact',tissue_front_distance=400,prism_length=600,tissue_depth=100),
             dict(initial_tissue='compact',tissue_front_distance=900,tissue_depth=200),dict(tissue_depth=100),dict(geometry='cylinder',prism_length=600),
             dict(geometry='cylinder',initial_tissue='compact',tissue_front_distance=400),
             dict(yz_margin=50),dict(yz_margin=-20),dict(yz_margin=220),dict(geometry='cylinder',yz_margin=60),dict(cells_file=low,yz_margin=60)]
    for i,kw in enumerate(invalid):
        geometry=kw.pop('geometry','prism');c=kw.pop('concentration',None)
        try:prepare(geometry,'BM0',None,c,None,1,temp,f'invalid_new_{i}',**kw)
        except ValueError:pass
        else:raise AssertionError(('accepted',kw))
        assert not (Path(temp)/f'invalid_new_{i}').exists(),('left a run folder behind',kw)
    check('invalid_new_options_rejected_before_creating_runs',True)
def ecm_centres_index(centres):return {voxel(*c) for c in centres}
if __name__=='__main__':main()
