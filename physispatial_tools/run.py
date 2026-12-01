"""Prepare isolated runs or execute them; never silently overwrite outputs.

TFM options: --max-time (any horizon), --drug-time (minute at which
the drug sources switch on, XML user_parameters/time_remove_o2), --initial-tissue and
--fill-fraction (prism: full cross-section block from the end cap), --source-footprint
(prism: source plate aligned with the tube interior) and --cells-file (own x,y,z,type CSV).
Model parameters for the ABC: --apoptosis-rate (all cell definitions), --drug-half-max,
--drug-hill, --decay; output: --save-interval and --no-svg (XML only, see its help). Cheaper prism runs: --initial-tissue compact
(--cell-spacing, --tissue-front-distance or --tissue-front-from-law with --c-star and
--front-margin) and a prism cut behind the tissue (--prism-length or --tissue-depth), which
moves the ECM end cap and domain/x_min and regenerates the voxel-index TSV files.
--stop-at-ss stops the run when the agreed steady-state criterion holds (steady_state.py).
Without these options the behaviour is identical to the original run.py."""
import argparse,csv,datetime,fcntl,hashlib,json,math,os,random,re,shutil,subprocess,sys,time
from pathlib import Path
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
GEOMETRIES=['prism','cylinder','sphere'];POPULATIONS=['BM0','BM1','BM2']
# Prism geometry (20 micron voxels; centres at -590+20i in x and -170+20j in y,z).
# ECM tube: end cap at x=-510, walls at y,z=-90 and y,z=130, open end at x=500.
# Interior lattice: x -490..490 (50 slices), y,z -70..110 (10x10), i.e. voxels i 5..54, j,k 5..14.
# Original inputs: cells x -470..-110, y,z -70..70 (19x8x8=1216); source plate i=55 (x=510),
# j,k 4..13 (y,z -90..90), shifted 20 micron down from the tube interior. Its reader skips the
# first line (no header in the TSV), so 99 of the 100 listed voxels are used.
PRISM_INTERIOR=dict(x=range(-490,491,20),yz=range(-70,111,20));PRISM_SOURCE_X=510
INITIAL_TISSUES=['original','full-section','compact']
# Tejido compactado (preset compact) y prisma recortado (--prism-length / --tissue-depth).
# Recordatorio: los TSV de ECM y de fuentes usan índices de vóxel, no µm. Si cambia domain/x_min
# hay que regenerarlos. Al desplazar x_min un número entero de vóxeles, los centros de vóxel no se
# mueven en µm: solo cambia el índice i (i_nuevo = i_original - desplazamiento); j y k no cambian.
PRISM_DOMAIN=dict(x_min=-600.0,dx=20.0) # dominio original del prisma, del que parten los cálculos
PRISM_ORIGINAL_LENGTH=1000 # interior original: de la cara de la tapa (x=-500) a la de la placa de fuentes (x=500)
CELL_ECM_CLEARANCE=20 # µm: ningún centro a menos de 20 µm del centro de un vóxel de ECM, como en full-section
MIN_FRONT_DISTANCE=20 # µm: el frente no pasa de x=490, la última rodaja interior de la rejilla original
COMPACT_JITTER=1.0 # µm: perturbación uniforme de cada coordenada en compact, con la semilla de la ejecución
COMPACT_SPACING=(12.0,40.0) # µm: paso de rejilla admitido en compact (diámetro de una célula: unos 16,8 µm)
VOXELS_BEHIND_CAP=1 # al recortar, el dominio empieza un vóxel por detrás de la tapa nueva
DEFAULT_C_STAR=1.546e-8;DEFAULT_FRONT_MARGIN=50.0 # ley del frente ajustada con la configuración de referencia
CELLS_FROM_CSV=['prism','cylinder'] # the sphere generates its positions from tumor_radius
SOURCE_FOOTPRINTS=['original','tube']
def prism_tissue_rows(fill_fraction):
    """Full 10x10 cross-section block starting at the end cap (x=-490), filling the nearest
    whole number of slices to fill_fraction of the 50-slice interior (0.75 -> 38 slices, front x=250)."""
    n=math.floor(fill_fraction*len(PRISM_INTERIOR['x'])+0.5)
    if n<1:raise ValueError('fill_fraction too small: no complete slice of cells')
    yz=PRISM_INTERIOR['yz'];return [(x,y,z,0) for x in PRISM_INTERIOR['x'][:n] for y in yz for z in yz]
def prism_tube_sources(domain,dx=20):
    """Voxel indices of a source plate at x=510 covering exactly the tube interior (y,z -70..110)."""
    index=lambda v,lo:int(round((v-lo)/dx-0.5))
    return [(index(PRISM_SOURCE_X,domain[0]),index(y,domain[2]),index(z,domain[4])) for y in PRISM_INTERIOR['yz'] for z in PRISM_INTERIOR['yz']]
def effective_sources(path):
    """Distinct voxels the original C++ reader actually uses: it always skips the first line."""
    return len(set(read_voxel_tsv(path)))
def read_voxel_tsv(path):
    """Índices de vóxel tal como los lee custom.cpp (read_cells_positions): siempre se salta la primera línea."""
    lines=[l for l in Path(path).read_text().split('\n')[1:] if l.strip()]
    return [tuple(int(float(v)) for v in l.split('\t')[:3]) for l in lines]
def write_voxel_tsv(path,lines):
    """Escribe líneas x<TAB>y<TAB>z sin salto de línea final: con él, el bucle do/while(!eof) de
    custom.cpp leería una línea vacía más. Quien llama decide la primera línea (el lector la salta)."""
    with Path(path).open('x',newline='') as f:f.write('\n'.join(lines))
def prism_cap_x(prism_length):
    """Centro (x) del vóxel de la tapa para una longitud interior dada: 1000 da x=-510, la tapa original."""
    return PRISM_SOURCE_X-20-prism_length
def prism_cut(domain,prism_length):
    """Tapa nueva y dominio recortado. Devuelve (x de la tapa, índice original de la tapa,
    desplazamiento en vóxeles, dominio nuevo). El dominio empieza VOXELS_BEHIND_CAP vóxeles detrás."""
    dx=PRISM_DOMAIN['dx'];cap_x=prism_cap_x(prism_length);cap_i=int(round((cap_x-domain[0])/dx-0.5))
    shift=cap_i-VOXELS_BEHIND_CAP;new=list(domain);new[0]=domain[0]+dx*shift
    return cap_x,cap_i,shift,new
def cut_prism_ecm(ecm,cap_i,shift):
    """ECM del prisma recortado, en índices del dominio nuevo: la tapa original (el plano de menor i,
    12x12 vóxeles) se mueve a cap_i y solo se conservan las paredes por delante de ella."""
    first=min(v[0] for v in ecm);assert cap_i>=first
    cap={(j,k) for i,j,k in ecm if i==first}
    voxels={v for v in ecm if v[0]>cap_i}|{(cap_i,j,k) for j,k in cap}
    return sorted((i-shift,j,k) for i,j,k in voxels)
def shift_voxel_lines(text,di,dj=0,dk=0):
    """Copia línea a línea de un TSV de vóxeles con los índices desplazados (también la primera línea, que el lector salta)."""
    out=[]
    for line in text.split('\n'):
        if not line.strip():continue
        v=line.split('\t');out.append('\t'.join([str(int(float(v[0]))-di),str(int(float(v[1]))-dj),str(int(float(v[2]))-dk)]+v[3:]))
    return out
def centre_yz(domain,ecm,margin):
    """Dominio con margin µm libres entre la cara exterior de las paredes de ECM y el borde del dominio, por los cuatro
    lados de y y z. Devuelve (dominio nuevo, desplazamiento en vóxeles en y, en z). Las paredes salen del propio ECM.
    El original deja 40 µm por +y,+z y 80 µm por -y,-z; con 60 el dominio mide lo mismo y queda centrado en el tubo."""
    dx=PRISM_DOMAIN['dx'];new=list(domain);shifts=[]
    for axis,col in ((2,1),(4,2)):
        lo=domain[axis]+dx*min(v[col] for v in ecm)-margin;hi=domain[axis]+dx*(max(v[col] for v in ecm)+1)+margin
        shifts.append(int(round((lo-domain[axis])/dx)));new[axis],new[axis+1]=lo,hi
    return new,shifts[0],shifts[1]
def front_from_law(D,k,C,c_star,margin):
    """Distancia del frente a la fuente según la ley d = sqrt(D/k)·ln(C/C*), menos un margen en µm."""
    if not C>c_star:raise ValueError(f'--tissue-front-from-law needs C > C* (C={C:g}, C*={c_star:g}): the law gives no front')
    L=math.sqrt(D/k);law=L*math.log(C/c_star);return law-margin,law,L
def compact_tissue_rows(front_distance,spacing,seed,cap_x=-510.0,jitter=COMPACT_JITTER):
    """Rejilla cúbica de paso spacing (µm) desde la tapa hasta el frente (x = 510 - front_distance).
    En y,z va centrada en la sección del tubo reducida en jitter por cada lado, de modo que tras la
    perturbación ningún centro queda a menos de CELL_ECM_CLEARANCE µm del centro de un vóxel de ECM.
    En x la última rodaja está en el frente y las demás van hacia atrás cada spacing µm hasta la tapa.
    Cada coordenada se perturba de forma uniforme en [-jitter, jitter] con la semilla de la ejecución."""
    lo,hi=PRISM_INTERIOR['yz'][0]+jitter,PRISM_INTERIOR['yz'][-1]-jitter
    n=int(math.floor((hi-lo)/spacing+1e-9))+1;start=lo+((hi-lo)-(n-1)*spacing)/2;yz=[start+spacing*j for j in range(n)]
    front=PRISM_SOURCE_X-front_distance;back=cap_x+CELL_ECM_CLEARANCE+jitter
    slices=int(math.floor((front-back)/spacing+1e-9))+1 if front>=back-1e-9 else 0
    if slices<1:raise ValueError(f'No room for compact tissue: front at x={front:g} is less than {CELL_ECM_CLEARANCE+jitter:g} micron in front of the end cap (x={cap_x:g})')
    xs=[front-spacing*s for s in reversed(range(slices))];rng=random.Random(seed)
    def r(v):return round(v+rng.uniform(-jitter,jitter),4)
    return [(r(x),r(y),r(z),0) for x in xs for y in yz for z in yz]
def read_cells_csv(path,domain):
    """Validate an x,y,z,type CSV (no header, as the original PhysiCell loader expects)."""
    rows=[]
    with open(path,newline='') as f:
        for i,row in enumerate(csv.reader(f),1):
            if not row or not ''.join(row).strip():continue
            if len(row)<4:raise ValueError(f'{path}: line {i} needs x,y,z,type')
            try:x,y,z=(float(v) for v in row[:3]);t=int(row[3])
            except ValueError:raise ValueError(f'{path}: line {i} is not numeric x,y,z,integer type (no header allowed)')
            if not all(math.isfinite(v) for v in (x,y,z)) or t<0:raise ValueError(f'{path}: line {i} has invalid values')
            for v,lo,hi,axis in zip((x,y,z),domain[0::2],domain[1::2],'xyz'):
                if not lo<=v<=hi:raise ValueError(f'{path}: line {i}, {axis}={v} outside the domain [{lo},{hi}]')
            rows.append((x,y,z,t))
    if not rows:raise ValueError(f'{path}: no cells')
    return rows
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def xml_values(tree):
    out={}
    def visit(e,key):
        out[key]=dict(text=(e.text or '').strip(),attributes=e.attrib);counter={}
        for c in e:
            n=counter.get(c.tag,0);counter[c.tag]=n+1;visit(c,key+'/'+c.tag+f'[{n}]')
    visit(tree.getroot(),tree.getroot().tag);return out
def required_inputs(tree):
    root=tree.getroot();names=[e.text.strip() for e in root.findall('.//bnd_filename')+root.findall('.//cfg_filename')]
    for key in ['blood_source_file','ecm_density_file']:
        value=root.findtext('user_parameters/'+key)
        if value:names.append(value.strip())
    for key in ['initial_conditions/cell_positions','cell_rules']:
        node=root.find(key)
        if node is not None and node.get('enabled','false').lower()=='true':names.append(str(Path(node.findtext('folder'))/node.findtext('filename')))
    return sorted(set(names))
def prepare(geometry,population,diffusion=None,concentration=None,seed=None,threads=1,output_root=None,name=None,smoke_minutes=None,
            max_time=None,drug_time=None,initial_tissue='original',cells_file=None,fill_fraction=None,source_footprint='original',*,
            apoptosis_rate=None,drug_half_max=None,drug_hill=None,decay=None,save_interval=None,
            cell_spacing=None,tissue_front_distance=None,tissue_front_from_law=False,c_star=None,front_margin=None,
            prism_length=None,tissue_depth=None,no_svg=False,stop_at_ss=False,ss_window=None,ss_sustained=None,decay_rate=None,yz_margin=None):
    if geometry not in GEOMETRIES or population not in POPULATIONS:raise ValueError('Invalid geometry/population')
    # decay_rate: alias de decay, el nombre que usan los scripts externos del ABC.
    if decay_rate is not None:
        if decay is not None and decay!=decay_rate:raise ValueError('decay and decay_rate are the same parameter; give only one')
        decay=decay_rate
    # Parar al llegar al estacionario (tarea 2): la configuración del criterio va al manifest y execute() la usa.
    stop_criterion=None
    if (ss_window is not None or ss_sustained is not None) and not stop_at_ss:raise ValueError('--ss-window and --ss-sustained only apply with --stop-at-ss')
    if stop_at_ss:
        if geometry!='prism':raise ValueError('--stop-at-ss applies only to the prism (d_min is measured from the source plate at x=510)')
        for flag,value,low in [('--ss-window',ss_window,3),('--ss-sustained',ss_sustained,1)]:
            if value is not None and (int(value)!=value or value<low):raise ValueError(f'{flag} must be an integer >={low}')
        try:import steady_state
        except ImportError as error:raise ValueError(f'--stop-at-ss needs numpy and scipy ({error})')
        stop_criterion=dict(steady_state.CRITERION)
        if ss_window is not None:stop_criterion['window']=int(ss_window)
        if ss_sustained is not None:stop_criterion['sustained']=int(ss_sustained)
    # Parámetros del modelo y del guardado (todas las geometrías): finitos y > 0.
    for flag,value in [('--apoptosis-rate',apoptosis_rate),('--drug-half-max',drug_half_max),('--drug-hill',drug_hill),
                       ('--decay',decay),('--save-interval',save_interval)]:
        if value is not None and (not math.isfinite(value) or value<=0):raise ValueError(flag+' must be finite and >0')
    # Tejido compactado: solo con --initial-tissue compact; frente fijo o calculado con la ley, no ambos.
    compact=initial_tissue=='compact'
    for flag,value in [('--cell-spacing',cell_spacing),('--tissue-front-distance',tissue_front_distance),('--tissue-depth',tissue_depth)]:
        if value is not None and not compact:raise ValueError(flag+' only applies to --initial-tissue compact')
    if tissue_front_from_law and not compact:raise ValueError('--tissue-front-from-law only applies to --initial-tissue compact')
    if (c_star is not None or front_margin is not None) and not tissue_front_from_law:raise ValueError('--c-star and --front-margin only apply with --tissue-front-from-law')
    if compact:
        if (tissue_front_distance is None)==(not tissue_front_from_law):raise ValueError('--initial-tissue compact needs exactly one of --tissue-front-distance or --tissue-front-from-law')
        cell_spacing=16.0 if cell_spacing is None else cell_spacing
        if not math.isfinite(cell_spacing) or not COMPACT_SPACING[0]<=cell_spacing<=COMPACT_SPACING[1]:raise ValueError('--cell-spacing must be between %g and %g micron'%COMPACT_SPACING)
        if tissue_front_distance is not None and (not math.isfinite(tissue_front_distance) or tissue_front_distance<MIN_FRONT_DISTANCE):raise ValueError(f'--tissue-front-distance must be finite and >={MIN_FRONT_DISTANCE} micron (front at most at x={PRISM_SOURCE_X-MIN_FRONT_DISTANCE})')
        if tissue_front_from_law:
            c_star=DEFAULT_C_STAR if c_star is None else c_star;front_margin=DEFAULT_FRONT_MARGIN if front_margin is None else front_margin
            if not math.isfinite(c_star) or c_star<=0:raise ValueError('--c-star must be finite and >0')
            if not math.isfinite(front_margin) or front_margin<0:raise ValueError('--front-margin must be finite and >=0 micron')
    # Prisma recortado: longitud interior fija o profundidad de tejido detrás del frente, no ambas.
    if prism_length is not None and tissue_depth is not None:raise ValueError('Use either --prism-length or --tissue-depth, not both')
    if prism_length is not None:
        if geometry!='prism':raise ValueError('--prism-length applies only to the prism')
        if not math.isfinite(prism_length) or abs(prism_length/20-round(prism_length/20))>1e-9 or not 40<=prism_length<=PRISM_ORIGINAL_LENGTH:
            raise ValueError(f'--prism-length must be a multiple of 20 micron between 40 and {PRISM_ORIGINAL_LENGTH}')
        prism_length=float(round(prism_length))
    if tissue_depth is not None and (not math.isfinite(tissue_depth) or tissue_depth<=0):raise ValueError('--tissue-depth must be finite and >0 micron')
    if yz_margin is not None:
        if geometry!='prism':raise ValueError('--yz-margin applies only to the prism')
        if not math.isfinite(yz_margin) or abs(yz_margin/20-round(yz_margin/20))>1e-9 or not 0<=yz_margin<=200:raise ValueError('--yz-margin must be a multiple of 20 micron between 0 and 200')
        yz_margin=float(round(yz_margin))
        if source_footprint=='original':
            # Las fuentes originales estaban centradas en el dominio original, no en el tubo: al centrar el dominio en el tubo
            # quedan descentradas y el frente se inclina al revés (unos 3,7 µm entre mitades).
            print('WARNING: --yz-margin with --source-footprint original tilts the front the other way (the original sources were centred '
                  'on the original domain, not on the tube); use --source-footprint tube',file=sys.stderr)
    if diffusion is not None and (not math.isfinite(diffusion) or diffusion<=0):raise ValueError('D must be finite and >0')
    if concentration is not None and (not math.isfinite(concentration) or concentration<0):raise ValueError('C must be finite and >=0')
    if seed is not None and not 0<=seed<2**31:raise ValueError('Seed must be0..2^31−1')
    if not 1<=threads<=1024:raise ValueError('Invalid OpenMP thread count')
    if smoke_minutes is not None and (not math.isfinite(smoke_minutes) or not 0<=smoke_minutes<=1):raise ValueError('Smoke horizon must be0..1min')
    if smoke_minutes is not None and max_time is not None:raise ValueError('Use either --smoke-minutes or --max-time, not both')
    if max_time is not None and (not math.isfinite(max_time) or max_time<=0):raise ValueError('max_time must be finite and >0 min')
    if drug_time is not None and (not math.isfinite(drug_time) or drug_time<0):raise ValueError('drug_time must be finite and >=0 min')
    if initial_tissue not in INITIAL_TISSUES:raise ValueError('initial_tissue must be one of '+', '.join(INITIAL_TISSUES))
    if initial_tissue!='original' and geometry!='prism':raise ValueError('Initial-tissue presets exist only for the prism')
    if cells_file is not None and initial_tissue!='original':raise ValueError('Use either --initial-tissue or --cells-file, not both')
    if fill_fraction is not None and initial_tissue!='full-section':raise ValueError('--fill-fraction only applies to --initial-tissue full-section')
    if initial_tissue=='full-section':
        fill_fraction=0.75 if fill_fraction is None else fill_fraction
        if not math.isfinite(fill_fraction) or not 0<fill_fraction<=1:raise ValueError('fill_fraction must be in (0,1]')
    if source_footprint not in SOURCE_FOOTPRINTS:raise ValueError('source_footprint must be one of '+', '.join(SOURCE_FOOTPRINTS))
    if source_footprint!='original' and geometry!='prism':raise ValueError('--source-footprint applies only to the prism')
    if cells_file is not None and geometry not in CELLS_FROM_CSV:raise ValueError('The sphere generates its cells from tumor_radius; --cells-file does not apply')
    project=ROOT/'sample_projects_intracellular/boolean'/('physispatial_'+geometry)
    tree=ET.parse(project/'config'/population/'PhysiCell_settings.xml');root=tree.getroot();before=xml_values(tree)
    domain=[float(root.findtext('domain/'+k)) for k in ['x_min','x_max','y_min','y_max','z_min','z_max']]
    drug='microenvironment_setup/variable[@name="drug_A"]/physical_parameter_set/'
    apoptosis_nodes=root.findall('cell_definitions/cell_definition/custom_data/apoptosis_rate')
    if apoptosis_rate is not None and len(apoptosis_nodes)!=len(root.findall('cell_definitions/cell_definition')):
        raise ValueError('--apoptosis-rate: not every cell definition has custom_data/apoptosis_rate')
    # Frente del tejido compactado según la ley, con los D, k y C efectivos de esta ejecución.
    front_law=None
    if tissue_front_from_law:
        D=diffusion if diffusion is not None else float(root.findtext(drug+'diffusion_coefficient'))
        k=decay if decay is not None else float(root.findtext(drug+'decay_rate'))
        C=concentration if concentration is not None else float(root.findtext('user_parameters/drug_conc'))
        tissue_front_distance,law,L=front_from_law(D,k,C,c_star,front_margin)
        front_law=dict(L=L,c_star=c_star,front_margin=front_margin,law_front_distance=law,D=D,decay=k,C=C)
        if tissue_front_distance<MIN_FRONT_DISTANCE:raise ValueError(f'--tissue-front-from-law gives a front {tissue_front_distance:.1f} micron from the source (law {law:.1f} minus margin {front_margin:g}); it must be >={MIN_FRONT_DISTANCE}')
    if tissue_depth is not None:
        # Longitud interior mínima, en vóxeles enteros, para que quepan tissue_depth µm de tejido detrás del frente.
        prism_length=float(20*math.ceil((tissue_front_distance+tissue_depth)/20-1e-9))
        if prism_length>PRISM_ORIGINAL_LENGTH:raise ValueError(f'--tissue-depth {tissue_depth:g} with the front {tissue_front_distance:g} micron from the source needs a prism of {prism_length:g} micron, longer than the original {PRISM_ORIGINAL_LENGTH}')
    # Prisma recortado: tapa nueva, dominio nuevo y TSV de vóxeles regenerados (todo en memoria hasta crear la carpeta).
    cap_x=prism_cap_x(PRISM_ORIGINAL_LENGTH);cut=None;full_domain=list(domain)
    if prism_length is not None or yz_margin is not None:
        # Recorte en x (--prism-length/--tissue-depth) y centrado en y,z (--yz-margin): dominio nuevo y TSV de vóxeles con
        # los índices desplazados. Los centros de vóxel no se mueven en µm porque los desplazamientos son vóxeles enteros.
        if domain[0]!=PRISM_DOMAIN['x_min'] or float(root.findtext('domain/dx'))!=PRISM_DOMAIN['dx']:raise ValueError('--prism-length/--yz-margin expect the original prism domain (x_min=-600, dx=20)')
        ecm_value=root.findtext('user_parameters/ecm_density_file').strip();ecm=read_voxel_tsv(project/ecm_value)
        shift=dj=dk=0;suffix=''
        if prism_length is not None:
            cap_x,cap_i,shift,domain=prism_cut(domain,prism_length);ecm=cut_prism_ecm(ecm,cap_i,shift);suffix+=f'_P{prism_length:g}'
        if yz_margin is not None:
            domain,dj,dk=centre_yz(domain,ecm,yz_margin);ecm=[(i,j-dj,k-dk) for i,j,k in ecm];suffix+=f'_yz{yz_margin:g}'
        n=[int(round((domain[2*a+1]-domain[2*a])/PRISM_DOMAIN['dx'])) for a in range(3)]
        ecm_rows=sorted(ecm);assert all(0<=v[a]<n[a] for v in ecm_rows for a in range(3))
        cut=dict(cap_x=cap_x,shift=shift,shift_yz=[dj,dk],ecm_name=f'{Path(ecm_value).stem}{suffix}.tsv',ecm_lines=['x\ty\tz']+['\t'.join(map(str,v)) for v in ecm_rows])
        if source_footprint=='original':
            source_value=root.findtext('user_parameters/blood_source_file').strip()
            cut.update(source_name=f'{Path(source_value).stem}{suffix}.tsv',source_lines=shift_voxel_lines((project/source_value).read_text(),shift,dj,dk))
            assert all(0<=int(l.split('\t')[a])<n[a] for l in cut['source_lines'] for a in range(3))
    cell_rows=None
    if initial_tissue=='full-section':cell_rows=prism_tissue_rows(fill_fraction);cells_name=f'cells_prisma_{initial_tissue}_{fill_fraction:g}.csv'
    if compact:
        seed_value=seed if seed is not None else int(root.findtext('user_parameters/random_seed'))
        cell_rows=compact_tissue_rows(tissue_front_distance,cell_spacing,seed_value,cap_x)
        cells_name=f'cells_prisma_compact_{cell_spacing:g}_{tissue_front_distance:.1f}.csv'
    if cells_file is not None:cell_rows=read_cells_csv(cells_file,full_domain);cells_name='custom_'+re.sub(r'[^A-Za-z0-9_.-]','_',Path(cells_file).name)
    if cut is not None:
        # El tejido inicial (cualquier preset o CSV propio) tiene que quedar delante de la cara de la tapa nueva y dentro del dominio nuevo.
        rows=cell_rows
        if rows is None:
            positions=root.find('initial_conditions/cell_positions')
            rows=read_cells_csv(project/Path(positions.findtext('folder').strip())/positions.findtext('filename').strip(),full_domain)
        face=cap_x+PRISM_DOMAIN['dx']/2;behind=[r for r in rows if r[0]<=face]
        if prism_length is not None and behind:raise ValueError(f'The initial tissue does not fit in the cut prism: {len(behind)} cells at x<={face:g} (new end cap face; '
                                   f'smallest x={min(r[0] for r in behind):g}). Use a longer --prism-length/--tissue-depth or a tissue that starts at the new cap')
        outside=[r for r in rows if not (domain[2]<=r[1]<=domain[3] and domain[4]<=r[2]<=domain[5])]
        if outside:raise ValueError(f'{len(outside)} initial cells fall outside the new domain in y,z [{domain[2]:g},{domain[3]:g}]x[{domain[4]:g},{domain[5]:g}]')
    parent=Path(output_root or ROOT/'physispatial_runs').resolve()
    if not re.fullmatch(r'[A-Za-z0-9_/.-]+',str(parent)):raise ValueError('Original C++ shell-copy requires paths without spaces/metacharacters')
    name=name or geometry+'_'+population+'_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    if not re.fullmatch(r'[A-Za-z0-9_.+-]+',name) or name in ['.','..']:raise ValueError('Invalid run name')
    parent.mkdir(parents=True,exist_ok=True);run=parent/name;run.mkdir(exist_ok=False)
    shutil.copytree(project/'config',run/'config');(run/'output').mkdir()
    if diffusion is not None:root.find('microenvironment_setup/variable[@name="drug_A"]/physical_parameter_set/diffusion_coefficient').text=format(diffusion,'.17g')
    if concentration is not None:root.find('user_parameters/drug_conc').text=format(concentration,'.17g')
    if seed is not None:root.find('user_parameters/random_seed').text=str(seed)
    root.find('parallel/omp_num_threads').text=str(threads);root.find('save/folder').text='output'
    if smoke_minutes is not None:root.find('overall/max_time').text=format(smoke_minutes,'.17g')
    if max_time is not None:root.find('overall/max_time').text=format(max_time,'.17g')
    if drug_time is not None:root.find('user_parameters/time_remove_o2').text=format(drug_time,'.17g')
    # apoptosis_rate se lee en C++ con una variable static de la primera célula que pasa: las tres definiciones deben coincidir.
    if apoptosis_rate is not None:
        for node in apoptosis_nodes:node.text=format(apoptosis_rate,'.17g')
    if drug_half_max is not None:root.find('user_parameters/drug_X_half_max').text=format(drug_half_max,'.17g')
    if drug_hill is not None:root.find('user_parameters/drug_X_Hill_coeff').text=format(drug_hill,'.17g')
    if decay is not None:root.find(drug+'decay_rate').text=format(decay,'.17g')
    if save_interval is not None:root.find('save/full_data/interval').text=format(save_interval,'.17g')
    # Solo por coherencia del XML: el main.cpp del prisma nunca entra en su bloque de SVG durante la
    # simulación (compara con next_full_save_time justo después de incrementarlo) y escribe initial.svg,
    # legend.svg y final.svg sin mirar save/SVG. Con este main.cpp, --no-svg no cambia el coste.
    if no_svg:root.find('save/SVG/enable').text='false'
    if cut is not None:
        for key,new,old in zip(['x_min','x_max','y_min','y_max','z_min','z_max'],domain,full_domain):
            if new!=old:root.find('domain/'+key).text=format(new,'.17g')
        ecm_path='./config/'+population+'/'+cut['ecm_name'];assert not (run/ecm_path).exists(),ecm_path
        write_voxel_tsv(run/ecm_path,cut['ecm_lines']);root.find('user_parameters/ecm_density_file').text=ecm_path
        if 'source_name' in cut:
            # Fuentes originales desplazadas: se conserva la primera línea, que el lector salta (99 vóxeles, como el original).
            source_path='./config/'+population+'/'+cut['source_name'];assert not (run/source_path).exists(),source_path
            write_voxel_tsv(run/source_path,cut['source_lines']);root.find('user_parameters/blood_source_file').text=source_path
    if cell_rows is not None:
        positions=root.find('initial_conditions/cell_positions')
        if positions is None or positions.get('enabled','false').lower()!='true':raise ValueError('This configuration does not load cells from CSV')
        target=run/Path(positions.findtext('folder').strip())/cells_name
        assert not target.exists(),target
        with target.open('x',newline='') as f:csv.writer(f,lineterminator='\n').writerows(cell_rows)
        positions.find('filename').text=cells_name
    if source_footprint=='tube':
        # Header line on purpose: the original reader always skips the first line. No trailing
        # newline: its while(!eof) loop would otherwise read one empty extra line.
        source_path='./config/'+population+'/prisma_wall_drug_tube.tsv';target=run/source_path
        assert not target.exists(),target
        with target.open('x',newline='') as f:f.write('\n'.join(['x\ty\tz']+['\t'.join(map(str,v)) for v in prism_tube_sources(domain)]))
        root.find('user_parameters/blood_source_file').text=source_path
    after=xml_values(tree);changed={k:dict(before=before[k],after=after[k]) for k in before if before[k]!=after[k]}
    allowed={'PhysiCell_settings/microenvironment_setup[0]/variable[1]/physical_parameter_set[0]/diffusion_coefficient[0]',
      'PhysiCell_settings/user_parameters[0]/drug_conc[0]','PhysiCell_settings/user_parameters[0]/random_seed[0]',
      'PhysiCell_settings/parallel[0]/omp_num_threads[0]','PhysiCell_settings/save[0]/folder[0]','PhysiCell_settings/overall[0]/max_time[0]',
      'PhysiCell_settings/user_parameters[0]/time_remove_o2[0]','PhysiCell_settings/initial_conditions[0]/cell_positions[0]/filename[0]',
      'PhysiCell_settings/user_parameters[0]/blood_source_file[0]',
      'PhysiCell_settings/user_parameters[0]/drug_X_half_max[0]','PhysiCell_settings/user_parameters[0]/drug_X_Hill_coeff[0]',
      'PhysiCell_settings/microenvironment_setup[0]/variable[1]/physical_parameter_set[0]/decay_rate[0]',
      'PhysiCell_settings/save[0]/full_data[0]/interval[0]','PhysiCell_settings/domain[0]/x_min[0]',
      'PhysiCell_settings/domain[0]/y_min[0]','PhysiCell_settings/domain[0]/y_max[0]','PhysiCell_settings/domain[0]/z_min[0]','PhysiCell_settings/domain[0]/z_max[0]',
      'PhysiCell_settings/user_parameters[0]/ecm_density_file[0]','PhysiCell_settings/save[0]/SVG[0]/enable[0]'}
    allowed|={f'PhysiCell_settings/cell_definitions[0]/cell_definition[{i}]/custom_data[0]/apoptosis_rate[0]' for i in range(len(apoptosis_nodes))}
    assert not set(changed)-allowed,changed
    config=run/'config/run.xml';tree.write(config,encoding='utf-8',xml_declaration=True)
    files={}
    for name in required_inputs(tree):
        p=Path(name);assert not p.is_absolute() and '..' not in p.parts
        files[name]=sha(run/p)
    horizon=float(root.findtext('overall/max_time'));activation=float(root.findtext('user_parameters/time_remove_o2'))
    if activation>=horizon and smoke_minutes is None:print(f'WARNING: drug activation at {activation:g} min is not before max_time {horizon:g} min; the drug never switches on',file=sys.stderr)
    interval=float(root.findtext('save/full_data/interval'))
    if stop_criterion is not None and interval!=100:
        print(f'WARNING: --stop-at-ss uses a window of {stop_criterion["window"]} saved states; the agreed criterion assumes a save every 100 min '
              f'({stop_criterion["window"]*100-100:g} min), this run saves every {interval:g} min',file=sys.stderr)
    positions=root.find('initial_conditions/cell_positions');cells_csv=None;n_cells=None
    if geometry in CELLS_FROM_CSV and positions is not None and positions.get('enabled','false').lower()=='true':
        cells_csv=str(Path(positions.findtext('folder').strip())/positions.findtext('filename').strip())
        try:n_cells=len(read_cells_csv(run/cells_csv,domain))
        except ValueError:n_cells=None # bookkeeping only; original inputs are used unchanged
    manifest=dict(geometry=geometry,population=population,source_profile='original_D500',state='PREPARED',
      diffusion=float(root.findtext('microenvironment_setup/variable[@name="drug_A"]/physical_parameter_set/diffusion_coefficient')),
      concentration=float(root.findtext('user_parameters/drug_conc')),seed=int(root.findtext('user_parameters/random_seed')),
      threads=threads,max_time=horizon,smoke=smoke_minutes is not None,drug_activation_time=activation,
      initial_tissue='custom' if cells_file is not None else initial_tissue,fill_fraction=fill_fraction,
      source_footprint=source_footprint,source_file=root.findtext('user_parameters/blood_source_file','').strip() or None,
      source_voxels=effective_sources(run/root.findtext('user_parameters/blood_source_file').strip()) if geometry=='prism' else None,
      cells_file_source=str(Path(cells_file).resolve()) if cells_file is not None else None,
      initial_cells_csv=cells_csv,initial_cells=n_cells,
      apoptosis_rate=(lambda v:v[0] if len(v)==1 else v)(sorted({float(n.text) for n in apoptosis_nodes})),
      drug_half_max=float(root.findtext('user_parameters/drug_X_half_max')),drug_hill=float(root.findtext('user_parameters/drug_X_Hill_coeff')),
      decay=float(root.findtext(drug+'decay_rate')),save_interval=float(root.findtext('save/full_data/interval')),
      svg_enabled=root.findtext('save/SVG/enable','').strip().lower()=='true',stop_at_ss=stop_criterion,
      cell_spacing=cell_spacing if compact else None,jitter=COMPACT_JITTER if compact else None,
      tissue_front_distance=tissue_front_distance if compact else None,tissue_front_law=front_law,
      prism_length=prism_length,tissue_depth=tissue_depth,domain_x_min=domain[0],yz_margin=yz_margin,domain=domain if geometry=='prism' else None,
      voxel_shift_yz=cut['shift_yz'] if cut is not None else None,
      voxel_shift=cut['shift'] if cut is not None else None,end_cap_x=cap_x if geometry=='prism' else None,
      ecm_file=root.findtext('user_parameters/ecm_density_file','').strip() or None,
      ecm_voxels=effective_sources(run/root.findtext('user_parameters/ecm_density_file').strip()) if geometry=='prism' else None,
      concentration_units='original numeric convention; unresolved unit labels; no conversion',
      diffusion_units='micron^2/min',changed_XML_elements=changed,input_sha256=files,run_xml_sha256=sha(config))
    (run/'run_manifest.json').write_text(json.dumps(manifest,indent=2));return run
def build(geometry,population,jobs=2):
    if not 1<=jobs<=16:raise ValueError('jobs must be1..16')
    work=ROOT/'physispatial_work';work.mkdir(exist_ok=True)
    with (work/'build.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        project=ROOT/'sample_projects_intracellular/boolean'/('physispatial_'+geometry)
        h=hashlib.sha256()
        for folder in [project,ROOT/'core',ROOT/'BioFVM',ROOT/'modules',ROOT/'addons/PhysiBoSS/src']:
            for f in sorted(folder.rglob('*')):
                if f.is_file():h.update(str(f.relative_to(ROOT)).encode());h.update(f.read_bytes())
        compiler=os.environ.get('PHYSICELL_CPP','g++');version=subprocess.check_output([compiler,'--version'],text=True).splitlines()[0]
        h.update(version.encode());h.update((ROOT/'physispatial_tools/projects.mk').read_bytes())
        tag=h.hexdigest();cache=work/'executables'/(geometry+'_'+population+'_'+tag[:16]);cache.mkdir(parents=True,exist_ok=True)
        executable=cache/('physispatial_'+geometry);record=cache/'build_manifest.json'
        if record.exists() and executable.is_file() and json.loads(record.read_text())['executable_sha256']==sha(executable):return executable
        # The normal sample loading/build path, serialized across array tasks.
        with (cache/'build.log').open('a') as log:
            subprocess.run(['make','physispatial-'+geometry,'POPULATION='+population],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
            subprocess.run(['make','-j'+str(jobs),'ARCH=x86-64','CC='+compiler],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
        shutil.copy2(ROOT/('physispatial_'+geometry),executable)
        record.write_text(json.dumps(dict(geometry=geometry,population=population,source_fingerprint=tag,
           compiler=version,architecture='x86-64',MAXNODES=256,executable_sha256=sha(executable)),indent=2))
        return executable
def run_until_steady_state(command,run,env,log,timeout,cap,monitor,poll_seconds):
    """Lanza la simulación y, cada poll_seconds, evalúa los estados nuevos. Cuando el criterio se cumple
    durante las ventanas seguidas que pide el manifest, termina el proceso (SIGTERM). Sólo se para justo
    después de leer un estado completo; los estados anteriores quedan intactos. Devuelve (código, parada)."""
    proc=subprocess.Popen(command,cwd=run,env=env,stdout=log,stderr=subprocess.STDOUT,preexec_fn=cap);started=time.monotonic();stopped=False
    try:
        while True:
            try:proc.wait(timeout=poll_seconds)
            except subprocess.TimeoutExpired:pass
            running=proc.poll() is None
            if monitor.poll() and running:stopped=True;break
            if not running:break
            if timeout is not None and time.monotonic()-started>timeout:raise subprocess.TimeoutExpired(command,timeout)
    finally:
        if proc.poll() is None:
            proc.terminate()
            try:proc.wait(timeout=60)
            except subprocess.TimeoutExpired:proc.kill();proc.wait()
    return proc.returncode,stopped
def write_steady_state(run,m,monitor):
    """Resumen del estacionario en el manifest, en steady_state.json y en steady_state.csv (columnas del análisis de referencia)."""
    import steady_state
    summary=monitor.summary();m['steady_state']=summary
    # El monitor mira cada pocos segundos: con guardados muy seguidos puede haber estados posteriores al de la parada.
    summary['states_on_disk']=len(steady_state.output_states(run/'output'))
    for w in summary['warnings']:print('WARNING: '+w,file=sys.stderr)
    (run/'steady_state.json').write_text(json.dumps(summary,indent=2))
    if monitor.states:
        last=monitor.evaluations[-1] if monitor.evaluations else None
        row=steady_state.summary_row(run.name,m['concentration'],m['seed'],monitor.states,monitor,monitor.streak_start if last and last['ss'] else None,monitor.cfg)
        with (run/'steady_state.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=steady_state.SUMMARY_COLUMNS,lineterminator='\n');writer.writeheader()
            writer.writerow({k:('' if row.get(k) is None else row.get(k)) for k in steady_state.SUMMARY_COLUMNS})
        # Resumen para el ABC: células vivas por columna de x en la última ventana (el perfil normalizado queda para el criterio).
        row=steady_state.counts_row(run.name,m['concentration'],m['seed'],monitor.states,monitor,monitor.cfg)
        with (run/'steady_state_counts.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=steady_state.COUNT_COLUMNS,lineterminator='\n');writer.writeheader()
            writer.writerow({k:('' if row.get(k) is None else row.get(k)) for k in steady_state.COUNT_COLUMNS})
def execute(run,jobs=2,timeout=None,memory_gb=None,poll_seconds=5.0):
    run=Path(run).resolve();manifest_path=run/'run_manifest.json';m=json.loads(manifest_path.read_text())
    if m['state']!='PREPARED' or any((run/'output').iterdir()):raise ValueError('Refusing an already-started or nonempty run')
    assert sha(run/'config/run.xml')==m['run_xml_sha256']
    for name,digest in m['input_sha256'].items():assert sha(run/name)==digest
    executable=build(m['geometry'],m['population'],jobs)
    claim=run/'execution.claim'
    with claim.open('x') as f:f.write('This run cannot be automatically restarted.\n')
    m.update(state='RUNNING',executable_sha256=sha(executable));manifest_path.write_text(json.dumps(m,indent=2))
    env=dict(os.environ,OMP_NUM_THREADS=str(m['threads']));started=time.monotonic();cap=None
    if memory_gb is not None:
        if not math.isfinite(memory_gb) or memory_gb<=0:raise ValueError('Invalid memory cap')
        import resource
        def cap():resource.setrlimit(resource.RLIMIT_AS,(int(memory_gb*1024**3),int(memory_gb*1024**3)))
    monitor=None;stopped=False
    if m.get('stop_at_ss') is not None:
        import steady_state
        monitor=steady_state.Monitor(run/'output',m['stop_at_ss'],m['drug_activation_time'])
    try:
        with (run/'simulation.log').open('x') as log:
            command=[str(executable),'config/run.xml']
            if monitor is None:returncode=subprocess.run(command,cwd=run,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=timeout,preexec_fn=cap).returncode
            else:returncode,stopped=run_until_steady_state(command,run,env,log,timeout,cap,monitor,poll_seconds)
        m.update(returncode=returncode,state='FINISHED' if returncode==0 else 'FAILED')
        if stopped:m.update(state='STOPPED_AT_STEADY_STATE',final_time=monitor.states[-1]['time'])
        elif returncode==0:
            try:
                actual=float(ET.parse(run/'output/final.xml').findtext('.//current_time'));m['final_time']=actual
                if actual<m['max_time']-1e-8:m['state']='INCOMPLETE'
            except (OSError,ET.ParseError,ValueError):m['state']='INCOMPLETE'
    except subprocess.TimeoutExpired:m.update(state='TIMEOUT',returncode=None)
    if monitor is not None:write_steady_state(run,m,monitor)
    m['wall_seconds']=time.monotonic()-started;manifest_path.write_text(json.dumps(m,indent=2))
    if m['state'] not in ('FINISHED','STOPPED_AT_STEADY_STATE'):raise RuntimeError('Not completed: '+str(run))
    return run
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter);p.add_argument('--geometry',choices=GEOMETRIES,required=True)
    p.add_argument('--population',choices=POPULATIONS,default='BM0');p.add_argument('--diffusion',type=float);p.add_argument('--concentration',type=float)
    p.add_argument('--seed',type=int);p.add_argument('--threads',type=int,default=1);p.add_argument('--output-root');p.add_argument('--name')
    p.add_argument('--prepare-only',action='store_true');p.add_argument('--smoke-minutes',type=float,help='short test horizon, 0..1 min')
    p.add_argument('--timeout',type=float);p.add_argument('--memory-gb',type=float);p.add_argument('--jobs',type=int,default=2)
    t=p.add_argument_group('TFM options')
    t.add_argument('--max-time',type=float,help='simulated horizon in min (overall/max_time); default: original 300000')
    t.add_argument('--drug-time',type=float,help='minute at which drug sources switch on (user_parameters/time_remove_o2); 0 = from the start; default: original (35000 prism, 30000 cylinder/sphere)')
    t.add_argument('--initial-tissue',choices=INITIAL_TISSUES,default='original',help='prism only: original (1216 cells, x -470..-110, y,z -70..70), full-section (10x10 section y,z -70..110, from the end cap at x=-490; length set by --fill-fraction) or compact (cubic lattice of --cell-spacing from the end cap to the front, >=20 micron from ECM voxels, +-1 micron seeded jitter)')
    t.add_argument('--fill-fraction',type=float,help='with full-section: fraction of the tube interior filled, rounded to whole 20 micron slices; default 0.75 (38 slices, 3800 cells, front at x=250)')
    t.add_argument('--source-footprint',choices=SOURCE_FOOTPRINTS,default='original',help='prism only: original (y,z -90..90, 99 voxels used) or tube (y,z -70..110, all 100 voxels used, matching the tube interior)')
    t.add_argument('--cells-file',help='prism/cylinder: own CSV with x,y,z,type per line (micron, no header); copied into the run')
    m=p.add_argument_group('Model parameters (ABC) and output')
    m.add_argument('--apoptosis-rate',type=float,help='custom_data/apoptosis_rate in every cell definition (1/min); original 6e-6')
    m.add_argument('--drug-half-max',type=float,help='user_parameters/drug_X_half_max; original 1e-7')
    m.add_argument('--drug-hill',type=float,help='user_parameters/drug_X_Hill_coeff; original 2')
    m.add_argument('--decay','--decay-rate',dest='decay',type=float,help='decay_rate of drug_A (1/min); original 0.1. --decay-rate is an alias')
    m.add_argument('--save-interval',type=float,help='save/full_data/interval (min) between output*.xml/.mat states; original 1000')
    m.add_argument('--no-svg',action='store_true',help='save/SVG/enable=false, for a consistent XML only: the prism main.cpp never writes '
                   'snapshot SVGs during the run and always writes initial.svg, legend.svg and final.svg, so this does not change the cost')
    s=p.add_argument_group('Stop at steady state (prism; needs numpy and scipy)')
    s.add_argument('--stop-at-ss',action='store_true',help='evaluate the steady-state criterion (physispatial_tools/steady_state.py) on every new saved state and '
                   'stop the run once it holds for --ss-sustained consecutive windows; state STOPPED_AT_STEADY_STATE, summary in steady_state.json/.csv')
    s.add_argument('--ss-window',type=int,help='saved states per window; default 30 (2900 min with --save-interval 100)')
    s.add_argument('--ss-sustained',type=int,help='consecutive windows that must meet the criterion before stopping; default 10')
    c=p.add_argument_group('Cheaper prism runs: compact initial tissue and cut prism')
    c.add_argument('--cell-spacing',type=float,help='with compact: distance between neighbouring cell centres in micron (12..40); default 16')
    c.add_argument('--tissue-front-distance',type=float,help='with compact: distance in micron from the source plate (x=510) to the tissue front (>=20)')
    c.add_argument('--tissue-front-from-law',action='store_true',help='with compact: front distance d = sqrt(D/k)*ln(C/C*) - margin, with the D, k and C of this run')
    c.add_argument('--c-star',type=float,help=f'with --tissue-front-from-law: C* of the law; default {DEFAULT_C_STAR:g} (reference configuration only)')
    c.add_argument('--front-margin',type=float,help=f'with --tissue-front-from-law: micron subtracted from the law (front closer to the source); default {DEFAULT_FRONT_MARGIN:g}')
    c.add_argument('--prism-length',type=float,help='prism only: interior length in micron from the end cap to the source plate (multiple of 20, 40..1000; original 1000). '
                   'Moves the ECM end cap, starts the domain one voxel behind it and regenerates the voxel-index ECM and source files')
    c.add_argument('--yz-margin',type=float,help='prism only: micron of free space between the tube walls (ECM) and the domain border on the four y,z sides '
                   '(multiple of 20). The original domain leaves 40 micron on +y,+z and 80 on -y,-z, which tilts the drug field and the front; '
                   '60 centres the domain on the tube with the same size. Regenerates the voxel-index ECM and source files')
    c.add_argument('--tissue-depth',type=float,help='with compact: micron of tissue behind the initial front; sets --prism-length to the front distance plus this depth, rounded up to 20 micron')
    a=p.parse_args()
    try:
        run=prepare(a.geometry,a.population,a.diffusion,a.concentration,a.seed,a.threads,a.output_root,a.name,a.smoke_minutes,
                    a.max_time,a.drug_time,a.initial_tissue,a.cells_file,a.fill_fraction,a.source_footprint,
                    apoptosis_rate=a.apoptosis_rate,drug_half_max=a.drug_half_max,drug_hill=a.drug_hill,decay=a.decay,
                    save_interval=a.save_interval,cell_spacing=a.cell_spacing,tissue_front_distance=a.tissue_front_distance,
                    tissue_front_from_law=a.tissue_front_from_law,c_star=a.c_star,front_margin=a.front_margin,
                    prism_length=a.prism_length,tissue_depth=a.tissue_depth,no_svg=a.no_svg,
                    stop_at_ss=a.stop_at_ss,ss_window=a.ss_window,ss_sustained=a.ss_sustained,yz_margin=a.yz_margin)
        print(run,flush=True)
        if not a.prepare_only:execute(run,a.jobs,a.timeout,a.memory_gb)
    except (ValueError,AssertionError,RuntimeError,OSError,subprocess.CalledProcessError) as error:p.exit(1,str(error)+'\n')
if __name__=='__main__':main()
