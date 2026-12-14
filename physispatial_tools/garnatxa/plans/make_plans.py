"""Writes every plan of this folder. All of them use the default prism domain, centred on the tube.

  python3 physispatial_tools/garnatxa/plans/make_plans.py [OUTPUT_DIR]   (default: this folder)"""
# Resumen en español: genera todos los planes. Usan el dominio por defecto, que desde 88294fe ya está centrado en
# el tubo, así que no hace falta ninguna opción para evitar el frente torcido. Si hay que cambiar un plan, se
# cambia aquí y se vuelve a ejecutar; test_garnatxa.py comprueba que los ficheros coinciden con lo que genera.
import math,os,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from run import DEFAULT_C_STAR,DEFAULT_FRONT_MARGIN,front_from_law
REF='--geometry prism --population BM0 --diffusion 1250 --apoptosis-rate 6e-5 --save-interval 100 --drug-time 0 --no-svg'
FAST='--initial-tissue compact --tissue-front-from-law --tissue-depth 200 --stop-at-ss --max-time 30000'
VALIDATION=[('5e-7',540),('1.2e-6',640),('3e-6',740)] # C y longitud del prisma de la configuración rápida
LAW=['1e-5','2e-5','3.5e-5'] # concentraciones altas para reajustar la ley del frente, como las de las referencias anteriores
SEEDS=(42,43,44);REF_THREADS=8
LONG=[('5e-7',5e-7),('1.2e-6',1.2e-6)];LONG_SEEDS=(42,43);LONG_THREADS=1 # experimento E1 (horquilla), ver long_fast.txt
HOT_C=('1e-6','1.2e-6','1.5e-6');HOT_PRISM=640 # prueba de arranque en caliente, ver hot_start.txt
HOT_TISSUE='physispatial_tools/garnatxa/plans/tissues/long_near_C1.2e-6_s{s}_30000.csv'
# Piloto de la ruta B con el código nuevo (pilot_route_b.txt): C* = PILOT_KAPPA·theta_d, de la ley de la configuración rápida a
# T = 20.000 min (C* = 1,45e-8 con theta_d = 1e-7). (nombre, D, theta_d o None para el de referencia, ¿colocar con kappa?)
PILOT_KAPPA=0.145
# Bloque B1 (réplicas en theta_ref, plan del TFM): 40 semillas de 101 a 140, distintas de 42, 43 y 44 (las de ref_yz60, long_fast,
# hot_start y el piloto), para que ninguna réplica repita una simulación ya hecha con la misma configuración.
B1_SEEDS=range(101,141)
B1_ABC=('--geometry prism --population BM0 --diffusion 1250 --decay 0.1 --drug-half-max 1e-7 --drug-hill 2 --apoptosis-rate 6e-5'
        ' --save-interval 100 --drug-time 0 --no-svg')
PILOT=[('ref',1250,None,False),('D115',115,None,True),('D3600',3600,None,True),('hm2.2e-6',1250,'2.2e-6',True),('hm4.5e-9',1250,'4.5e-9',True)]
# Esquina lejana del rango previsto de los parámetros (4-12-2026, tras el piloto): lambda = 140 µm, theta_d = 10^-7,5, s = s_ref =
# sqrt(1.250·0,1), así que D = lambda·s y k = s/lambda; el resto como B1 (configuración del ABC). CORNER_DEPTHS: 200 µm de tejido (la regla
# del ABC) y 260 µm (el máximo que cabe en el prisma de 1.000 µm con ese frente; plan aparte, opcional, para ver cuánto pesa la tapa).
CORNER_LAMBDA=140.0;CORNER_THETA_D=10**-7.5;S_REF=math.sqrt(1250*0.1);CORNER_DEPTHS=(200,260)
# Resto del bloque 1 (4-12-2026; se lanza a la vez que se analiza B1): theta_A y theta_B, 40 réplicas cada uno con lambda = 40 y
# 140 µm, s = s_ref y theta_d = 1e-7 (D = lambda·s, k = s/lambda), hasta 30.000 min, con la configuración del ABC de B1.
# Semillas: un bloque de cien por grupo, para que ninguna simulación del ABC comparta semilla con otra (cada una es una realización
# independiente) ni con las ya hechas: 42 a 44 (ref_yz60, long_fast, hot_start, piloto y esquina) y 101 a 140 (B1, theta_ref).
# theta_A 201 a 240, theta_B 301 a 340 y el diseño de la semana 4 (w4_lhs_design.txt) 401 a 480.
BLOCK1=(('A',40.0,range(201,241)),('B',140.0,range(301,341)))
# Ruido de log d_min frente a theta_d (9-12-2026): 30 réplicas en cada extremo de theta_d (10^-7,5 y 10^-6,5) con lambda y s de theta_ref
# (D = 1.250, k = 0,1) y C* = 0,145·theta_d, hasta 20.000 min (T). Con las 40 réplicas de theta_ref (theta_d = 1e-7) en el centro, dicen si el
# ruido de log d_min cambia con theta_d (sigma_d proporcional a lambda) o no (CV de d_min constante). Semillas 701 a 730 y 731 a 760.
THETAD=(('lo',10**-7.5,range(701,731)),('hi',10**-6.5,range(731,761)))
def abc_line(name,lam,s,thd,seed,max_time,depth=200,comp=1.0):
    """Una línea del plan con la configuración del ABC (la de B1) para lambda, s y theta_d: D = lambda·s, k = s/lambda, C* = 0,145·theta_d.
    comp: factor de compensación del sesgo de BioFVM, f(theta_ref)/f(theta); multiplica C y C* (así la ley coloca el tejido igual)."""
    abc=B1_ABC.replace('--diffusion 1250',f'--diffusion {lam*s:.7g}').replace('--decay 0.1',f'--decay {s/lam:.7g}').replace('--drug-half-max 1e-7',f'--drug-half-max {thd:.7g}')
    conc='1.2e-6' if comp==1.0 else f'{1.2e-6*comp:.7g}'
    return (f'{name}_s{seed} {abc} --concentration {conc} --seed {seed} --threads 1 --initial-tissue compact --tissue-front-from-law'
            f' --c-star {PILOT_KAPPA*thd*comp:.7g} --tissue-depth {depth} --max-time {max_time}')
# Validación de la compensación del sesgo de BioFVM (4-12-2026). BioFVM impone las condiciones de Dirichlet de la placa
# entre los barridos x, y, z del solver LOD; dentro de cada barrido la placa pierde fármaco y el campo estacionario queda multiplicado por
# un factor f(D, k) < 1 (0,9856 en theta_ref, unos 0,70 con s = s_ref·10^1,5). La compensación multiplica C y C* por f(theta_ref)/f(theta).
# f se ha calculado, en el frente de la ley, con una reproducción en Python del esquema de BioFVM sin células (punto fijo de un paso LOD);
# irá a un módulo de physispatial_tools si esta validación pasa. Dos configuraciones con s = s_ref·10^1,5 y theta_d = 1e-7, con lambda
# = 40 y 140 µm (las de theta_A y theta_B, que sólo cambian en s), semillas 42 y 43, hasta 30.000 min. (etiqueta, lambda, f(theta))
COMP_F_REF=0.985606;COMP_VALIDATION=(('l40',40.0,0.764991),('l140',140.0,0.703153))
# Ampliación de la validación (5-12-2026): la primera, con dos semillas por configuración, no pasó su criterio. Ocho semillas compensadas más
# por configuración, con la misma configuración que comp_validation.txt: 601 a 608 con lambda = 40 µm y 611 a 618 con lambda = 140 µm.
COMP_EXT_SEEDS={'l40':range(601,609),'l140':range(611,619)}
# Diseño de la semana 4 (5-12-2026): 80 theta por hipercubo latino (el de mayor distancia mínima entre W4_CANDIDATES candidatos, con
# random.Random(W4_LHS_SEED), determinista) en escala log, una réplica cada uno, hasta 20.000 min (T de la ruta B), con la configuración
# del ABC de B1 y SIN compensación. La validación de la compensación (comp_validation.txt) no pasó el criterio fijado antes de lanzar,
# así que s se limita a s_ref·10^-1,5 a s_ref, donde el sesgo de BioFVM es como mucho el de theta_ref (opción (a)): lambda de 34 a
# 140 µm, s de 0,354 a 11,18, theta_d de 1e-7·10^-0,5 a 1e-7·10^0,5. Semillas de 401 a 480 (ver BLOCK1).
W4_N=80;W4_SEEDS=range(401,401+W4_N);W4_LHS_SEED=20261204;W4_CANDIDATES=200
# Variante: 'reduced' (opción (a), s <= s_ref, sin compensación) o 'compensated' (s de s_ref·10^-1,5 a s_ref·10^1,5, con C y C*
# multiplicados por F_REF/f(theta), calculado con dirichlet_bias.py: unos 1,3 s por theta). Se cambia aquí si se acepta la compensación.
W4_VARIANT=os.environ.get('PLANS_W4_VARIANT','reduced')  # la variable de entorno sirve para generar y comprobar la otra variante
W4_S_MAX={'reduced':S_REF,'compensated':S_REF*10**1.5}
def w4_bounds(variant=W4_VARIANT):return (('lambda',34.0,140.0),('s',S_REF*10**-1.5,W4_S_MAX[variant]),('theta_d',10**-7.5,10**-6.5))
W4_BOUNDS=w4_bounds()
def w4_design(variant=W4_VARIANT):
    """Hipercubo latino de W4_N puntos en (log lambda, log s, log theta_d), maximin entre W4_CANDIDATES candidatos; cada eje tiene
    exactamente un punto en cada uno de sus W4_N tramos."""
    import random
    rng=random.Random(W4_LHS_SEED);best=None;bounds=w4_bounds(variant)
    for _ in range(W4_CANDIDATES):
        cols=[]
        for _ in bounds:
            p=list(range(W4_N));rng.shuffle(p);cols.append([(p[i]+rng.random())/W4_N for i in range(W4_N)])
        pts=list(zip(*cols));dmin=min(sum((a-b)**2 for a,b in zip(pts[i],pts[j])) for i in range(W4_N) for j in range(i))
        if best is None or dmin>best[0]:best=(dmin,pts)
    return [{n:10**(math.log10(lo)+u*(math.log10(hi)-math.log10(lo))) for (n,lo,hi),u in zip(bounds,p)} for p in best[1]]
def w4_files(variant=W4_VARIANT):
    """w4_lhs_design.txt y w4_lhs_design_thetas.csv de una variante. Con 'compensated', f(theta) y el factor salen de dirichlet_bias.py."""
    design=w4_design(variant);comp=[1.0]*len(design);fs=[None]*len(design)
    if variant=='compensated':
        from dirichlet_bias import F_REF,factor_for
        for i,t in enumerate(design):fs[i],_=factor_for(t['lambda']*t['s'],t['s']/t['lambda'],t['theta_d']);comp[i]=float(f'{F_REF/fs[i]:.7g}')
    smin,smax=(f'{v:.3g}'.replace('.',',') if v<1 else f'{v:.4g}'.replace('.',',') for v in w4_bounds(variant)[1][1:])
    header=['# Diseño de la semana 4 (5-12-2026): 80 theta por hipercubo latino (maximin) en escala log, una réplica cada uno, hasta',
        '# 20.000 min (T de la ruta B), con la configuración del ABC de B1 (C = 1,2e-6, C* = 0,145·theta_d, 200 µm de tejido)'+(' y sin compensación:' if variant=='reduced' else ','),
        (f'# lambda de 34 a 140 µm, s = sqrt(D·k) de {smin} a {smax} (opción (a): la compensación del sesgo de BioFVM no se validó), theta_d de' if variant=='reduced' else
         f'# con C y C* multiplicados por F_REF/f(theta) (compensación del sesgo de BioFVM, dirichlet_bias.py): lambda de 34 a 140 µm, s de {smin} a {smax}, theta_d de'),
        '# 3,16e-8 a 3,16e-7. Los theta (lambda, s, theta_d, D, k) están en w4_lhs_design_thetas.csv. Semillas de 401 a 480 (ver BLOCK1).']+COMMON
    lines=[abc_line(f'w4_{i:03d}',t['lambda'],t['s'],t['theta_d'],seed,20000,comp=c) for i,(t,seed,c) in enumerate(zip(design,W4_SEEDS,comp),1)]
    rows=['simulation,seed,lambda_um,s,theta_d,D_um2_per_min,k_per_min,c_star,law_front_um'+(',f,comp_factor,concentration' if variant=='compensated' else '')]
    for i,(t,seed,c,f) in enumerate(zip(design,W4_SEEDS,comp,fs),1):
        lam,sv,thd=t['lambda'],t['s'],t['theta_d']
        row=f"w4_{i:03d}_s{seed},{seed},{lam:.10g},{sv:.10g},{thd:.10g},{float(f'{lam*sv:.7g}'):.7g},{float(f'{sv/lam:.7g}'):.7g},{float(f'{PILOT_KAPPA*thd*c:.7g}'):.7g},{lam*math.log(1.2e-6/(PILOT_KAPPA*thd)):.1f}"
        rows.append(row+(f",{f:.6f},{c:.7g},{float(f'{1.2e-6*c:.7g}'):.7g}" if variant=='compensated' else ''))
    return {'w4_lhs_design.txt':'\n'.join(header+lines)+'\n','w4_lhs_design_thetas.csv':'\n'.join(rows)+'\n'}
def corner_line(depth,s):
    D=CORNER_LAMBDA*S_REF;k=S_REF/CORNER_LAMBDA
    abc=B1_ABC.replace('--diffusion 1250',f'--diffusion {D:.7g}').replace('--decay 0.1',f'--decay {k:.7g}').replace('--drug-half-max 1e-7',f'--drug-half-max {CORNER_THETA_D:.7g}')
    name='corner_l140'+('' if depth==200 else f'_dep{depth}')
    return (f'{name}_s{s} {abc} --concentration 1.2e-6 --seed {s} --threads 1 --initial-tissue compact --tissue-front-from-law'
            f' --c-star {PILOT_KAPPA*CORNER_THETA_D:.7g} --tissue-depth {depth} --max-time 30000')
def pilot_line(name,D,hm,kappa,s):
    ref=REF.replace('--diffusion 1250',f'--diffusion {D}')+(f' --drug-half-max {hm}' if hm else '')
    cstar=f' --c-star {PILOT_KAPPA*float(hm or 1e-7):.4g}' if kappa else ''
    return (f'pilot_{name}_s{s} {ref} --concentration 1.2e-6 --seed {s} --threads 1 --initial-tissue compact --tissue-front-from-law{cstar}'
            ' --tissue-depth 200 --max-time 30000')
def far_front(C):
    """Frente del lado lejano de E1: la ley de run.py más el margen por defecto (50 µm), redondeado a 0,1 µm."""
    return round(front_from_law(1250,0.1,C,DEFAULT_C_STAR,0.0)[1]+DEFAULT_FRONT_MARGIN,1)
COMMON=['# Formato: NOMBRE opciones de run.py (batch.py añade --output-root y --name). Una simulación por línea.',
        f'# Todas con la configuración de referencia y el dominio centrado en el tubo: {REF}',
        '# Generado por make_plans.py: no lo edites a mano.']
def plans():
    out={}
    out['ref_yz60.txt']=(['# Referencias con el dominio centrado (sustituyen a las anteriores, que tienen el frente torcido): prisma entero,',
        '# full-section al 75 %, 30.000 min completos (sin --stop-at-ss, para tener la serie entera y la banda de ±10 µm),',
        f'# C de validación y C altas para reajustar la ley, semillas 42, 43 y 44, {REF_THREADS} hilos. Las lanza references_yz60.sbatch.']+COMMON,
        [f'ref_yz60_C{c}_s{s} {REF} --concentration {c} --seed {s} --threads {REF_THREADS} --initial-tissue full-section --fill-fraction 0.75 --max-time 30000'
         for c in [v for v,_ in VALIDATION]+LAW for s in SEEDS])
    out['validate_fast_yz60.txt']=(['# Tarea 4.2: configuración rápida (1c + 1d + 2) con el dominio centrado, C x semillas 42 y 43, 1 hilo. Tejido',
        '# compactado con el frente 50 µm más cerca de la fuente que la ley y 200 µm de tejido detrás (prisma de 540, 640 y',
        '# 740 µm). Se para al llegar al estacionario. Se compara con las referencias de ref_yz60.txt.']+COMMON,
        [f'fast_yz60_C{c}_s{s} {REF} --concentration {c} --seed {s} --threads 1 {FAST}' for c,_ in VALIDATION for s in (42,43)])
    out['validate_solo_1c_yz60.txt']=(['# Tarea 4.2, si falla la validación: sólo el tejido compactado (1c), con el prisma entero.']+COMMON,
        [f'solo1c_yz60_C{c}_s{s} {REF} --concentration {c} --seed {s} --threads 1 --initial-tissue compact --tissue-front-from-law --stop-at-ss --max-time 30000'
         for c,_ in VALIDATION for s in (42,43)])
    out['validate_solo_1d_yz60.txt']=(['# Tarea 4.2, si falla la validación: sólo el prisma recortado (1d), con las longitudes de la configuración rápida',
        '# y un tejido como el de referencia: rejilla de 20 µm con el frente a 260 µm de la fuente, desde la tapa nueva.']+COMMON,
        [f'solo1d_yz60_C{c}_s{s} {REF} --concentration {c} --seed {s} --threads 1 --initial-tissue compact --cell-spacing 20 --tissue-front-distance 260 --prism-length {P} --stop-at-ss --max-time 30000'
         for c,P in VALIDATION for s in (42,43)])
    out['bench_yz60.txt']=(['# Tarea 4.1: rendimiento de la configuración rápida (C = 1,2e-6) con 1, 2, 4 y 8 hilos y 1 o 2 simulaciones por núcleo,',
        '# 2.000 min. bench_t<hilos>_k<simulaciones por núcleo>_<i>: las lanza submit_bench.sh con bench_threads.sbatch.']+COMMON,
        [f'bench_t{t}_k{k}_{i} {REF} --concentration 1.2e-6 --seed {41+i} --threads {t} --initial-tissue compact --tissue-front-from-law --tissue-depth 200 --stop-at-ss --max-time 2000'
         for t in (1,2,4,8) for k in (1,2) for i in range(1,k+1)])
    out['long_fast.txt']=(['# Experimento E1 (horquilla): configuración rápida SIN --stop-at-ss hasta 30.000 min, empezando desde los dos lados del',
        '# frente que da la ley de run.py (L = 111,8 µm, C* = 1,546e-8). long_near: tejido compactado con el frente 50 µm más cerca',
        '# de la fuente que la ley (las mismas opciones que validate_fast_yz60.txt salvo --stop-at-ss). long_far: frente 50 µm más',
        '# lejos que la ley (--tissue-front-distance explícito, porque --front-margin no admite valores negativos). Los dos con 200 µm',
        '# de tejido detrás. Sirve para ver si los dos lados llegan al mismo d_min, cuánto dura el modo lento y con qué regla parar.',
        f'# C = 5e-7 y 1,2e-6, semillas 42 y 43, {LONG_THREADS} hilo(s).']+COMMON,
        [f'long_{side}_C{c}_s{s} {REF} --concentration {c} --seed {s} --threads {LONG_THREADS} --initial-tissue compact '
         +('--tissue-front-from-law' if side=='near' else f'--tissue-front-distance {far_front(C)}')+' --tissue-depth 200 --max-time 30000'
         for c,C in LONG for side in ('near','far') for s in LONG_SEEDS])
    out['hot_start.txt']=(['# Prueba de arranque en caliente (3-12-2026). hot: el tejido final (células vivas a los 30.000 min) de long_near_C1.2e-6',
        '# con la misma semilla, exportado a plans/tissues/ (ruta relativa a la raíz del repositorio:',
        '# lánzalo desde ahí). cold: tejido compactado con el frente 50 µm más cerca de la fuente que la ley. Todas en el prisma de',
        '# 640 µm (el de long_near_C1.2e-6), sin --stop-at-ss, 30.000 min, 1 hilo. C = 1,2e-6 es el control (¿mueve el reinicio el',
        '# frente?); 1e-6 y 1,5e-6 mueven el frente de la ley unos 20 µm hacia la fuente y unos 25 µm hacia atrás. cold_C1.2e-6 tiene',
        '# el mismo run.xml que long_near_C1.2e-6: con el mismo ejecutable repite esa simulación estado a estado.']+COMMON,
        [f'{kind}_C{c}_s{s} {REF} --concentration {c} --seed {s} --threads 1 '
         +(f'--cells-file {HOT_TISSUE.format(s=s)}' if kind=='hot' else '--initial-tissue compact --tissue-front-from-law')+f' --prism-length {HOT_PRISM} --max-time 30000'
         for kind in ('hot','cold') for c in HOT_C for s in LONG_SEEDS])
    out['pilot_route_b.txt']=(['# Piloto de la ruta B con el código nuevo (4-12-2026): configuración rápida, C = 1,2e-6, sin --stop-at-ss, 30.000 min para',
        '# leer a 20.000 (T de la ruta B) y a 30.000 min, 1 hilo, semillas 42 y 43. pilot_ref: las mismas opciones que long_near_C1.2e-6',
        '# (C* por defecto), para comparar el código nuevo con el anterior. Extremos del prisma, con el tejido colocado con',
        f'# --c-star = {PILOT_KAPPA}·theta_d: D = 115 y 3.600 (lambda 33,9 y 189,7 µm; ley a 149,8 y 837,9 µm) y theta_d = 2,2e-6 y 4,5e-9',
        '# (ley a 148,1 y 840,4 µm). El extremo lejano no pasa de unos 840 µm porque con --tissue-depth 200 el prisma no puede pasar',
        '# de 1.000 µm.']+COMMON,
        [pilot_line(n,D,hm,k,s) for n,D,hm,k in PILOT for s in LONG_SEEDS])
    out['b1_ref_replicas.txt']=(['# Bloque B1 del plan del TFM (4-12-2026): 40 réplicas en theta_ref (D = 1.250, k = 0,1, theta_d = 1e-7, Hill 2,',
        '# apoptosis_rate 6e-5, C = 1,2e-6) con la configuración rápida exactamente como la usará el ABC: los cuatro parámetros explícitos,',
        f'# tejido compactado desde la ley con --c-star = {PILOT_KAPPA}·theta_d = {PILOT_KAPPA*1e-7:.4g} (la regla del ABC, no la C* por defecto),',
        '# 200 µm de tejido, 1 hilo, sin --stop-at-ss. Hasta 30.000 min: la ventana que acaba en 20.000 da los resúmenes del ABC y el tramo de',
        '# 20.000 a 30.000 la prueba de equivalencia del conjunto. Semillas de 101 a 140, distintas de 42, 43 y 44.']+COMMON,
        [f'b1_ref_s{s} {B1_ABC} --concentration 1.2e-6 --seed {s} --threads 1 --initial-tissue compact --tissue-front-from-law'
         f' --c-star {PILOT_KAPPA*1e-7:.4g} --tissue-depth 200 --max-time 30000' for s in B1_SEEDS])
    for depth in CORNER_DEPTHS:
        out['corner_lambda140.txt' if depth==200 else f'corner_lambda140_depth{depth}.txt']=([
            '# Esquina lejana del rango previsto de los parámetros (4-12-2026): lambda = 140 µm y theta_d = 10^-7,5 = 3,162e-8 (frente de la ley a unos 779 µm),',
            '# con s = s_ref = sqrt(1.250·0,1) = 11,18 (D = lambda·s, k = s/lambda), C = 1,2e-6 y el resto como el bloque B1 (configuración del ABC,',
            f'# --c-star = {PILOT_KAPPA}·theta_d), 1 hilo, sin --stop-at-ss, hasta 30.000 min (se lee a 20.000 y a 30.000), semillas 42 y 43.',
            ('# 200 µm de tejido detrás (la regla del ABC; prisma de 940 µm). El piloto validó lambda hasta 111,8 µm y lambda = 189,7 µm falló.'
             if depth==200 else f'# OPCIONAL: {depth} µm de tejido detrás (el máximo que cabe: prisma de 1.000 µm), para ver si alejar la tapa cambia el frente.'),
            ]+COMMON,
            [corner_line(depth,s) for s in LONG_SEEDS])
    for tag,lam,seeds in BLOCK1:
        out[f'b1_{tag}_replicas.txt']=([f'# Bloque 1, theta_{tag} (4-12-2026): 40 réplicas en lambda = {lam:g} µm con s = s_ref = sqrt(1.250·0,1) = 11,18 y theta_d = 1e-7',
            f'# (D = lambda·s = {lam*S_REF:.7g}, k = s/lambda = {S_REF/lam:.7g}), C = 1,2e-6, con la configuración del ABC de B1 (C* = {PILOT_KAPPA}·theta_d,',
            '# 200 µm de tejido, 1 hilo, sin --stop-at-ss), hasta 30.000 min: la ventana que acaba en 20.000 da los resúmenes y el tramo de 20.000',
            f'# a 30.000 la prueba de equivalencia del conjunto. Semillas de {seeds[0]} a {seeds[-1]}: ver BLOCK1 en make_plans.py.']+COMMON,
            [abc_line(f'b1_{tag}',lam,S_REF,1e-7,seed,30000) for seed in seeds])
    out['b1_thetad_replicas.txt']=(['# Ruido de log d_min frente a theta_d (9-12-2026): 30 réplicas en cada extremo de theta_d, b1_tdlo (theta_d = 10^-7,5 = 3,162e-8)',
        '# y b1_tdhi (theta_d = 10^-6,5 = 3,162e-7), con lambda = 111,8 µm y s = s_ref (D = 1.250, k = 0,1), C = 1,2e-6, C* = 0,145·theta_d y la',
        '# configuración del ABC de B1 (200 µm de tejido, 1 hilo, sin --stop-at-ss), hasta 20.000 min (T). El centro son las 40 réplicas de',
        '# theta_ref (b1_ref_replicas.txt). Semillas 701 a 730 (b1_tdlo) y 731 a 760 (b1_tdhi): ver THETAD en make_plans.py.']+COMMON,
        [abc_line(f'b1_td{tag}',math.sqrt(1250/0.1),S_REF,thd,seed,20000) for tag,thd,seeds in THETAD for seed in seeds])
    out['comp_validation.txt']=(['# Validación de la compensación del sesgo de BioFVM (4-12-2026): lambda = 40 y 140 µm con s = s_ref·10^1,5 = 353,55 y',
        '# theta_d = 1e-7, con C y C* multiplicados por f(theta_ref)/f(theta) (1,288390 y 1,401696; ver COMP_VALIDATION en make_plans.py).',
        '# El resto como theta_A y theta_B (b1_A_replicas.txt y b1_B_replicas.txt), que sólo se diferencian en s: compensada, cada pareja',
        '# debería dar el mismo frente que sus 40 réplicas; sin compensar quedaría a -10 y -47 µm. Semillas 42 y 43, hasta 30.000 min.']+COMMON,
        [abc_line(f'comp_{tag}',lam,S_REF*10**1.5,1e-7,seed,30000,comp=COMP_F_REF/f) for tag,lam,f in COMP_VALIDATION for seed in LONG_SEEDS])
    out['comp_validation_ext.txt']=(['# Ampliación de la validación de la compensación del sesgo de BioFVM (5-12-2026): las mismas configuraciones que comp_validation.txt',
        '# (lambda = 40 y 140 µm con s = s_ref·10^1,5 y theta_d = 1e-7, C y C* multiplicados por f(theta_ref)/f(theta)), con 8 semillas más por',
        '# configuración: 601 a 608 (lambda = 40 µm) y 611 a 618 (lambda = 140 µm), hasta 30.000 min. Con las dos de comp_validation.txt son 10 por',
        '# configuración, frente a las 40 réplicas de theta_A y theta_B.']+COMMON,
        [abc_line(f'comp_{tag}',lam,S_REF*10**1.5,1e-7,seed,30000,comp=COMP_F_REF/f) for tag,lam,f in COMP_VALIDATION for seed in COMP_EXT_SEEDS[tag]])
    text={name:'\n'.join(header+lines)+'\n' for name,(header,lines) in out.items()}
    text.update(w4_files())
    return text
if __name__=='__main__' and len(sys.argv)>3 and sys.argv[1]=='--w4':
    # python3 make_plans.py --w4 reduced|compensated CARPETA: sólo los dos ficheros del diseño de esa variante, en CARPETA
    for name,text in w4_files(sys.argv[2]).items():(Path(sys.argv[3])/name).write_text(text);print(Path(sys.argv[3])/name)
    sys.exit()
if __name__=='__main__':
    folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
    for name,text in plans().items():(folder/name).write_text(text);print(folder/name,text.count('\n')-text.count('\n#')-1,'líneas')
