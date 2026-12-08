"""Tools for the plan of the ABC simulation bank (week 12). The bank plan itself is not written yet: it depends on m*,
which comes out of D1. make_plans.py will use these functions when it generates it.

- choose_keep_all: the theta whose replicas keep their whole output (5 %, fixed seed: reproducible).
- bank_lines: the plan lines of the bank, with a number of replicas that may change between theta, and --keep-last 30
  (batch.py prunes to the last 30 saved states) on every line except those of the keep-all theta.
- replicas_per_theta: the number of replicas of each theta. With m* = 2, a subset of 500 theta chosen with another fixed
  seed gets 4 replicas (the m = 4 point of the sweep in m); with m* = 4 there is no subset.
- with_keep_all_column, with_bank_columns: add keep_all (1 or 0) and n_replicas to the rows of the theta CSV.
The two choices use different seeds and are independent, so a theta may be in both."""
# Resumen en español: qué guarda el banco se decidió el 7-12-2026. Cada simulación guarda la ventana de 30 estados
# que acaba en T y el microentorno del último estado (batch.py, --keep-last 30); para un 5 % de los θ, elegidos al azar
# con una semilla fija, se guarda todo en todas sus réplicas. La lista queda en el CSV de θ del banco (columna keep_all)
# y se ve en el plan (sus líneas no llevan --keep-last).
import math,random
BANK_KEEP_FRACTION=0.05   # fracción de θ que se guardan enteros
BANK_KEEP_SEED=20260118   # semilla fija de la elección (18-1-2026, comienzo de la semana 12)
BANK_KEEP_LAST=30         # estados que guarda cada simulación podada: la ventana de 30 que acaba en T
# Réplicas (decidido el 7-12-2026): si m* = 2, un subconjunto de 500 θ elegidos al azar con otra semilla fija lleva
# 4 réplicas, para el punto m = 4 del barrido en m; si m* = 4, no hay subconjunto. Las dos elecciones son independientes.
BANK_M4_SUBSET=500        # θ con 4 réplicas cuando m* = 2
BANK_M4_REPLICAS=4
BANK_M4_SEED=20260119     # semilla de esa elección, distinta de BANK_KEEP_SEED
def choose_keep_all(theta_ids,fraction=BANK_KEEP_FRACTION,seed=BANK_KEEP_SEED):
    """θ que se guardan enteros: ceil(fraction·n) de ellos, elegidos con random.Random(seed) sobre la lista ordenada,
    así que no depende del orden en que se pasen. Devuelve la lista ordenada."""
    ids=sorted(theta_ids)
    if len(set(ids))!=len(ids):raise ValueError('repeated theta ids')
    k=math.ceil(fraction*len(ids)-1e-9) if ids else 0
    return sorted(random.Random(seed).sample(ids,k))
def bank_lines(theta_ids,replicas,line_for,keep_all,keep_last=BANK_KEEP_LAST):
    """Líneas del plan del banco, θ a θ en el orden de theta_ids. replicas: un entero (las mismas para todos) o
    {θ: número de réplicas} (puede cambiar entre θ, por ejemplo 4 en un subconjunto y m* en el resto). line_for(θ, r) da la
    línea de la réplica r (0, 1, ...) sin --keep-last: nombre y opciones de run.py. Se añade --keep-last salvo a los θ de keep_all."""
    keep_all=set(keep_all);unknown=keep_all-set(theta_ids)
    if unknown:raise ValueError(f'keep_all theta not in the bank: {sorted(unknown)[:3]}')
    lines=[]
    for theta in theta_ids:
        m=replicas if isinstance(replicas,int) else replicas[theta]
        if not isinstance(m,int) or m<1:raise ValueError(f'{theta}: number of replicas must be a positive integer, not {m!r}')
        for r in range(m):
            line=line_for(theta,r)
            if '--keep-last' in line:raise ValueError(f'{theta}: line_for must not add --keep-last')
            lines.append(line if theta in keep_all else f'{line} --keep-last {keep_last}')
    return lines
def replicas_per_theta(theta_ids,m_star,subset_size=BANK_M4_SUBSET,subset_replicas=BANK_M4_REPLICAS,seed=BANK_M4_SEED):
    """({θ: número de réplicas}, θ del subconjunto ordenados). Con m* menor que subset_replicas (m* = 2), subset_size θ
    elegidos con random.Random(seed) sobre la lista ordenada llevan subset_replicas réplicas y el resto m*; con m* igual o
    mayor (m* = 4), todos llevan m* y no hay subconjunto. Determinista y sin depender del orden de theta_ids."""
    ids=sorted(theta_ids)
    if len(set(ids))!=len(ids):raise ValueError('repeated theta ids')
    if not isinstance(m_star,int) or m_star<1:raise ValueError(f'm* must be a positive integer, not {m_star!r}')
    if m_star>=subset_replicas:return {t:m_star for t in ids},[]
    if subset_size>len(ids):raise ValueError(f'subset of {subset_size} theta but the bank has only {len(ids)}')
    subset=sorted(random.Random(seed).sample(ids,subset_size));chosen=set(subset)
    return {t:(subset_replicas if t in chosen else m_star) for t in ids},subset
def with_keep_all_column(rows,keep_all,key='theta'):
    """Copia de las filas (diccionarios del CSV de θ) con keep_all = 1 o 0."""
    keep_all=set(keep_all);return [dict(row,keep_all=1 if row[key] in keep_all else 0) for row in rows]
def with_bank_columns(rows,keep_all,replicas,key='theta'):
    """Copia de las filas del CSV de θ con keep_all (1 o 0) y n_replicas (de replicas_per_theta)."""
    return [dict(row,n_replicas=replicas[row[key]]) for row in with_keep_all_column(rows,keep_all,key)]
