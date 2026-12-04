"""Reads a gperftools CPU profile (CPUPROFILE) and writes perf-style reports for summarize_profile.py.

  gperftools_report.py RUN_DIR [--profile FILE]
      writes RUN_DIR/perf_report.txt (self time of each function, like perf report --no-children --sort symbol)
      and RUN_DIR/perf_report_children.txt (inclusive time, like perf report --children). Without --profile it reads
      the largest cpu.prof* file: PhysiCell runs helper commands with system(), and those child processes inherit
      LD_PRELOAD and write their own small profiles (cpu.prof_<pid>).

Standard library plus nm (binutils). The profile has the samples (count and call stack) and a copy of /proc/self/maps;
addresses are mapped to files with it and to functions with the symbol table of each file (nm). No pprof needed."""
# Resumen en español: perfilado con gperftools cuando no hay perf. libprofiler.so se carga con LD_PRELOAD al lanzar
# el ejecutable, sin recompilar, y guarda muestras de la pila cada 10 ms de CPU. Este script las convierte en el mismo
# formato que perf report, así que summarize_profile.py las agrupa por categorías igual que con perf.
import argparse,bisect,re,struct,subprocess,sys
from pathlib import Path
from collections import Counter
WORD=8
def read_profile(path):
    """(periodo en µs, [(muestras, [pc, ...])], texto de /proc/self/maps) de un perfil de CPU de gperftools (64 bits)."""
    data=Path(path).read_bytes()
    words=lambda off,n:struct.unpack_from(f'<{n}Q',data,off)
    h0,h1,version,period,_=words(0,5)
    if (h0,h1,version)!=(0,3,0):raise ValueError(f'{path}: no es un perfil de CPU de gperftools de 64 bits')
    off=5*WORD;samples=[]
    while off+3*WORD<=len(data):
        count,depth=words(off,2);off+=2*WORD
        pcs=list(words(off,depth));off+=depth*WORD
        if count==0 and depth==1 and pcs==[0]:break
        samples.append((count,pcs))
    return period,samples,data[off:].decode(errors='replace')
def read_maps(text):
    """[(inicio, fin, desplazamiento en el fichero, ruta)] de las líneas de /proc/self/maps ejecutables."""
    out=[]
    for line in text.splitlines():
        m=re.match(r'([0-9a-f]+)-([0-9a-f]+) (\S+) ([0-9a-f]+) \S+ \d+\s*(.*)$',line)
        if m and 'x' in m.group(3):out.append((int(m.group(1),16),int(m.group(2),16),int(m.group(4),16),m.group(5).strip()))
    return sorted(out)
def load_segments(path):
    """[(desplazamiento, dirección virtual, tamaño)] de los segmentos PT_LOAD de un ELF de 64 bits."""
    with open(path,'rb') as f:head=f.read(64);f.seek(struct.unpack_from('<Q',head,0x20)[0]);size,num=struct.unpack_from('<HH',head,0x36);ph=f.read(size*num)
    segs=[]
    for k in range(num):
        p_type,_,p_offset,p_vaddr,_,p_filesz=struct.unpack_from('<IIQQQQ',ph,k*size)
        if p_type==1:segs.append((p_offset,p_vaddr,p_filesz))
    return segs
def load_symbols(path):
    """Símbolos de código ordenados por dirección: [(dirección, tamaño o None, nombre)]. Usa la tabla de símbolos y,
    si el fichero no la tiene (bibliotecas del sistema), la dinámica."""
    for extra in ([],['-D']):
        r=subprocess.run(['nm','-C','--defined-only','-S',*extra,path],capture_output=True,text=True)
        syms=[]
        for line in r.stdout.splitlines():
            m=re.match(r'([0-9a-f]+)(?: ([0-9a-f]+))? ([tTwWiI]) (.+)$',line)
            if m:syms.append((int(m.group(1),16),int(m.group(2),16) if m.group(2) else None,m.group(4)))
        if syms:return sorted(syms)
    return []
class Symbolizer:
    def __init__(self,maps):
        self.maps=maps;self.starts=[m[0] for m in maps];self.cache={};self.files={}
    def file(self,path):
        if path not in self.files:
            try:segs,syms=load_segments(path),load_symbols(path)
            except OSError:segs,syms=[],[]
            self.files[path]=(segs,syms,[s[0] for s in syms])
        return self.files[path]
    def __call__(self,pc):
        if pc in self.cache:return self.cache[pc]
        name=f'[desconocido] 0x{pc:x}';k=bisect.bisect_right(self.starts,pc)-1
        if k>=0 and self.maps[k][0]<=pc<self.maps[k][1]:
            start,_,offset,path=self.maps[k];short=Path(path).name or path
            if path.startswith('/'):
                segs,syms,addrs=self.file(path);file_off=pc-start+offset
                vaddr=next((file_off-o+v for o,v,s in segs if o<=file_off<o+s),file_off)
                j=bisect.bisect_right(addrs,vaddr)-1
                if j>=0 and (syms[j][1] is None or vaddr<syms[j][0]+max(syms[j][1],1)):name=syms[j][2]
                else:name=f'[{short}] 0x{vaddr:x}'
            else:name=f'[{short}]'
        self.cache[pc]=name;return name
def reports(samples,symbolize):
    """(propio, inclusivo, total): muestras por función, como hoja de la pila y en cualquier punto de la pila."""
    self_,incl=Counter(),Counter();total=0
    for count,pcs in samples:
        if not pcs:continue
        total+=count
        # La primera dirección es la instrucción interrumpida; las demás son direcciones de retorno (se resta 1
        # para caer dentro de la llamada).
        names=[symbolize(pcs[0])]+[symbolize(pc-1) for pc in pcs[1:]]
        self_[names[0]]+=count
        for n in set(names):incl[n]+=count
    return self_,incl,total
def write_reports(run,profile):
    period,samples,maps=read_profile(profile)
    self_,incl,total=reports(samples,Symbolizer(read_maps(maps)))
    if not total:raise ValueError(f'{profile}: sin muestras')
    head=f'# gperftools: {total} muestras cada {period} µs de CPU ({total*period/1e6:.1f} s); formato de perf report\n#\n'
    (run/'perf_report.txt').write_text(head+''.join(f'{100*c/total:8.2f}%  [.] {n}\n' for n,c in self_.most_common()))
    (run/'perf_report_children.txt').write_text(head+''.join(f'{100*c/total:8.2f}%  {100*self_.get(n,0)/total:8.2f}%  [.] {n}\n'
                                                             for n,c in incl.most_common()))
    return total,period
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('run');p.add_argument('--profile');a=p.parse_args()
    run=Path(a.run);candidates=sorted(run.glob('cpu.prof*'),key=lambda f:f.stat().st_size)
    profile=run/a.profile if a.profile else (candidates[-1] if candidates else None)
    if profile is None or not profile.is_file():sys.exit(f'{run}: no hay ningún perfil cpu.prof*')
    total,period=write_reports(run,profile)
    print(f'{run}: {profile.name}, {total} muestras ({total*period/1e6:.1f} s de CPU) -> perf_report.txt y perf_report_children.txt')
if __name__=='__main__':main()
