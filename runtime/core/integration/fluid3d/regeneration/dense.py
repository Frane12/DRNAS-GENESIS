"""Reopen the pressure window at every RK4 step, matching the original knots."""
from sample import library,observe,save
from flow import compact,original,name,sha,NU,Path,subprocess,sys,reference
from geometry import field
import numpy as np
import json

def run(root,base,lib,lane):
    f=root/'flow'
    dt=.005/int(lane[-1])
    folder=root/'dense'/lane
    folder.mkdir(exist_ok=True,parents=True)
    trace=folder/'trace'
    # 'regular' still clips the step at exactly the old output times.
    src=(f/'follow.cpp').read_text().replace('if(ev||regular){bool snap','if(true){bool snap')
    if 'if(true){bool snap' not in src:raise ValueError('dense output')
    (f/'dense.cpp').write_text(src)
    if not trace.exists() or 'COMPLETE' not in trace.read_text():
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp','-fno-math-errno',
                       'dense.cpp','-l:libfftw3_threads.so.3','-l:libfftw3.so.3','-o','dense'],cwd=f,check=True)
        with trace.open('w') as stream:
            subprocess.run(['./dense','96',str(dt),'.5',str(NU),'2',str(folder/'state'),
                            str(base/lane/name(.4)),'1'],cwd=f,stdout=stream,
                           stderr=subprocess.STDOUT,check=True)
    if (folder/'match.json').exists():
        for f0 in folder.glob('state*.json'):
            d=json.loads(f0.read_bytes())
            saved=f0.with_suffix('.modes')
            raw=original(saved.read_bytes()) if saved.exists() else f0.with_suffix('.bin').read_bytes()
            if d['field_sha']!=sha(raw) or d['local_sha']!=sha(f0.with_suffix('.npy').read_bytes()):
                raise ValueError('stale dense sample')
        return
    errors=[]
    for line in trace.read_text().splitlines():
        if not line.startswith('DYAD '):continue
        t=float(line.split()[1])
        a=folder/name(t)
        if abs(t*40-round(t*40))<1e-8:
            ref=base/lane/a.name
            src=field(ref)
            r=field(a)
            errors.append([t,np.max(abs(src[2]-r[2])),np.max(abs(src[3]-r[3]))])
            if max(errors[-1][1:])>1.e-10:raise ValueError('detached window')
            continue
        out=a.with_suffix('.json')
        arr=a.with_suffix('.npy')
        if out.exists():
            d=json.loads(out.read_bytes())
            if d['field_sha']!=sha(a.read_bytes()) or d['local_sha']!=sha(arr.read_bytes()):
                raise ValueError('stale dense sample')
            continue
        row,b=observe(lib,a,0)
        np.save(arr,b,allow_pickle=False)
        row['local_sha']=sha(arr.read_bytes())
        save(out,row)
        print(lane,t,flush=True)
    save(folder/'match.json',dict(errors=errors))

def pack(folder):
    if not (folder/'match.json').exists():raise ValueError('incomplete dense window')
    for f in folder.glob('state*.bin'):
        raw=f.read_bytes()
        dest=f.with_suffix('.modes')
        dest.write_bytes(compact(raw))
        if raw!=original(dest.read_bytes()):raise ValueError('nonzero high modes')
        f.unlink()

if __name__=='__main__':
    root,base=map(lambda x:Path(x).resolve(),sys.argv[1:3])
    (root/'denlib').mkdir(exist_ok=True)
    lib=library(root/'denlib')
    for lane in ('N96x1','N96x2'):run(root,base,lib,lane)
