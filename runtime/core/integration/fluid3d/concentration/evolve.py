"""Re-use main's first-hit integrator with snapshots enabled at every diagnostic."""
from pathlib import Path
import hashlib, subprocess, zipfile, io, json, os, sys
import numpy as np
HERE=Path(__file__).resolve().parent
REPO=HERE.parents[4]
SA=REPO/'research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial'
DY=SA/'dyadic_escape_energy_clock'
IC=SA/'worst_three_axis/ic/opt09.npz'
NU=1.e-4
def sha(data):
    return hashlib.sha256(data).hexdigest()

def prepare(root):
    root.mkdir(exist_ok=True,parents=True)
    pack=b''.join(p.read_bytes() for p in sorted(DY.glob('*.zip.part*')))
    if sha(pack)!=(DY/'SHA256_DYADIC').read_text().split()[0]:
        raise ValueError('archive')
    z=zipfile.ZipFile(io.BytesIO(pack))
    for f in ('ic.bin','labels.bin','labels.npz','opt09.npz'):
        (root/f).write_bytes(z.read('nemesis_refine/'+f))
    if (root/'opt09.npz').read_bytes()!=IC.read_bytes():
        raise ValueError('IC mismatch')
    labels=np.load(root/'labels.npz')
    if not np.array_equal(np.bincount(labels['labels']),[1024,2048,4096]):
        raise ValueError('labels')
    ic=np.load(IC)
    expected=np.vstack([ic['modes'],ic['a'].real,ic['a'].imag]).T
    if not np.array_equal(expected,np.fromfile(root/'ic.bin').reshape(-1,9)) or not np.array_equal(
            labels['x'].flatten(),np.fromfile(root/'labels.bin')):
        raise ValueError('initial state or labels')
    src=(DY/'nemesis_refine/dyad_native.cpp').read_text()
    if src.count('sample(ev,snap)')!=1:
        raise ValueError('changed solver')
    src=src.replace('sample(ev,snap)','sample(ev,true)')
    # A recovered output state contains both the field and the 7168 original IDs.
    src=src.replace('sample(0,true);','''if(argc==9){
      std::ifstream in(argv[7],std::ios::binary);
      int n=0,m=0;
      in.read((char*)&n,4);in.read((char*)&m,4);in.read((char*)&t,8);
      in.read((char*)a.data(),a.size()*sizeof(C));in.read((char*)x.data(),x.size()*8);
      if(!in || n!=N || m!=7168) return 2;
      event=atoi(argv[8]);target*=1<<event;
      while(next<=t+1e-10)next+=.025;
    }else sample(0,true);''')
    (root/'native.cpp').write_text(src)
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp','-fno-math-errno',
                    'native.cpp','-l:libfftw3_threads.so.3','-l:libfftw3.so.3','-o','native'],cwd=root,check=True)

def solve(root,N,factor):
    dest=root/f'N{N}x{factor}'
    dest.mkdir(exist_ok=True)
    log=dest/'trace'
    if log.exists() and 'COMPLETE' in log.read_text():
        return
    print(dest,flush=True)
    args=['./native',str(N),str(.005/factor),'.55',str(NU),'4',str(dest/'state')]
    keep=[]
    if log.exists():
        records=[s for s in log.read_text().splitlines() if s.startswith('DYAD ')]
        event=0
        for line in records:
            values=line.split()
            t=float(values[1])
            path=dest/f'state_t{round(1e5*t):06}.bin'
            if not path.exists() or path.stat().st_size!=16+3*N*N*(N//2+1)*16+7168*24:
                if path.exists():path.unlink()
                break
            with path.open('rb') as f:
                if list(np.fromfile(f,np.int32,2))!=[N,7168] or abs(np.fromfile(f,float,1)[0]-t)>1e-12:
                    raise ValueError('wrong restart')
            keep.append(line+'\n')
            event=max(event,int(values[2]))
            last=path
        if keep:
            args.extend([str(last),str(event)])
    with log.open('w') as stream:
        stream.writelines(keep)
        stream.flush()
        subprocess.run(args,cwd=root,stdout=stream,stderr=subprocess.STDOUT,check=True)
    if 'COMPLETE' not in log.read_text():
        raise ValueError('incomplete')

if __name__=='__main__':
    root=Path(sys.argv[1]).resolve()
    prepare(root)
    for n in (96,64,128,144,160):
        for factor in (1,2):
            solve(root,n,factor)
