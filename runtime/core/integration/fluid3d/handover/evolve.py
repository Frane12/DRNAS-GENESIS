"""One continuous native Fourier solution, a transported label and independent particles."""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
import ctypes as ct
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time
import numpy as np
from scipy.stats import qmc
HERE=Path(__file__).resolve().parent
REPO=HERE.parents[4]
WORST=REPO/'research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/worst_three_axis'
sys.path.insert(0,str(WORST))
import worst3d as dns
from fluid3d.simultaneous.flow import need, norm


def sha(path):
    with open(path,'rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def write(path,d):
    tmp=path.with_suffix('.partial')
    tmp.write_text(json.dumps(d,allow_nan=False,sort_keys=True,separators=(',',':'))+'\n')
    tmp.replace(path)


def library(folder):
    src=HERE/'advance.cpp'
    target=folder/(sha(src)+'.so')
    if not target.exists():
        tmp=target.with_suffix('.tmp')
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp','-fno-math-errno',
                        '-fPIC','-shared',str(src),'-l:libfftw3.so.3','-o',str(tmp)],check=True)
        tmp.replace(target)
    lib=ct.CDLL(str(target.absolute()))
    I,D,P=ct.c_int,ct.c_double,ct.c_void_p
    lib.create_grid.argtypes=[I,D,D,I]
    lib.create_grid.restype=P
    lib.advance.argtypes=[P,P,P,I,D,D,D,P]
    lib.drop_grid.argtypes=[P]
    lib.drop_grid.restype=None
    return lib


def initial(g,a,center,cloud):
    # f0 = product cos^8((x-c)/2); trigonometric polynomial, no sharp interfaces.
    x=np.arange(g.shape[0])*2*np.pi/g.shape[0]
    v=np.cos((x[None,:]-center[:,None]*g.lens[:,None])/2)**8
    f=g.hat(v[0,:,None,None]*v[1,None,:,None]*v[2,None,None,:])
    # Nested deterministic quadrature on the initial cube around the seed.
    points=qmc.Sobol(3,seed=58677584).random_base2(cloud)
    return np.vstack([a,f]),np.vstack([center,center+2.4*(points-.5)])


def run(folder,ic,N,end=20,sample=.025,dt=.008,cfl=.55,nu=1.e-4,threads=3,cloud=12):
    folder=Path(folder)
    folder.mkdir(exist_ok=True,parents=True)
    lib=library(folder.parent)
    lens=np.load(ic)['lens']
    need(np.all(lens==lens[0]) and N>=16 and nu>0 and min(sample,cfl,dt)>0,'invalid box')
    g=dns.Mesh([N]*3,lens)
    a,meta=dns.load_ic(ic,g)
    center=np.array(meta['marker'])
    u,x=initial(g,a,center,cloud)
    ledger=np.zeros(3)
    spec=dict(ic=Path(ic).name,input=sha(ic),N=N,lens=lens.tolist(),nu=nu,cloud=cloud,
              sample=sample,dt=dt,cfl=cfl,threads=threads,native=sha(HERE/'advance.cpp'),
              loader=sha(Path(dns.__file__)),driver=sha(Path(__file__)))
    book=folder/'run.json'
    rows=[]
    if book.exists():
        old=json.loads(book.read_text())
        need(spec==old['spec'],'different run in destination')
        rows=old['rows']
        for r in rows:
            path=folder/r['path']
            need(sha(path)==r['sha256'],'changed snapshot')
        with np.load(path) as d:
            u,x,ledger=d['u'],d['x'],d['ledger']
    grid=lib.create_grid(N,lens[0],nu,threads)
    start=time.monotonic()
    try:
        for i in range(len(rows),end+1):
            steps=0
            if i:
                steps=lib.advance(grid,u.ctypes.data,x.ctypes.data,len(x),sample,dt,cfl,ledger.ctypes.data)
            need(steps>=0 and np.isfinite(u).all() and np.isfinite(x).all(),'unstable trajectory')
            path=folder/f'{i:03}.npz'
            np.savez(path,u=u,x=x,ledger=ledger)
            E,Z=dns.moments(g,u[:3])
            edge=np.sum(g.q*g.weight*np.sum(abs(u[:3])**2,axis=0)*g.edge)/(2*Z)
            rows.append(dict(t=sample*i,steps=steps,E=E,Z=Z,tail=edge,ledger=ledger.tolist(),
                             marker=(x[0]%g.period).tolist(),path=path.name,sha256=sha(path)))
            write(book,dict(spec=spec,rows=rows))
            print(folder.name,i,steps,round(Z/rows[0]['Z'],9),round(edge,7),round(time.monotonic()-start,2),flush=True)
    finally:
        lib.drop_grid(grid)
    return rows


if __name__=='__main__':
    run(sys.argv[1],WORST/'ic'/sys.argv[2],int(sys.argv[3]),**json.loads(sys.argv[4]))
