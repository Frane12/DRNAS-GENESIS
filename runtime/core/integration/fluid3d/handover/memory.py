"""Two Duhamel cohorts for the signed core -> neighbour -> receiver loop."""
from evolve import (ct, np, sha, need, json, HERE, WORST, Path, dns, sys, time,
                    initial, write, subprocess)
from pressure import birth


def library(folder):
    key=sha(HERE/'record.cpp')+sha(HERE/'advance.cpp')
    target=folder/(key+'.so')
    if not target.exists():
        tmp=target.with_suffix('.tmp')
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp','-fno-math-errno',
                        '-fPIC','-shared',str(HERE/'record.cpp'),'-l:libfftw3.so.3','-o',str(tmp)],check=True)
        tmp.replace(target)
    lib=ct.CDLL(str(target.absolute()))
    I,D,P=ct.c_int,ct.c_double,ct.c_void_p
    lib.create_grid.argtypes=[I,D,D,I]
    lib.create_grid.restype=P
    lib.remember.argtypes=[P,P,P,I,D,D,D,P,I]
    lib.drop_grid.argtypes=[P]
    lib.drop_grid.restype=None
    return lib


def run(folder,N,half=False,threads=4,step_count=20):
    ic=WORST/'ic/opt09.npz'
    folder=Path(folder)
    folder.mkdir(exist_ok=True,parents=True)
    lib=library(folder.parent)
    g=dns.Mesh([N]*3,[1.,1.,1.])
    a,meta=dns.load_ic(ic,g)
    u,x=initial(g,a,np.array(meta['marker']),12)
    u=np.vstack((u,np.zeros_like(u[:2])))
    nu=1.e-4
    dt,cfl,sample=(.005,.275,.0125) if half else (.01,.55,.025)
    end=(2 if half else 1)*step_count
    split=end//2
    ledger=np.zeros(3)
    spec=dict(ic=ic.name,input=sha(ic),N=N,lens=g.lens.tolist(),nu=nu,cloud=12,split=split,end=end,
              sample=sample,dt=dt,cfl=cfl,threads=threads,native=sha(HERE/'advance.cpp'),
              loader=sha(Path(dns.__file__)),driver=sha(Path(__file__)),
              dependency={f:sha(HERE/f) for f in ('record.cpp','pressure.py','evolve.py')})
    book=folder/'run.json'
    rows=[]
    if book.exists():
        old=json.loads(book.read_text())
        need(spec==old['spec'],'different run in destination')
        rows=old['rows']
        for row in rows:
            path=folder/row['path']
            need(sha(path)==row['sha256'],'changed snapshot')
        with np.load(path) as d:
            u,x,ledger=d['u'],d['x'],d['ledger']
    grid=lib.create_grid(N,1.,nu,threads)
    start=time.monotonic()
    try:
        for i in range(len(rows),end+1):
            steps=0
            if i:
                # The impulse on the left endpoint is applied only once, on departure.
                with np.load(folder/rows[-1]['path']) as old:
                    u[4+(i>split)]+=sample/2*old['source']
                steps=lib.remember(grid,u.ctypes.data,x.ctypes.data,len(x),sample,dt,cfl,
                                   ledger.ctypes.data,1+int(i>split))
            need(steps>=0 and np.isfinite(u).all() and np.isfinite(x).all(),'unstable trajectory')
            source=birth(g,u)
            if i:
                u[4+(i>split)]+=sample/2*source
            path=folder/f'{i:03}.npz'
            np.savez(path,u=u,x=x,ledger=ledger,source=source)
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
    run(sys.argv[1],int(sys.argv[2]),bool(int(sys.argv[3])))
