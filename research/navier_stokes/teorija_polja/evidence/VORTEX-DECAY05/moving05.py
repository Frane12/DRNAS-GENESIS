"""Moving baseline. Extra term -k' m v required even for an optimized h."""
import sys,json
import numpy as np
from pathlib import Path
from signed05 import Grid,calc
def run(n,ds,T):
    g=Grid(n);d=np.load(f'lat-{n}-0.005.npz');a=d['v'];da=d['dv'];rows=[]
    levels=[0,12,16]
    alpha=np.sqrt(3)/8
    for i in range(0,161,ds):
        t=i*.005;dt=T-t
        assert dt>0
        kk=[float(k+alpha/dt) for k in levels]
        out=calc(g,a[i],da[i],kk)
        mod={}
        for k,r in zip(levels,kk):
            v=out['k'][str(r)]
            v['k']=r
            v['shift']=alpha/(dt**2)*(v['h']-r)*v['f']
            v['full']=v['signed']-v['shift']
            v['actual_full']=v['actual']-v['shift']
            mod[str(k)]=v
        out['k']=mod
        rows.append(dict(t=t,**out))
        if i%20==0:print(n,i,[(k,round(v['F'],6),round(v['shift'],6),round(v['full'],6)) for k,v in out['k'].items()],flush=True)
    Path(f'moving05-{n}-{ds}.json').write_text(json.dumps(dict(n=n,ds=ds,shape=g.shape,levels=levels,T=T,alpha=alpha,rows=rows),allow_nan=False)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]))
