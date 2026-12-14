"""Efficiency of actual signed vortex stretching, on the same periodic Fourier fields."""
import json,sys
from pathlib import Path
import numpy as np
from signed05 import Grid,cross,dot
def run(n,ds,T):
    g=Grid(n);d=np.load(f'lat-{n}-0.005.npz');a=d['v'];da=d['dv'];rows=[]
    for i in range(0,161,ds):
        t=i*.005;v=a[i]
        w=-cross(g.k,v);om=g.inv(w)
        r2=dot(om,om);r=np.sqrt(r2);y=r2.mean()
        sr=np.zeros_like(r);s2=-.5*r2
        for j in range(3):
            du=g.inv(-g.k[j]*v)
            sr+=om[j]*dot(om,du)
            s2+=dot(du,du)
        assert np.min(s2)>-1.e-9 and abs(s2.mean()-.5*y)<1.e-8
        sr*=np.divide(1.,r,out=np.zeros_like(r),where=r>0)
        x=float(((g.x*v)**2@g.w).sum())
        p=(sr*r).mean()
        dy2=float(np.sum((g.x*v*da[i])@g.w))
        assert abs(dy2-p+g.nu*x)<1.e-7
        out={}
        for base,moving in [(0,False),(12,False),(16,False),(20,False),(0,True),(16,True)]:
            k=base+np.sqrt(3)/8/(T-t) if moving else float(base)
            f=np.maximum(r-k,0)
            den=np.sqrt((2./3)*(f*r2).mean()*(f*s2).mean())
            work=f*sr;high=work.mean()
            pos=np.maximum(work,0).mean()
            low=(p-high)/y
            eta=max(high,0)/den if den>0 else 0.
            eta_pos=pos/den if den>0 else 0.
            assert 0<=eta<=eta_pos+1e-10 and eta_pos<=1+1e-10
            assert abs(low)<=k/np.sqrt(3)+1e-9
            out[('m' if moving else 's')+str(base)]=dict(k=k,eta=eta,eta_pos=eta_pos,high=high,positive=pos,low_rate=low)
        rows.append(dict(t=t,Y=y,X=x,production=p,k=out))
        if i%40==0:print(n,i,[round(e['eta'],5) for e in out.values()],flush=True)
    Path(f'align05-{n}-{ds}.json').write_text(json.dumps(dict(n=n,ds=ds,T=T,rows=rows),allow_nan=False)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]))
