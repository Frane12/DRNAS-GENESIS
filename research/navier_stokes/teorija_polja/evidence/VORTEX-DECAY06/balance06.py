"""Separate changes in the amount of active fluid from changes in the rates."""
from restart06 import Grid,cross,dot,physical, optimize
import numpy as np
from pathlib import Path
import json,sys
def measure(g,v,d,grid):
    w=-cross(g.k,v);om=physical(g,w,grid)
    sel=np.flatnonzero(dot(om,om)>400)
    om=om.reshape(3,-1)[:,sel]
    r=np.sqrt(dot(om,om))
    sr=np.sort(r)[::-1].copy()
    m,F,j=optimize(sr,np.cumsum(sr),20)
    F*=len(r)/grid**3
    h=m+20
    mask=r>h
    assert mask.sum()==j and j>0
    sel=sel[mask];om=om[:,mask];r=r[mask]
    xi=om/r
    def at(b,odd=False):return physical(g,b,grid,odd).reshape(3,-1)[:,sel]
    p=0.;ang=0.
    for i in range(3):
        p+=om[i]*dot(xi,at(-g.k[i]*v))
        z=at(g.k[i]*w,True)
        ang+=(dot(z,z)-dot(xi,z)**2)/r
    unit=-dot(xi,at(-g.x*w))
    total=g.nu*unit.sum()/r.sum()
    alpha=p.sum()/r.sum()
    direction=g.nu*ang.sum()/r.sum()
    actual=dot(xi,at(-cross(g.k,d))).sum()/r.sum()
    return dict(H=h,F=F,volume_fraction=j/grid**3,n=j,alpha=alpha,loss=total,edge=total-direction,
                direction=direction,net=alpha-total,actual=actual,nu_star=g.nu*alpha/total,
                normalized_error=abs(actual-alpha+total))
def run(n,grid):
    g=Grid(n);d=np.load(f'lat-{n}-0.005.npz');a=d['v'];da=d['dv'];rows=[]
    for i in [128,132,136,140,144]:
        w=measure(g,a[i],da[i],grid)
        rows.append(dict(t=i*.005,**w))
        print(n,grid,i,'alpha,loss,net,actual,volume',*[round(w[k],9) for k in ('alpha','loss','net','actual','volume_fraction')],flush=True)
    Path(f'balance06-{n}-{grid}.json').write_text(json.dumps(rows,allow_nan=False,indent=2)+'\n')
if __name__=='__main__':run(*map(int,sys.argv[1:]))
