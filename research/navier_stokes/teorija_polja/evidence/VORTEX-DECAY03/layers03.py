"""Paired threshold sensitivity on the time grid of the integrator, normalized volumes."""
from pathlib import Path
import numpy as np
import sys,json
from volume03 import Grid,cross,dot
H=np.array([12.,16.,18.,19.,19.5,20.,20.25,20.4,21.])
def run(n,ds=1):
    g=Grid(n);d=np.load(f'lat-{n}-0.005.npz');a=d['v'];da=d['dv'];rows=[]
    for i in range(0,161,ds):
        w=-cross(g.k,a[i]);om=g.inv(w)
        r2=dot(om,om);r=np.sqrt(r2);sel=r>20
        counts=[float((r>h).mean()) for h in H]
        E=float(.5*((a[i]*a[i])@g.w).sum())
        Y=float(r2.mean());Y20=float(r2[sel].sum()/r.size)
        M=P=L=R=0.
        if sel.any():
            u=om[:,sel];x=r[sel];factor=(x-20)/(20*x*r.size)
            M=float((x-20)@(x-20)/(40*r.size))
            for j in range(3):
                P+=float((factor*u[j]*dot(u,g.inv(-g.k[j]*a[i])[:,sel])).sum())
            L=float(g.nu*factor@dot(u,g.inv(g.x*w)[:,sel]))
            R=float(factor@dot(u,g.inv(-cross(g.k,da[i]))[:,sel]))-P+L
        rows.append(dict(t=i*.005,peak=float(r.max()),V=counts,E=E,Y=Y,Y20=Y20,M=M,P=P,L=L,R=R))
        if i%20==0:print(n,i,counts[5],M,P,L,R,flush=True)
    Path(f'layers-{n}.json').write_text(json.dumps(dict(H=H.tolist(),n=n,nu=.01,step=ds,rows=rows),allow_nan=False)+'\n')
if __name__=='__main__':run(int(sys.argv[1]))
