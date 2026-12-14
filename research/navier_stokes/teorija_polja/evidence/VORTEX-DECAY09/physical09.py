"""VORTEX-DECAY09. Unforced 3D periodic runs, energy and enstrophy time budgets."""
from pathlib import Path
import numpy as np
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'VORTEX-DECAY07'))
from flow07 import Grid
def run(nx,ny,nz,nu,dt,T):
    g=Grid((nx,ny,nz),nu)
    v=g.start(.001,'no6');v[2]/=.75
    rows=[];n=round(T/dt)
    assert abs(T-n*dt)<1e-10
    for i in range(n+1):
        info={'t':i*dt}
        p=g.rhs(v,info)
        # spectral energy weighted moments and the sharp production bound
        e=.5*(v*v).sum(axis=0)*g.w
        K=info['Y']/(2*info['E'])
        V=(e*(g.k2-K)**2).sum()/info['E']
        tr=(v*(p+nu*g.k2*v)).sum(axis=0)*g.w
        assert abs(info['P']-((g.k2-K)*tr).sum())<1.e-10
        assert abs(V-(info['X']/(2*info['E'])-K*K))<1.e-9
        force=((p+nu*g.k2*v)**2*g.w).sum()
        assert info['P']**2<=2*info['E']*V*force+1e-9
        info.update(freq2=K,var=V,force=force)
        rows.append(info)
        if i%round(2./dt)==0:print(nx,nu,dt,i*dt,info['Y'],info['Xedge'],flush=True)
        if i==n:break
        q=g.rhs(v+dt*p/2);r=g.rhs(v+dt*q/2);s=g.rhs(v+dt*r)
        v+=dt*(p+2*q+2*r+s)/6
    name=f'flow09-{nx}-{nu}-{dt}.json'
    Path(name).write_text(json.dumps(dict(n=g.n,nu=nu,dt=dt,T=T,rows=rows),allow_nan=False)+'\n')
if __name__=='__main__':run(*map(int,sys.argv[1:4]),*map(float,sys.argv[4:]))
