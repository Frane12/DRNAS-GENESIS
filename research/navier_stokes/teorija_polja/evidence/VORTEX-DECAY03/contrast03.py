"""One-parameter comparison. Initial energy and viscosity fixed, Fourier support unchanged or reduced."""
import json,sys,math
from pathlib import Path
import numpy as np
from volume03 import Grid,cross,dot
def run(n,amp,dt):
    g=Grid(n);v=g.seed()
    b=math.sqrt((5.0144-amp*amp)/5)
    v[0]*=amp/.12;v[1:]*=b
    E0=float(.5*((v*v)@g.w).sum())
    assert abs(E0-1.2536)<1e-12
    T=1.2;count=round(T/dt)
    hx=[16.,18.,19.,20.,21.,22.,24.]
    rows=[]
    for i in range(count+1):
        a=g.rhs(v)
        w=g.inv(-cross(g.k,v));r2=dot(w,w)
        E=float(.5*((v*v)@g.w).sum())
        assert not rows or E<=rows[-1]['E']+1e-12
        rows.append(dict(t=i*dt,E=E,Y=float(r2.mean()),peak=float(np.sqrt(r2.max())),
                   V=[float(np.mean(r2>h*h)) for h in hx]))
        if i==count:break
        q=g.rhs(v+a*dt/2);r=g.rhs(v+q*dt/2);s=g.rhs(v+r*dt)
        v+=dt*(a+2*q+2*r+s)/6
    m=max(rows,key=lambda u:u['peak']);late=max((x for x in rows if x['t']>=.5),key=lambda u:u['peak'])
    print(n,amp,dt,m['t'],m['peak'],late['t'],late['peak'],max(x['V'][3] for x in rows if x['t']>=.5),flush=True)
    obj=dict(n=n,amp=amp,b=b,E0=E0,nu=g.nu,dt=dt,H=hx,rows=rows)
    Path(f'control-{n}-{amp}-{dt}.json').write_text(json.dumps(obj,allow_nan=False)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]))
