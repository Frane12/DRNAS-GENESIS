"""VORTEX-DECAY08. Periodic 3D Galerkin evolution and a radial Fourier majorant.
The convention is the spatial mean on [0,2pi]^3. All radial cutoffs are tested.
"""
import json,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'VORTEX-DECAY07'))
from flow07 import Grid
C=4/np.sqrt(6.)
def geometry(g,v,row,detail):
    y=g.w*g.k2*np.sum(v*v,axis=0)
    z=g.w*np.sqrt(g.k2*np.sum(v*v,axis=0)/2.)
    n=g.k2.astype(int)
    yr=np.bincount(n,y)[1:]
    rr=np.arange(1,len(yr)+1,dtype=float)
    Y=y.sum()
    A=np.cumsum(np.bincount(n,z)[1:])
    G=C*A-2*g.nu*rr
    b=2*np.maximum(A-g.nu*rr/C,0.)**2/(Y*rr)
    # Physical-space diagnostics use the resolved vorticity on the full grid.
    from flow07 import cross
    w=g.inv(-cross(g.k,v))
    rho2=(w*w).sum(axis=0)
    assert abs(rho2.mean()/Y-1)<1e-10
    amp=(row['X']**3/Y)**.25
    row.update(amp=amp,efficiency=row['P']/(Y*amp),Q=amp/Y**1.25,
        profile=float((rho2**.6).mean()*amp**.8/Y),
        profile_high=float(np.where(rho2>1.,rho2**.6,0.).mean()*amp**.8/Y),
        viscosity_fraction=g.nu*row['X']/(Y*amp))
    peak=int(b.argmax())
    row.update(B=b[peak],R2=peak+1,source_bound=C*float(yr@A),mean_rate=float(yr@G)/Y,
               sup_rate=G.max(),cap=b[peak]*Y/(3*g.nu))
    assert row['dY']/Y<=row['mean_rate']+1e-10
    assert row['mean_rate']<=row['sup_rate']+1e-10
    assert row['sup_rate']<=row['cap']+1e-10
    if detail:
        widths=[]
        for axis in range(3):
            coord=abs(g.k[axis]).astype(int)
            def leak(h):
                a=np.bincount(n,z*(coord>h),minlength=len(rr)+1)
                return float(np.max(C*np.cumsum(a[1:])/(g.nu*rr)))
            low,high=-1,int(coord.max())
            while high-low>1:
                h=(high+low)//2
                if leak(h)<=1.:high=h
                else:low=h
            widths.append(dict(h=high,leak=leak(high),prev=leak(low) if low>=0 else None,
                               Yout=float(y[coord>high].sum()/Y)))
        row['widths']=widths
    return row
def run(nx,ny,nz,eps,dt,end):
    nu=.00075
    g=Grid((nx,ny,nz),nu)
    v=g.start(eps,'no6')
    v[2]/=.75
    a=[];steps=round(end/dt)
    assert abs(dt*steps-end)<1.e-10
    for i in range(steps+1):
        info={'t':i*dt}
        p=g.rhs(v,info)
        a.append(geometry(g,v,info,i%round(.25/dt)==0))
        if i%round(2./dt)==0:
            print(nx,eps,dt,round(info['t'],2),round(info['Y'],6),round(info['Xedge'],8),info['B'],
             [e['h'] for e in info['widths']],flush=True)
        if i==steps:break
        q=g.rhs(v+dt*p/2);r=g.rhs(v+dt*q/2);s=g.rhs(v+dt*r)
        v+=dt*(p+2*q+2*r+s)/6
    name=f'run08-{nx}-{ny}-{nz}-{eps}-{dt}.json'
    Path(name).write_text(json.dumps(dict(n=g.n,nu=nu,eps=eps,dt=dt,rows=a),allow_nan=False)+'\n')
if __name__=='__main__':run(*map(int,sys.argv[1:4]),*map(float,sys.argv[4:]))
