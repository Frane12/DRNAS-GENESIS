"""WATER-01: conservative 3D water transport kernel, not a weather forecast.
State c[species,x,y,z] is water mass per air volume (kg/m3), species V,L,I,R,S.
Velocity arrays at cell faces (m/s), z increases upward. Boundary concentrations
are required on inflow (explicit zeros are allowed). Prescribed conversion rates
(s^-1) and terminal speeds are external closures, not calibrated microphysics.
"""
import numpy as np
import json
from math import ceil
V,L,I,R,S=range(5)

def step(c, vel, spacing, dt, boundary, fall=(0,0,0,5,1), rates=()):
    c=np.array(c,dtype=float,copy=True)
    if c.ndim!=4 or c.shape[0]!=5 or not np.isfinite(c).all() or c.min()<0:
        raise ValueError('state must be finite nonnegative (5,nx,ny,nz)')
    shape=c.shape[1:]; dx=np.asarray(spacing,float); fall=np.asarray(fall,float)
    if dx.shape!=(3,) or not np.isfinite(dx).all() or np.any(dx<=0) or not np.isfinite(dt) or dt<=0 or fall.shape!=(5,) or not np.isfinite(fall).all() or np.any(fall<0):
        raise ValueError('invalid spacing, step or fall speed')
    speeds=[]; bc={}; rates_checked=[]
    for i, j, rate in rates:
        rate=np.broadcast_to(np.asarray(rate,float),shape)
        if i not in range(5) or j not in range(5) or i==j or not np.isfinite(rate).all() or np.any(rate<0): raise ValueError('invalid conversion')
        rates_checked.append((i,j,rate))
    for axis in range(3):
        sh=list(shape); sh[axis]+=1
        a=np.asarray(vel[axis],float)
        if a.shape!=tuple(sh) or not np.isfinite(a).all(): raise ValueError('invalid face velocity')
        a=np.broadcast_to(a,(5,*sh)).copy()
        if axis==2: a-=fall[:,None,None,None]
        speeds.append(a)
        for side in (0,1):
            bshape=(5,)+tuple(n for k,n in enumerate(shape) if k!=axis)
            b=np.broadcast_to(np.asarray(boundary[axis,side],float),bshape)
            if not np.isfinite(b).all() or np.any(b<0): raise ValueError('invalid boundary')
            bc[axis,side]=b
    # Sum of maximal outgoing rates in each direction; conservative sufficient CFL.
    # Each axis has two faces, so factor 2 covers divergent velocities.
    cfl=2*sum(np.max(np.abs(a))/d for a,d in zip(speeds,dx))
    n=max(1,ceil(dt*cfl/.8)); h=dt/n; volume=np.prod(dx)
    initial=c.sum(axis=(1,2,3))*volume
    incoming=np.zeros((3,2,5)); outgoing=incoming.copy(); conversion=np.zeros(5)
    for _ in range(n):
        change=np.zeros_like(c)
        for axis,a in enumerate(speeds):
            U=np.moveaxis(a,axis+1,-1); C=np.moveaxis(c,axis+1,-1)
            left=np.concatenate([bc[axis,0][...,None],C],axis=-1)
            right=np.concatenate([C,bc[axis,1][...,None]],axis=-1)
            F=U*np.where(U>=0,left,right)
            change-=np.moveaxis(np.diff(F,axis=-1),-1,axis+1)*(h/dx[axis])
            area=volume/dx[axis]
            for side, signed_out in [(0,-F[...,0]),(1,F[...,-1])]:
                f=signed_out.reshape(5,-1)
                incoming[axis,side]+=h*area*np.maximum(-f,0).sum(axis=1)
                outgoing[axis,side]+=h*area*np.maximum(f,0).sum(axis=1)
        c+=change
        for i,j,rate in rates_checked:
            amount=c[i]*(-np.expm1(-rate*h)); c[i]-=amount; c[j]+=amount
            mass=amount.sum()*volume; conversion[i]-=mass; conversion[j]+=mass
        if np.any(c<0) or not np.isfinite(c).all(): raise ArithmeticError('positivity/finite check failed')
    final=c.sum(axis=(1,2,3))*volume
    res=final-initial-incoming.sum(axis=(0,1))+outgoing.sum(axis=(0,1))-conversion
    return c,dict(initial=initial,final=final,incoming=incoming,outgoing=outgoing,
                  conversion=conversion,residual=res,substeps=n)


def test():
    shape=(8,7,12); dx=(200.,200.,100.); area=shape[0]*shape[1]*dx[0]*dx[1]
    zeros={(i,s):0. for i in range(3) for s in (0,1)}
    def velocity(v=(0,0,0)):
        return tuple(np.full(tuple(n+(i==a) for i,n in enumerate(shape)),v[a],float) for a in range(3))
    rows=[]
    def record(name,initial,vel,dt,bc,fall,rates=()):
        c,b=step(initial,vel,dx,dt,bc,fall,rates)
        scale=max(1.,sum(b['initial'])+b['incoming'].sum())
        error=float(abs(b['residual']).sum()/scale)
        assert error<1e-12 and c.min()>=0
        rows.append(dict(case=name,relative_residual=error,initial_kg=float(b['initial'].sum()),incoming_kg=float(b['incoming'].sum()),outgoing_kg=float(b['outgoing'].sum()),final_kg=float(b['final'].sum()),bottom_rain_snow_mm=float(b['outgoing'][2,0,[R,S]].sum()/area),substeps=b['substeps']))
        return c,b
    rng=np.random.default_rng(20261214); c=rng.random((5,*shape))*.0002
    record('closed phase exchange',c,velocity(),600,zeros,(0,)*5,[(V,L,.01),(L,I,.002),(I,S,.004),(L,R,.003),(S,V,.001)])
    c=np.zeros((5,*shape)); c[S]=.0002
    _,b=record('initial snow settling',c,velocity(),1800,zeros,(0,0,0,5,1))
    assert b['outgoing'][2,0,S]>0
    bc=zeros.copy(); top=np.zeros((5,*shape[:2])); top[S]=.0002; top[R]=.0001; bc[2,1]=top
    _,b=record('empty column, imported rain and snow',np.zeros_like(c),velocity(),3600,bc,(0,0,0,5,1))
    expected=(.0002*1+.0001*5)*3600*area
    assert abs(b['incoming'].sum()-expected)/expected<1e-12
    record('empty column, no hydrometeor inflow',np.zeros_like(c),velocity(),3600,zeros,(0,0,0,5,1))
    for seed in range(20):
        rng=np.random.default_rng(seed+8000)
        vv=tuple(rng.uniform(-8,8,tuple(n+(i==a) for i,n in enumerate(shape))) for a in range(3))
        bbc={(a,s):rng.random((5,)+tuple(n for i,n in enumerate(shape) if i!=a))*.0003 for a in range(3) for s in (0,1)}
        record('random '+str(seed),rng.random((5,*shape))*.0005,vv,120,bbc,(0,0,.2,5,1),[(V,L,.02),(L,R,.01),(I,S,.015),(R,V,.005),(S,I,.002)])
    return rows

if __name__=='__main__':
    print(json.dumps(test(),indent=2))
