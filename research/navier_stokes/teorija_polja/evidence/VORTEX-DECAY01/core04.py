"""Unforced 3D periodic NS. Superlevel budget for vorticity, with Galerkin residual."""
from pathlib import Path
import argparse,sys,json
import numpy as np
base=Path(__file__).resolve().parent.parent
for p in ('RAW-SHELL-NS03','RAW-SHELL-NS01'):
    sys.path.insert(0,str(base/p))
from pair03 import Grid,seed
H=[0,8,12,16,20,24]
def dot(a,b):
    return np.einsum('i...,i...->...',a,b)
def curl(g,v):
    return 1j*np.cross(g.k,v,axis=0)
def measure(g,v,nv,nu,t,grad):
    om=curl(g,v)
    w=g.inv(om)
    r2=dot(w,w)
    r=np.sqrt(r2)
    inv=np.divide(1.,r,out=np.zeros_like(r),where=r>0)
    stretch=np.zeros_like(r)
    for i in range(3):
        stretch+=w[i]*dot(w,g.inv(1j*g.k[i]*v))
    actual=dot(w,g.inv(curl(g,nv)))
    visc=nu*dot(w,g.inv(g.x*om))
    if grad:
        mag=np.zeros_like(r)
        allgrad=np.zeros_like(r)
        for i in range(3):
            dw=g.inv(1j*g.k[i]*om)
            mag+=(dot(w,dw)*inv)**2
            allgrad+=dot(dw,dw)
        angle=allgrad-mag
    data={}
    for h in H:
        q=np.maximum(r-h,0.)
        weight=q*inv if h else np.ones_like(r)
        P=float((weight*stretch).mean())
        D=float((weight*visc).mean())
        R=float((weight*actual).mean())-P
        Z=float((q*q).mean())/2
        row=dict(f=float(np.mean(r>h)),Z=Z,P=P,D=D,R=R,
                 plus=float((weight*np.maximum(stretch,0.)).mean()))
        if grad:
            row.update(mag=nu*float((mag*(r>h)).mean()),direction=nu*float((angle*weight).mean()))
        if h==0:
            assert abs(R)<1e-8 and D>=0
        data[str(h)]=row
    return dict(t=t,E=float(g.shell(v,v).sum()/2),omega_max=float(r.max()),core=data)
def run(case,n,steps,end,grad=10,stride=1):
    g=Grid(n)
    v=seed(g,case)
    nu=.003 if case=='overlap' else .01
    dt=end/steps
    assert 0<dt<=.0100000001 and steps%stride==0 and n%2==0 and n>=48
    def rhs(a):return g.nonlin(a)-nu*g.x*a
    rows=[]
    for j in range(steps+1):
        nv=g.nonlin(v)
        if j%stride==0:
            row=measure(g,v,nv,nu,j*dt,j%grad==0)
            assert not rows or row['E']<=rows[-1]['E']+1e-11
            rows.append(row)
            if j%20==0:print(case,n,j,row['omega_max'],row['core']['12'],flush=True)
        if j==steps:break
        k1=nv-nu*g.x*v
        k2=rhs(v+dt*k1/2)
        k3=rhs(v+dt*k2/2)
        k4=rhs(v+dt*k3)
        v+=dt*(k1+2*k2+2*k3+k4)/6
    return dict(case=case,n=n,nu=nu,steps=steps,end=end,dt=dt,stride=stride,grad=grad,rows=rows)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('case',choices=['original','reverse','overlap'])
    p.add_argument('n',type=int)
    p.add_argument('steps',type=int)
    p.add_argument('--end',type=float,default=2.)
    p.add_argument('--grad',type=int,default=10)
    p.add_argument('--stride',type=int,default=1)
    a=p.parse_args()
    d=run(**vars(a))
    Path(f'core-{a.case}-{a.n}-{a.steps}.json').write_text(json.dumps(d,allow_nan=False)+'\n')
