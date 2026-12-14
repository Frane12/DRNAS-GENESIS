"""Superlevel volume, stretching and dissipation on the full phase torus."""
from pathlib import Path
import numpy as np
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'VORTEX-DECAY02'))
from lattice02 import Grid,cross
LEVELS=(6,8,9,10,11,12,16,18)
def dot(a,b):return np.einsum('i...,i...->...',a,b)
def measure(g,v,d,hs=LEVELS,grad=False):
    w=-cross(g.k,v);om=g.inv(w)
    r2=dot(om,om);r=np.sqrt(r2)
    inv=np.divide(1.,r,out=np.zeros_like(r),where=r>0)
    stretching=np.zeros_like(r)
    for i in range(3):
        stretching+=om[i]*dot(om,g.inv(-g.k[i]*v))
    stretching*=inv
    loss=dot(om,g.inv(g.x*w))*inv*g.nu
    slope=dot(om,g.inv(-cross(g.k,d)))*inv
    if grad:
        total=np.zeros_like(r);mag=np.zeros_like(r)
        for i in range(3):
            dw=g.inv(g.k[i]*w,True)
            total+=dot(dw,dw); mag+=(dot(om,dw)*inv)**2
        ang=(total-mag)*inv
    Y=float((g.x*v**2@g.w).sum())
    assert abs(r2.mean()-Y)<1e-8
    out=dict(E=float(.5*((v*v)@g.w).sum()),Y=Y,peak=float(r.max()),h={})
    for h in hs:
        weight=np.clip((r-h)/h,0.,1.)
        phi=weight*(r-h-.5*h*weight)
        P=weight*stretching
        L=float((weight*loss).mean())
        A=float((weight*slope).mean())
        gain=float(P.mean())
        plus=float(np.maximum(P,0.).mean())
        y=float(np.mean(r2*(r>h)))
        q=float(np.mean((np.maximum(stretching,0.)*inv*weight)**2))
        m=float(phi.mean())
        V=float(np.mean(r>2*h))
        assert m+1e-11>=h*V/2 and m<=y/(6*h)+1e-10
        assert plus<=np.sqrt(y*q)+1e-10 and q<=Y/3+1e-10
        entry=dict(M=m,V=float(np.mean(r>h)),V2=V,Y=y,Q=q,P=gain,Pplus=plus,L=L,Mdot=A,R=A-gain+L)
        if grad:
            entry['mag']=float(g.nu/h*np.mean(((r>h)&(r<2*h))*mag))
            entry['dir']=float(g.nu*np.mean(weight*ang))
        out['h'][str(h)]=entry
    return out
def run(n,step):
    key=f'lat-{n}-0.005'
    src=np.load(key+'.npz');a=src['v'];da=src['dv']
    g=Grid(n);rows=[]
    for i in range(0,161,step):
        v=measure(g,a[i],da[i],grad=i%10==0)
        rows.append(dict(t=i*.005,**v))
        if i%20==0:print(n,i,round(v['peak'],4),v['h']['10'],flush=True)
    Path(f'volume-{n}.json').write_text(json.dumps(dict(n=n,nu=g.nu,step=step,rows=rows),allow_nan=False)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))
