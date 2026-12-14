"""Restart the same periodic Fourier state with controlled changes of viscosity and sign."""
from pathlib import Path
import numpy as np
from scipy import fft
import json,sys
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'VORTEX-DECAY02'),str(root/'VORTEX-DECAY05')]
from lattice02 import Grid,cross
from signed05 import optimize, dot
def physical(g,v,m,odd=False):
    assert m>2*np.max(abs(g.L))
    f=np.zeros((3,m,m,m//2+1),complex)
    f[:,*g.L.T]=1j*v if odd else v
    return fft.irfftn(f,axes=(1,2,3),norm='forward',overwrite_x=True,workers=1)
def observe(g,v,d,m=128,full=False):
    w=-cross(g.k,v);om=physical(g,w,m)
    r=np.sqrt(dot(om,om))
    sr=np.sort(r[r>20])[::-1].copy()
    a=y=0.;nel=0
    if len(sr):
        a,y,nel=optimize(sr,np.cumsum(sr),20)
        y*=len(sr)/r.size
    h=20+a
    out=dict(peak=float(r.max()),F=y,h=h,active=nel,f=nel/r.size,E=float(.5*((v*v)@g.w).sum()))
    assert abs(float((r*r).mean())-float((g.x*v**2@g.w).sum()))<1e-8
    if not nel:
        out.update(slope=0.)
        return out
    sel=r>h
    assert sel.sum()==nel
    xi=om[:,sel]/r[sel]
    z=a/r.size
    out.update(slope=float(z*dot(xi,physical(g,-cross(g.k,d),m)[:,sel]).sum()))
    if full:
        P=sum((om[j,sel]*dot(xi,physical(g,-g.k[j]*v,m)[:,sel])).sum() for j in range(3))*z
        L=z*dot(xi,physical(g,g.x*w,m)[:,sel]).sum()
        out.update(P=float(P),unit_loss=float(L),nu_star=float(P/L),net=float(P-g.nu*L))
    return out
def run(n,mu,sign,sub):
    g=Grid(n,mu/10000.)
    src=np.load(f'lat-{n}-0.005.npz')['v']
    v=sign*src[128].copy();h=.005/sub
    vals=[];checks=[]
    for i in range(32*sub+1):
        info={}
        a=g.rhs(v,info if i%sub==0 else None)
        if i%sub==0:
            it=128+i//sub
            assert info['eerr']<1.e-8 and info['parity']<1.e-8
            assert np.max(abs((v*g.k).sum(axis=0)))<1.e-9
            r=observe(g,v,a,128,it in [128,136,144])
            if it in [128,136,144,160]:
                checks.append(dict(t=it*.005,**observe(g,v,a,192,it==128)))
            if mu==100 and sign==1 and sub==1:assert abs(src[it]-v).max()<2.e-12
            vals.append(dict(t=it*.005,**r))
        if i==32*sub:break
        if mu==100 and sign==1 and sub==1 and n==256:
            v=src[129+i].copy()
            continue
        b=g.rhs(v+h*a/2);c=g.rhs(v+h*b/2);d=g.rhs(v+h*c)
        v+=h/6*(a+2*b+2*c+d)
    assert np.all(np.diff([r['E'] for r in vals])<0)
    out=dict(n=n,nu=g.nu,sign=sign,sub=sub,dt=h,grid=128,rows=vals,checks192=checks)
    Path(f'restart06-{n}-{mu}-{sign}-{sub}.json').write_text(json.dumps(out,allow_nan=False)+'\n')
    print(n,mu,sign,sub,'max',max((v['F'],v['t']) for v in vals),'peak',max(r['peak'] for r in vals),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
