"""Moving optimizer of the squared weak L2 excess. NS03 periodic fields."""
import json,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'VORTEX-DECAY02'))
from lattice02 import Grid,cross
def dot(x,y):return np.einsum('i...,i...->...',x,y)
def optimize(sorted_r,cs,k):
    n=len(sorted_r); m=int(np.searchsorted(-sorted_r,-k,side='left'))
    if m==0:return 0.,0.,0
    j=np.arange(1,m+1,dtype=float)
    a=cs[:m]-k*j
    z=a**2/j
    p=int(z.argmax())
    return float(a[p]/(2*j[p])),float(z[p]/(4*n)),p+1
def calc(g,v,d,levels):
    w=-cross(g.k,v);om=g.inv(w)
    r=np.sqrt(dot(om,om))
    inv=np.divide(1.,r,out=np.zeros_like(r),where=r>0)
    stretch=np.zeros_like(r);ang=np.zeros_like(r)
    for i in range(3):
        stretch+=om[i]*dot(om,g.inv(-g.k[i]*v))
        dw=g.inv(g.k[i]*w,True)
        ang+=dot(dw,dw)-(dot(om,dw)*inv)**2
        del dw
    stretch*=inv
    ang*=inv*g.nu
    lap=dot(om,g.inv(g.x*w))*inv*g.nu
    slope=dot(om,g.inv(-cross(g.k,d)))*inv
    n=r.size
    sr=np.sort(r.ravel())[::-1].copy()
    cs=np.cumsum(sr)
    ans=dict(peak=float(sr[0]),Y=float((r*r).mean()),k={})
    assert abs(ans['Y']-float((g.x*v**2@g.w).sum()))<1e-8
    for k in levels:
        m,F,nel=optimize(sr,cs,k)
        h=k+m
        sel=r>h
        assert sel.sum()==nel
        D=float((r[sel]-h).sum()/n)
        assert abs(F-m*D)<2.e-8 and abs(D-m*nel/n)<2.e-8
        pos=stretch[sel]
        P=float(pos.sum()*m/n);pp=float(np.maximum(pos,0.).sum()*m/n)
        direction=float(ang[sel].sum()*m/n)
        total=float(lap[sel].sum()*m/n)
        actual=float(slope[sel].sum()*m/n)
        # Exact continuum, periodic cut bound. Volume in this formula is physical.
        f=nel/n
        c=(36*np.pi)**(1/3)
        surf=max(0.,c*f**(2/3)-6*f,c*(1-f)**(2/3)-6*(1-f))
        floor=g.nu*m*m*surf**2/(2*f*(2*np.pi)**2) if f>0 else 0.
        ans['k'][str(k)]=dict(F=F,h=h,f=f,P=P,Pplus=pp,Pminus=pp-P,Ldir=direction,Ledge=total-direction,
             floor=floor,signed=P-total,actual=actual,R=actual-(P-total),cond_err=D-m*f)
    return ans
def run(n,ds):
    g=Grid(n);d=np.load(f'lat-{n}-0.005.npz');a=d['v'];da=d['dv'];rows=[]
    levels=[0,12,16,20]
    path=Path(f'signed05-{n}-{ds}.json')
    for i in range(0,161,ds):
        out=calc(g,a[i],da[i],levels)
        rows.append(dict(t=i*.005,**out))
        if i%20==0:print(n,i,[(k,round(v['F'],7),round(v['signed'],6),round(v['R'],8)) for k,v in out['k'].items()],flush=True)
    path.write_text(json.dumps(dict(n=n,ds=ds,shape=g.shape,levels=levels,rows=rows),allow_nan=False)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]))
