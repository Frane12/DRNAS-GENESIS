"""EXIT68 directional bound for continuous tent reconstruction, not exact Picard.
Usage: python exit68_direction.py [levels] [cut] [all|last]
Integer arithmetic after dyadic rounding. Reuses EXIT64 and EXIT67.
"""
import sys,math,json,time
from fractions import Fraction as F
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'EXIT67'))
from exit67_exact import stress

def sqrt_up(q):
    assert np.min(q)>=0
    z=np.sqrt(q.astype(np.float64)).astype(np.int64)
    z+=z*z<q
    assert np.all(z*z>=q)
    return z

def devcap(a,b):
    def qs(c):
        tr=c[...,0]+c[...,3]+c[...,5]
        return sum((3*c[...,i]-tr)**2 for i in (0,3,5))+18*sum(c[...,i]**2 for i in (1,2,4))
    return sqrt_up((qs(a)+qs(b)+17)//18)

def refine_axis(c,axis):
    a=np.moveaxis(c,axis,0); n=a.shape[0]; out=np.zeros((2*n+3,*a.shape[1:]),np.int64)
    for i,w in enumerate((1,4,6,4,1)):out[i:i+2*n:2]+=w*a
    return np.moveaxis((out+4)//8,0,axis)

def directional_sum(a,b,low):
    n=a.shape[0]; k=np.arange(low,low+n,dtype=np.int64); total=0
    y=k[None,:,None];z=k[None,None,:]
    for start in range(0,n,8):
        x=k[start:start+8,None,None]; A=a[start:start+8];B=b[start:start+8];r2=x*x+y*y+z*z
        cap=devcap(A,B);den=np.maximum(r2,1);q=np.zeros_like(r2)
        for c in (A,B):
            v0=c[...,0]*x+c[...,1]*y+c[...,2]*z; v1=c[...,1]*x+c[...,3]*y+c[...,4]*z;v2=c[...,2]*x+c[...,4]*y+c[...,5]*z
            for u in (y*v2-z*v1,z*v0-x*v2,x*v1-y*v0):q+=((np.abs(u)+den-1)//den)**2
        base=sqrt_up(q)
        rr=np.sqrt((r2*1024**2).astype(np.float64)).astype(np.int64)
        assert np.all(rr*rr<=r2*1024**2)
        d=np.maximum(rr,1);inc=(2*cap*1024+d-1)//d
        val=np.where(r2>0,np.minimum(cap,base+inc),cap)
        total+=int(val.sum(dtype=np.int64))
    return total

def norm_bound(rr,ri,S,h,levels,cut):
    mx=max(int(np.abs(rr).max()),int(np.abs(ri).max())); shift=max(0,mx.bit_length()-23); L=1<<shift
    a=(rr+L//2)//L;b=(ri+L//2)//L
    assert max(int(np.abs(a).max()),int(np.abs(b).max()))<=2**23
    m=a.shape[0]//2;R=min(cut,m);sl=(slice(m-R,m+R+1),)*3
    cap=devcap(a,b);tail=int(cap.sum(dtype=np.int64)-cap[sl].sum(dtype=np.int64));nt=a.shape[0]**3-(2*R+1)**3
    a=a[sl].copy();b=b[sl].copy();lo=-R
    for _ in range(levels):
        for ax in range(3):a=refine_axis(a,ax);b=refine_axis(b,ax)
        lo=2*lo-2
    q=2**levels;nc=a.shape[0]**3
    s=directional_sum(a,b,lo)
    bnd=h**6*F(L,S*S)*(tail+3*nt+F(s+3*(1+3*levels)*nc,q**3))
    return bnd,dict(levels=levels,cut=R,refined_shape=a.shape[0],scale_down=L,tail_upper=float(h**6*F(L,S*S)*(tail+3*nt)),rounding_upper=float(h**6*F(L,S*S)*(3*nt+F(3*(1+3*levels)*nc,q**3))))

def input_error(ar,ai,br,bi,S,h):
    n=ar.shape[0]; mass=lambda x,y:h**3*F(sum(map(int,np.abs(x).ravel()))+sum(map(int,np.abs(y).ravel())),S)
    ma,mb=mass(ar,ai),mass(br,bi);e=F(5,4)*h**3*n**3/S
    return 2*(ma*e+mb*e+e*e)+2*mb*e+e*e

def main():
    levels=int(sys.argv[1]) if len(sys.argv)>1 else 2;cut=int(sys.argv[2]) if len(sys.argv)>2 else 12;mode=sys.argv[3] if len(sys.argv)>3 else 'last'
    assert 0<=levels<=3 and 0<=cut<=24
    path=base.parent/'EXIT64'/'exit64_pilot.py';code=path.read_text();needle='p1=h+d1; p2=p1+d2; F=diff(p1,d2); rows.append';assert code.count(needle)==1
    code=code.replace(needle,'p1=h+d1; p2=p1+d2; F=diff(p1,d2); checkpoint(t,p1,d2); rows.append')
    h=F(1,2);dt=F(1,10);rows=[];prev=None;time_correction=F(0)
    def mass_upper(v):
        scale=2**36; a=np.ceil(np.abs(v.real)*scale).astype(np.int64);b=np.ceil(np.abs(v.imag)*scale).astype(np.int64)
        return h**3*F(sum(map(int,a.ravel()))+sum(map(int,b.ravel())),scale)
    def checkpoint(t,p1,d2):
        nonlocal prev,time_correction
        if mode=='all' and prev is not None:
            assert all(np.max(np.abs(v.real))<1 and np.max(np.abs(v.imag))<1 for v in (p1,d2,*prev))
            err=h**3*F(6*p1.shape[0]**3,2**48)
            dp=mass_upper(p1-prev[0])+err;dd=mass_upper(d2-prev[1])+err
            time_correction+=dt*(2*dp*dd+dd*dd)/6
        prev=(p1.copy(),d2.copy())
        if mode!='all' and abs(t-2.4)>1e-8:return
        if not np.any(d2):rows.append(dict(t=float(t),upper='0',decimal=0));return
        st=time.monotonic();rr,ri,bound,S,coeff=stress(p1,d2)
        e=input_error(*coeff,S,h);bnd,meta=norm_bound(rr,ri,S,h,levels,cut);total=bnd+e
        row=dict(t=float(t),upper=str(total),decimal=float(total),input_rounding=str(e),meta=meta,seconds=time.monotonic()-st);rows.append(row);print(row,flush=True)
    ns={'__name__':'exit64_import','checkpoint':checkpoint};exec(compile(code,str(path),'exec'),ns);ns['run'](12,.5,.1)
    out=dict(status='upper for reconstruction only; input error relative to exact Picard open',levels=levels,cut=cut,mode=mode,rows=rows)
    if mode=='all':
        assert len(rows)==25
        v=[F(r['upper']) for r in rows];tr=dt*(sum(v[1:-1])+(v[0]+v[-1])/2);total=tr+time_correction
        out.update(trapezoid_upper=str(tr),time_quadratic_correction=str(time_correction),integral_upper=str(total),integral_upper_decimal=float(total),passes_reconstruction_only=total<=F(3,5000))
    p=base/f'exit68_direction_{levels}_{cut}_{mode}.json';p.write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='rows'},flush=True)
if __name__=='__main__':main()
