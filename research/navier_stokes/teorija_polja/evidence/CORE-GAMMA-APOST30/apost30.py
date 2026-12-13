"""APOST30: exact signed-strain H1 and low-complement q' bounds, T^3, K=2,V=I.
Rebuild CONT28 references against archived diagnostics, then extend with full residual.
No fixed spectral truncation of residual; no R3 or global claim.
"""
from pathlib import Path
import sys,json,hashlib,argparse,time
from math import isqrt
from itertools import product
HERE=Path(__file__).resolve().parent
for folder in ('CORE-GAMMA-CONT28','DRNAS_GAMMA_CONT28'):
    sys.path.insert(0,str(HERE.parent/folder))
import cont28 as c
a=c.a;m=c.m;Q=c.Q
S=10**22

def sqrt_up(x):
    x=Q(x); assert x>=0
    z=(x.numerator*S*S+x.denominator-1)//x.denominator
    t=isqrt(z);return Q(t+(t*t<z),S)

def full(v,w):
    """One traversal of all integer pairs, exact Leray projection; no mode cut."""
    da,aa=m.integers(v);db,bb=m.integers(w);out={}
    for (px,py,pz),(vx,vy,vz) in aa.items():
        for (qx,qy,qz),(wx,wy,wz) in bb.items():
            c0=qx*vx+qy*vy+qz*vz
            if not c0:continue
            k=(px+qx,py+qy,pz+qz)
            if k==(0,0,0):continue
            old=out.get(k,(0,0,0))
            out[k]=(old[0]+c0*wx,old[1]+c0*wy,old[2]+c0*wz)
    den=da*db;r={}
    for k,z in out.items():
        k2=m.dot(k,k);kz=m.dot(k,z)
        z=tuple(Q(k2*z[i]-kz*k[i],k2*den) for i in range(3))
        if any(z):r[k]=z
    return r

def cache_full():
    cache={}
    def cached(v,w):
        key=(id(v),id(w))
        if key not in cache:cache[key]=(v,w,full(v,w))
        return cache[key][2]
    return cached

def moment(v,n,comp=False):
    return sum(sqrt_up(Q(m.dot(k,k))**n*m.dot(z,z))*(1-m.W(k) if comp else 1) for k,z in v.items())

def dc():
    # K=2; C=I-W is supported at |k|<4.
    return sqrt_up(sum(m.dot(k,k)*(1-m.W(k))**2 for k in product(range(-3,4),repeat=3) if any(k)))

def geometry(p,h):
    # Odd imaginary solenoidal Fourier coefficients => S coefficients real symmetric;
    # each nonzero coefficient has eigenvalues +- |k| |v|/2,0.
    for v in p:
        assert all(m.dot(k,z)==0 and v.get(tuple(-x for x in k))==tuple(-x for x in z) for k,z in v.items())
    s=a.polyval([moment(v,1)/2 for v in p],h)
    H=a.polyval([moment(v,2) for v in p],h)
    gp=a.polyval([moment(v,1,True) for v in p],h)
    lam=(3*s+sqrt_up(s*s+H*H))/2
    return s,H,gp,lam

def evaluate(p,R,h,e0,U,nu,ceiling):
    s,H,gp,lam=geometry(p,h)
    nonlinear=Q(27*13**4,32)/nu**3
    A=lam-nu/2+nonlinear*ceiling**4; Ap=max(A,0)
    assert Ap*h<16
    factor=c.expupper(Ap*h)
    local=sum(x*h**(i+1)/Q(i+1) for i,x in enumerate(R))
    e=m.up(factor*(e0+local));assert e<ceiling
    P=a.polyval([a.norm(v) for v in p],h);P1=a.polyval([a.norm(v,1) for v in p],h)
    B=a.ep(p,m.V);F=a.ep(p,m.W)
    Bmin=B[0]-sum(abs(v)*h**i for i,v in enumerate(B) if i);Bmax=P*P/2
    db=(U+P)*e/2;b=Bmin-db;assert b>0
    qerr=db/b; gradU=P1+e
    C_D=dc(); rateP=(gp*P*P+nu*P1*P1)/Bmin
    # Nonlinear work via low complement, no L-infinity bound of the unknown u.
    def er(e1):
        db1=(U+P)*e1/2;q1=db1/b
        nerr=(gp*(U+P)+C_D*U*U)*e1
        verr=nu*((gradU+P1)*e1+q1*gradU**2)
        return (nerr+verr+rateP*db1)/b
    rateerr=er(e);patherr=P*a.polyval(R,h)/Bmin
    Hpoly=[x-y for x,y in zip(a.polyprod(a.diff(F),B),a.polyprod(F,a.diff(B)))]
    Hlow=Hpoly[0]+sum(min(Q(0),v)*h**i for i,v in enumerate(Hpoly) if i)
    Hhigh=Hpoly[0]+sum(max(Q(0),v)*h**i for i,v in enumerate(Hpoly) if i)
    lower=Hlow/(Bmax**2 if Hlow>=0 else Bmin**2)-patherr-rateerr
    upper=Hhigh/(Bmin**2 if Hhigh>=0 else Bmax**2)+patherr+rateerr
    intercept=slope=None
    if e0==0 and Hpoly[0]>0:
        C1=factor*sum(x*h**i/Q(i+1) for i,x in enumerate(R))
        Hslope=Hpoly[1]-sum(abs(v)*h**(i-1) for i,v in enumerate(Hpoly) if i>=2)
        if Hslope>0:
            intercept=Hpoly[0]/Bmax**2-P*R[0]/Bmin
            slope=Hslope/Bmax**2-er(C1)-P*a.polyval(R[1:],h)/Bmin
            lower=max(lower,intercept+min(Q(0),slope)*h)
    return dict(s=s,Hessian=H,low_complement_grad=gp,dc=C_D,lam=lam,A=A,local=local,window_error=e,
                q_lower=lower,q_upper=upper,q_end=a.polyval(F,h)/a.polyval(B,h),q_end_error=qerr,
                rate_error=rateerr,path_error=patherr,Bmin=b,intercept=intercept,slope=slope)

def val(x):return Q(x['rational'])
def main():
    cli=argparse.ArgumentParser();cli.add_argument('--steps',type=int,default=5);cli.add_argument('--archive',type=Path,default=HERE.parent/'DRNAS_GAMMA_CONT28'/'cont28_results.json');cli.add_argument('--out',type=Path,default=HERE/'apost30_results.json');args=cli.parse_args()
    raw=args.archive.read_bytes();assert hashlib.sha256(raw).hexdigest()=='a4526ea0d9f70c356c3f3ab672529de61a36ec2fbeaeb5ddd442f98b72279605'
    prior=json.loads(raw);nu=val(prior['nu']);tol=val(prior['tol']);h=val(prior['records'][0]['h']);u=m.initial24();U=a.norm(u);v=u;e=Q(0);ceiling=Q(1,10**6);rows=[]
    assert full(u,u)==a.full(u,u)
    for i in range(args.steps):
        start=time.monotonic();a.full=cache_full();p=c.poly(v,nu,h,tol)
        endpoint=m.add(*(m.scale(z,h**j) for j,z in enumerate(p)));new=c.prune(endpoint,0,h,tol);jump=a.norm(m.add(new,m.scale(endpoint,-1)),1)
        if i<len(prior['records']):
            old=prior['records'][i]
            assert [len(x) for x in p]==old['reference_support'] and len(new)==old['restart_support']
            B=a.ep(p,m.V);F=a.ep(p,m.W)
            assert a.polyval(F,h)/a.polyval(B,h)==val(old['q_end']) and jump==val(old['restart_jump'])
            grad=a.polyval([a.moment(z,1) for z in p],h);hess=a.polyval([a.moment(z,2) for z in p],h)
            assert val(prior['A0'])/val(old['rmin'])+grad+hess==val(old['G'])
            R=[val(x) for x in old['R']];source='archived full residual, reconstructed reference'
            if i==0:assert c.residual(p,nu)==R
        else:
            R=c.residual(p,nu);source='new full residual, no mode cut'
        rec=evaluate(p,R,h,e,U,nu,ceiling);e=m.up(rec['window_error']+jump);assert e<ceiling
        rec.update(t=(i+1)*h,source=source,carried_error=e,restart_jump=jump,support=[len(z) for z in p],R=R)
        rows.append(rec);v=new
        print(i+1,source,'s',float(rec['s']),'H',float(rec['Hessian']),'A',float(rec['A']),'err',float(e),'qdot lower',float(rec['q_lower']),'time',time.monotonic()-start,flush=True)
        args.out.write_text(json.dumps(m.encode(dict(scope='periodic mean-zero K2 V=I; full residual; rational bounds, no R3',nu=nu,h=h,ceiling=ceiling,records=rows)),indent=2))
        if rec['q_lower']<=0:break
if __name__=='__main__':main()
