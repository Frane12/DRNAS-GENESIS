"""Radial signed critical-energy transfer: exact finite algebra and numerical T3 controls."""
from fractions import Fraction as Q
import random, json
from pathlib import Path
import numpy as np
from modal_audit import Grid, ip, init
from shell_audit import dense

def exact():
    rng=random.Random(49249); cases=0
    for _ in range(1500):
        n=rng.randrange(2,12)
        r=sorted(rng.sample(range(1,40),n));m=[Q(rng.randrange(1,50),rng.randrange(1,20)) for _ in r]
        j=[Q(rng.randrange(-40,41),rng.randrange(1,15)) for _ in r[:-1]];j.append(-sum(j))
        nu=Q(rng.randrange(1,10),rng.randrange(1,100));C=sum(x*y for x,y in zip(r,m))/2;Z=sum(x*x*y for x,y in zip(r,m))/2;B=sum(x**3*y for x,y in zip(r,m))/2
        lam=Z/C;work=[(x-lam)*y for x,y in zip(r,j)]; jp=[y if w>0 else Q(0) for y,w in zip(j,work)]
        kp=sum(y*y/(x*z) for x,y,z in zip(r,jp,m));ks=sum(y*y/(x*z) for x,y,z in zip(r,j,m));loss=sum(max(-w,0) for w in work)
        sq=sum(nu*x*z*(x-lam-y/(2*nu*x*z))**2 for x,y,z in zip(r,jp,m))
        cp=sum(x*y for x,y in zip(r,j))-2*nu*B
        assert cp+2*nu*Z*Z/C+sq+loss==kp/(4*nu)
        assert cp+nu*B+nu*Z*Z/C+loss<=kp/(2*nu)
        assert 0<=kp<=ks and Z*Z<=C*B
        cases+=1
    return cases

def diagnose(g,u,nu):
    p=Grid(2*g.n);v=g.pad(u,p);N=p.N(v);r=np.sqrt(p.s);rr=r[...,None];inv=np.divide(1,r,out=np.zeros_like(r),where=r>0)
    e=np.sum(abs(v)**2,axis=-1); w=np.sum((v.conj()*N).real,axis=-1); nn=np.sum(abs(N)**2,axis=-1)
    s=p.s.ravel();mass=np.bincount(s,weights=e.ravel());j=np.bincount(s,weights=w.ravel(),minlength=len(mass));rad=np.sqrt(np.arange(len(mass)))
    C=np.dot(rad,mass)/2;Z=np.dot(rad**2,mass)/2;B=np.dot(rad**3,mass)/2;lam=Z/C
    weights=rad*mass;valid=weights>0
    work=(rad-lam)*j;jp=np.where(work>0,j,0.);loss=float(np.maximum(-work,0).sum())
    kp=float(np.sum(np.divide(jp**2,weights,out=np.zeros_like(jp),where=valid)))
    ks=float(np.sum(np.divide(j**2,weights,out=np.zeros_like(j),where=valid)))
    km=float(np.sum(np.divide(w*w,e,out=np.zeros_like(w),where=e>0)*inv));kf=float(np.sum(nn*inv))
    a=np.divide(jp,2*nu*weights,out=np.zeros_like(jp),where=valid)
    sq=float(nu*np.dot(weights,(rad-lam-a)**2));cp=ip(rr*v,N)-2*nu*B
    errs=dict(identity=abs(cp+2*nu*Z*Z/C+sq+loss-kp/(4*nu)),energy=abs(j.sum()),critical_work=abs(ip(rr*v,N)-np.dot(rad,j)),ordering=max(0.,kp-ks,ks-km,km-kf),inequality=max(0.,cp+nu*B+nu*Z*Z/C+loss-kp/(2*nu)))
    assert max(errs.values())<1e-10*max(1.,kf,abs(cp),sq),errs
    return dict(C=C,Z=Z,B=B,lambda_=lam,Cprime=cp,full=kf,modal=km,shell=ks,positive=kp,return_work=loss,ratio=kp/kf if kf>0 else 0.,errs=errs)

def run(n,seed,nu,dt,kind,T=.04):
    g=Grid(n);u=(dense if kind=='dense' else init)(g,seed);steps=round(T/dt);rows=[]
    for i in range(steps+1):
        if i in (0,steps//2,steps):
            v=diagnose(g,u,nu);v['t']=i*dt;rows.append(v)
        if i<steps:u=g.rk(u,nu,dt)
    return dict(n=n,seed=seed,nu=nu,dt=dt,T=T,kind=kind,rows=rows)
if __name__=='__main__':
    count=exact(); print('EXACT',count,flush=True)
    cases=[]
    for seed,nu,kind in [(49201,.02,'sparse'),(49202,.005,'dense'),(49203,.002,'dense')]:
        for n,dt in [(24,.005),(32,.005),(32,.0025)]:
            c=run(n,seed,nu,dt,kind);cases.append(c);print('CASE',seed,n,dt,[(r['t'],round(r['ratio'],8),round(r['Cprime'],8)) for r in c['rows']],flush=True)
    out=dict(scope='exact rational finite shell algebra and sampled periodic Fourier-Galerkin numerical audit; not native CORE or continuum certificate',exact_cases=count,cases=cases)
    Path(__file__).with_name('critical_results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
