"""Helical critical-power audit: finite rational checks and sampled periodic Galerkin evolution."""
import numpy as np, json, random
from fractions import Fraction as Q
from pathlib import Path
from modal_audit import Grid, ip, fft, ifft
from shell_audit import dense
from critical_audit import diagnose as radial

def split(g,v):
    r=np.sqrt(g.s);inv=np.divide(1,r,out=np.zeros_like(r),where=r>0)
    cv=g.curl(v)*inv[...,None]
    return .5*(v+cv),.5*(v-cv)

def shape(g,seed,ratio):
    p,m=split(g,dense(g,seed));a=p/np.sqrt(ip(p,p))+ratio*m/np.sqrt(ip(m,m))
    return a/np.sqrt(ip(a,a))

def exact():
    rng=random.Random(49251)
    for _ in range(2500):
        bp,bm,kp,km=[Q(rng.randrange(1,100),rng.randrange(1,31)) for i in range(4)]
        j2=min(2*bp*kp,2*bm*km)*Q(rng.randrange(0,101),100)
        H=kp*km/(kp+km);nu=Q(rng.randrange(1,21),100)
        assert 4*j2<=8*(bp+bm)*H and 4*H<=kp+km
        assert (nu*(bp+bm)+2*H/nu)**2>=4*j2
    return 2500

def diag(g,u,nu):
    p=Grid(2*g.n);v=g.pad(u,p);vp,vm=split(p,v);wp=p.curl(vp);wm=p.curl(vm);r=np.sqrt(p.s);rr=r[...,None];inv=np.divide(1,r,out=np.zeros_like(r),where=r>0)
    fplus=p.proj(fft(np.cross(ifft(v),ifft(wm))))
    fminus=p.proj(fft(np.cross(ifft(v),ifft(wp))))
    full=p.N(v);P=ip(rr*v,full);B=ip((r**3)[...,None]*v,v)/2
    Jp=ip(rr*vp,fplus);Jm=ip(rr*vm,fminus)
    Jdirect=float(np.mean(np.sum(ifft(wp)*np.cross(ifft(v),ifft(wm)),axis=-1)))
    Bs=[ip((r**3)[...,None]*a,a)/2 for a in (vp,vm)]
    Zs=[ip(p.A(a),a)/2 for a in (vp,vm)]
    Cs=[ip(rr*a,a)/2 for a in (vp,vm)]
    kcross=[];works=[];s=p.s.ravel();rad=np.sqrt(np.arange(s.max()+1))
    for a,f in [(vp,fplus),(vm,fminus)]:
        mass=np.bincount(s,weights=np.sum(abs(a)**2,axis=-1).ravel(),minlength=len(rad))
        j=np.bincount(s,weights=np.sum((a.conj()*f).real,axis=-1).ravel(),minlength=len(rad));w=rad*mass
        kcross.append(float(np.sum(np.divide(np.maximum(j,0)**2,w,out=np.zeros_like(j),where=w>0))))
        works.append(float(np.dot(rad,j)))
    kp,km=kcross;harm=kp*km/(kp+km) if kp+km>0 else 0.;cap=4*harm
    fullcap=ip(full*inv[...,None],full);old=radial(g,u,nu)['positive']
    scale=max(1.,abs(P),B,cap,fullcap)
    errs=dict(power=max(abs(P-2*Jp),abs(P-2*Jm),abs(P-2*Jdirect),abs(Jp-works[0]),abs(Jm-works[1])),helicity=abs(ip(p.curl(v),full)),energy=abs(ip(v,full)),partition=max(abs(B-sum(Bs)),abs(ip(v,v)-ip(vp,vp)-ip(vm,vm))),Cauchy=max(0.,max(P,0)**2-8*B*harm),Young=max(0.,P-nu*B-cap/(2*nu)))
    assert max(errs.values())<1e-10*scale**2,errs
    return dict(P=P,Jp=Jp,Jm=Jm,C=sum(Cs),B=B,Bp=Bs[0],Bm=Bs[1],Zmin=min(Zs),Cprime=P-2*nu*B,Kcross=kcross,helical_capacity=cap,full_capacity=fullcap,old_radial_capacity=old,combined_capacity=min(old,cap),ratio_full=cap/fullcap if fullcap else 0.,ratio_old=cap/old if old else None,errs=errs)

def run(n,seed,ratio,nu,dt,T=.02):
    g=Grid(n);u=shape(g,seed,ratio);steps=round(T/dt);rows=[]
    for i in range(steps+1):
        if i in (0,steps):
            d=diag(g,u,nu);d['t']=i*dt;rows.append(d)
        if i<steps:u=g.rk(u,nu,dt)
    return dict(n=n,seed=seed,ratio=ratio,nu=nu,dt=dt,T=T,rows=rows)
if __name__=='__main__':
    count=exact();print('EXACT',count,flush=True);cases=[]
    for seed,ratio,nu in [(49251,1.,.01),(49252,.15,.005),(49253,0.,.005)]:
        for n,dt in [(24,.005),(32,.005),(32,.0025)]:
            a=run(n,seed,ratio,nu,dt);cases.append(a)
            print('CASE',seed,ratio,n,dt,[(x['t'],x['P'],x['ratio_full'],x['ratio_old'],x['Zmin']) for x in a['rows']],flush=True)
    out=dict(scope='periodic Galerkin RK4, sampled full quadratic operator on padded grid; rational abstract algebra; not native CORE or R3 certification',exact_cases=count,cases=cases)
    Path(__file__).with_name('helical_results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
