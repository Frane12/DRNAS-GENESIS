"""NEMESIS targeted exact nonlinear-memory seed. Uses the existing full projected Grid,
dealiased spherical Galerkin RK4, strict stage/endpoint guard, independent padded diagnostics.
Periodic dynamics is an adversarial diagnostic, not an R^3 regularity proof."""
import argparse, csv, json, math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy import fft
import evolve as solver

SEED=[[[1,0,0],[0,-1,2],[0,-2,0]],[[1,1,0],[1,-1,-1],[-2,2,0]],[[1,0,1],[-1,3,1],[-1,-1,1]],[[1,1,1],[-2,2,0],[1,3,-4]],[[1,-1,1],[-3,-3,0],[-3,-2,1]],[[1,2,0],[4,-2,0],[-2,1,0]]]
def ac(a,b):return (a[0]+b[0],a[1]+b[1])
def mc(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(a,s):return (a[0]*s,a[1]*s)
def conj(a):return (a[0],-a[1])
def minus_i(a):return (a[1],-a[0])
def cd(k,v):
    a=(F(0),F(0))
    for j in range(3):a=ac(a,scale(v[j],k[j]))
    return a
def init_exact():
    u={}
    for k,r,i in SEED:
        k=tuple(k);v=tuple((F(a),F(b)) for a,b in zip(r,i))
        assert cd(k,v)==(0,0)
        u[k]=v;u[tuple(-x for x in k)]=tuple(conj(x) for x in v)
    return u
def exact_b(u):
    r={}
    for p,U in u.items():
        for q,V in u.items():
            k=tuple(x+y for x,y in zip(p,q)); kk=sum(x*x for x in k)
            if not kk:continue
            w=tuple(minus_i(mc(cd(q,U),v)) for v in V)
            if k not in r:r[k]=[(F(0),F(0)) for _ in range(3)]
            r[k]=[ac(x,y) for x,y in zip(r[k],w)]
    out={}
    for k,v in r.items():
        kk=sum(x*x for x in k);d=cd(k,v)
        z=tuple(ac(x,scale(d,-F(kj,kk))) for x,kj in zip(v,k))
        assert cd(k,z)==(0,0)
        if any(a!=0 or b!=0 for a,b in z):out[k]=z
    return out
def exact_P(u,b=None):
    if b is None:b=exact_b(u)
    out=F(0)
    for k,v in u.items():
        if k not in b:continue
        kk=sum(x*x for x in k)
        out+=kk*sum(mc(conj(x),y)[0] for x,y in zip(v,b[k]))
    return out
def exact_setup(case):
    u=init_exact();b=exact_b(u)
    P0=exact_P(u,b);Pb=exact_P(b)
    assert P0==0 and Pb==F(391664828,4095) and len(b)==36
    e=F(1,1000);v={k:tuple(scale(x,e) for x in z) for k,z in b.items()}
    assert not (set(v)&set(u))
    v.update(u)
    Pv=exact_P(v); assert Pv==F(7250030416601,146250000000)
    if case=='perturbed':
        Pvb=exact_P(exact_b(v));assert Pvb==F(690533097744171120971446349748268857708363329,7154608661144939383593750000000000000000)
    selected=u if case=='parity' else v
    return selected,dict(P_seed=str(P0),P_generated=str(Pb),P_perturbation=str(Pv),generated_modes=len(b),perturbation='1/1000 exact full b(seed)',P_generated_perturbed='690533097744171120971446349748268857708363329/7154608661144939383593750000000000000000',seed=SEED)
def coeff(g,u):
    v=np.zeros((3,g.n,g.n,g.n),complex)
    for k,a in u.items():v[(slice(None),)+tuple(x%g.n for x in k)]=[complex(float(x),float(y)) for x,y in a]
    return v
def run(a):
    solver.nu=a.nu
    g=solver.Grid(a.n,workers=2);cut=a.n//3-1;mask=g.k2<=cut**2;tail=g.k2>=(.8*cut)**2
    exact,certificate=exact_setup(a.case);u0=coeff(g,exact)
    assert np.max(abs(u0*(~mask)))==0
    # Verify exact original b and P(b) independently on padded mesh, all outputs.
    h=solver.Grid(fft.next_fast_len(4*cut+2),workers=2)
    odd=solver.embed(coeff(g,init_exact()),g,h);b0=h.nonlinear(odd)
    p0=solver.dot(h.k2*odd,b0);pb0=solver.dot(h.k2*b0,h.nonlinear(b0))
    assert abs(p0)<1e-8 and abs(pb0-float(F(391664828,4095)))<1e-7*float(F(391664828,4095))
    certificate.update(padded_P_seed=p0,padded_P_generated=pb0)
    u=u0.copy();E0,Z0,D0=solver.energy(u,g);lastZ=Z0;M=Z0;J=Jr=loss=0.;last_rate=0.;reason='target';rows=[];accepted=[];t0=0.
    if a.resume:
        src=np.load(a.resume);old=solver.Grid(int(src['n']),workers=2)
        assert a.n>=old.n and abs(float(src['nu'])-a.nu)<1e-15
        t0=float(src['t']);assert a.prior
        prior=json.loads(Path(a.prior).read_text());prev=prior['rows'][-1]
        assert prior['case']==a.case and abs(prior['accepted']-t0)<1e-14 and abs(prev['t']-t0)<1e-14
        assert np.max(abs(solver.embed(src['u0'],old,g)-u0))<1e-13
        u=solver.embed(src['u'],old,g)
        assert np.max(abs(u*(~mask)))<1e-13
        M=Z0*np.exp(prev['L']);lastZ=solver.energy(u,g)[1];J=prev['J'];Jr=prev['Jr'];loss=prev['E_budget']-prev['E']+E0
        assert abs(lastZ-prev['Z'])<1e-8*max(1.,lastZ)
        certificate.update(resume_time=t0,prior_J=J,prior_Jr=Jr)
    def heat(t):return np.exp(-a.nu*g.k2*t)*u0
    def tailratio(x):
        z=np.sum(abs(x)**2,axis=0)*g.k2**2
        return float(z[tail].sum()/max(z.sum(),1e-300))
    def accept(x,t):
        return np.isfinite(x).all() and tailratio(x)<=a.gate and tailratio(x-heat(t))<=a.gate
    def rhs(x):return mask*(g.nonlinear(x)-a.nu*g.k2*x)
    def rate(x):
        E,Z,D=solver.energy(x,g);P=solver.dot(g.k2*x,g.nonlinear(x));H=P-D
        return max(H,0)**2/Z**3,Z
    def row(t,step):
        w=u-heat(t);d=solver.diag(u,g,cut)
        wp=solver.embed(w,g,h);bw=h.nonlinear(wp)
        Pw=solver.dot(h.k2*wp,bw);Ew,Zw,Dw=solver.energy(wp,h)
        d.update(t=t,step=step,tail_u=tailratio(u),tail_w=tailratio(w),Ew=Ew,Zw=Zw,Dw=Dw,Pw=Pw,
                 Hw_isolated=Pw-Dw,P_initial_memory_cross=d['P']-Pw,
                 P_w_native=solver.dot(g.k2*w,g.nonlinear(w)),
                 E_budget=d['E']-E0+loss,J=J,Jr=Jr,L=float(np.log(M/Z0)))
        rows.append(d);print('MEMORY_SIGNED',json.dumps({k:d[k] for k in ('t','H','Hprime','P','Pw','Ew','Zw','tail_u','tail_w','E_budget')}),flush=True)
    t=t0;row(t0,0);last_rate=rate(u)[0];steps=int(round((a.T-t0)/a.dt));every=int(round(.001/a.dt))
    assert abs(t0+steps*a.dt-a.T)<1e-12 and every>=1
    for step in range(1,steps+1):
        dt=a.dt;newt=t0+step*dt
        if dt*cut*float(np.sum(np.sqrt(np.sum(abs(u)**2,axis=0))))>.2:reason='CFL guard';break
        k1=rhs(u);v2=u+.5*dt*k1
        if not accept(v2,t+.5*dt):reason='stage2 joint tail';break
        k2=rhs(v2);v3=u+.5*dt*k2
        if not accept(v3,t+.5*dt):reason='stage3 joint tail';break
        k3=rhs(v3);v4=u+dt*k3
        if not accept(v4,newt):reason='stage4 joint tail';break
        k4=rhs(v4);un=u+dt/6*(k1+2*k2+2*k3+k4)
        if not accept(un,newt):reason='endpoint joint tail';break
        r1,Z1=rate(un);dJ=dt*(last_rate+r1)/2;J+=dJ
        if Z1>M:
            Jr+=dJ*min(1,max(0,(Z1-M)/max(Z1-lastZ,1e-300)));M=Z1
        loss+=a.nu*dt/6*(solver.energy(u,g)[1]+2*solver.energy(v2,g)[1]+2*solver.energy(v3,g)[1]+solver.energy(v4,g)[1])
        lastZ=Z1;last_rate=r1;u=un;t=newt;accepted.append(dt)
        if step%every==0 or step==steps:row(t,step)
    if abs(rows[-1]['t']-t)>1e-13:row(t,len(accepted))
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    with (out/'ledger.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    np.savez_compressed(out/'accepted.npz',u=u,u0=u0,t=t,nu=a.nu,n=g.n,cut=cut)
    (out/'terminal.json').write_text(json.dumps(dict(case=a.case,n=g.n,cut=cut,dt=a.dt,nu=a.nu,target=a.T,accepted=t,reason=reason,resume_time=t0,
                    accepted_steps=len(accepted),gate=a.gate,certificate=certificate,rows=rows),indent=2))
    print('TERMINAL',a.case,g.n,a.dt,t,reason,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--case',choices=['parity','perturbed'],required=True);p.add_argument('--n',type=int,required=True)
    p.add_argument('--dt',type=float,required=True);p.add_argument('--T',type=float,default=.08)
    p.add_argument('--resume');p.add_argument('--prior');p.add_argument('--nu',type=float,default=.001);p.add_argument('--gate',type=float,default=1e-4);p.add_argument('--out',required=True)
    run(p.parse_args())
