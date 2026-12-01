#!/usr/bin/env python3
"""GRAND11: conditional energy-clock horizon and finite turnover diagnostics.

Exact R3 initial data; periodic numerical proxies are never R3 time certificates.
"""
import argparse,itertools,json,sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_grand10 as parent

p,geo,core,lg,require,dump,nl=parent.p,parent.geo,parent.core,parent.lg,parent.require,parent.dump,parent.nl
ROOT=Path(__file__).resolve().parents[2]
SOURCE="e9b9ada9accea4484569681b74c2a7ca7dd382db"
SCOPE="R3_INITIAL_ENERGY_CLOCK_AND_PERIODIC_SAMPLED_TURNOVER"
A=Q(p.g.AMP)

def panel():
    _,_,_,cases,_=p.prev.panel()
    profiles=p.parent.SPECS+p.FRESH
    for i,spec in enumerate(p.FRESH,len(p.parent.SPECS)):
        stats=p.parent.moments(spec)
        for q,s in itertools.product((1,4,16,128,512),(-1,1)):
            cases.append(p.fresh_jet(i,stats,q,s,"FRESH_STRESS" if q>=128 else "FRESH"))
    require(len(profiles)==6 and len(cases)==112,"frozen GRAND10 panel")
    return profiles,cases

def clock(c):
    E,Z,P,D=map(Q,(c["E"],c["Z"],c["P"],c["D"]))
    q=c["q"];s=c["sign"];nu=Q(1)
    require(E>0 and Z>0 and D>0 and P-D==Q(c["Z_dot"]),"initial balance")
    T=E/(2*nu*Z)
    # If Z(t)>=Z(0) throughout [0,T], E(T)<=0, inconsistent with Z(T)>0.
    # This applies ONLY when the smooth unforced solution exists through T.
    require(2*nu*Z*T==E and E-2*nu*Z*(2*T)<0,"energy horizon replay")
    return dict(profile=c["profile"],q=q,sign=s,group=c["group"],
        E=str(E),Z=str(Z),Z_dot=str(P-D),initial_growth=P>D,
        physical_T_star=str(T),advective_tau_star=str(A*q**5*T),
        remaining_if_nondecaying_at_T=str(E-2*nu*Z*T),
        smooth_existence_through_T="UNPROVED",universal_regularity="UNKNOWN")

def replay_clock(c,r):
    require(r==clock(c),"energy horizon tamper")
    t=Q(r["physical_T_star"]);E=Q(c["E"]);Z=Q(c["Z"])
    require(t>0 and t*Z==E/2 and Q(r["advective_tau_star"])/(A*c["q"]**5)==t,"independent horizon")
    return True

def budgets(out,profiles,cases):
    rows=[clock(c) for c in cases]
    dump(out/"candidates.json",dict(source=SOURCE,scope=SCOPE,rows=rows))
    data=json.loads((out/"candidates.json").read_text())["rows"]
    for c,r in zip(cases,data):replay_clock(c,r)
    positive={i+1 for i,r in enumerate(data) if r["initial_growth"]}
    require(len(positive)==44,"GRAND10 growth-count regression")
    invalid={i+1 for i,r in enumerate(data) if Q(r["physical_T_star"])<=0 or Q(r["remaining_if_nondecaying_at_T"])!=0}
    require(not invalid,"bad time horizon")
    receipts={"growing_initial_jets":core.native(out,"growing_initial_jets",data,positive,"SAT"),
              "invalid_horizon":core.native(out,"invalid_horizon",data,invalid,"UNSAT")}
    for field in ("physical_T_star","advective_tau_star","Z_dot"):
        bad=dict(data[0]);bad[field]=str(Q(bad[field])+1)
        try:replay_clock(cases[0],bad)
        except ValueError:pass
        else:raise ValueError("altered energy horizon accepted")
    summary=dict(scope=SCOPE,mode="exact_budget",cases=len(data),initial_growth=len(positive),
        conditional_only=True,smallest_T_star=str(min(Q(r["physical_T_star"]) for r in data)),
        largest_T_star=str(max(Q(r["physical_T_star"]) for r in data)),
        smallest_tau_star=str(min(Q(r["advective_tau_star"]) for r in data)),
        largest_tau_star=str(max(Q(r["advective_tau_star"]) for r in data)),
        tamper_controls=3,decisions=receipts,universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    return summary

def pressure_interval(spec):
    R,G=parent.fields(spec);D,C,digest=parent.correlation(R,G)
    r2=p.inner(R,R);g2=p.inner(G,G);M,e=nl.root_cap(r2*g2)
    nl.check_root(r2*g2,M,e)
    stages=[parent.bound(parent.integrate(D,C,N),M,N) for N in parent.ORDERS]
    lo=max(Q(s["lower"]) for s in stages);hi=min(Q(s["upper"]) for s in stages)
    require(lo<=hi,"inconsistent exact initial pressure")
    return lo,hi,digest

def simulate(spec,sign,mu,N,L,H,T,expected):
    import numpy as np
    from scipy.fft import rfftn,irfftn
    x=np.arange(N)*L/N-L/2; axes=(1,2,3)
    factors={}
    def factor(k):
        if k not in factors:
            factors[k]=np.where(abs(x)<=1,np.polynomial.polynomial.polyval(x,geo.poly(*k)),0.)
        return factors[k]
    u=np.zeros((3,N,N,N),dtype=float)
    for i,terms in enumerate(geo.field(spec)):
        for (a,b,c),v in terms.items():
            u[i]+=sign*float(v)*factor(a)[:,None,None]*factor(b)[None,:,None]*factor(c)[None,None,:]
    j=np.rint(np.fft.fftfreq(N)*N).astype(int);jr=np.arange(N//2+1)
    J=np.array(np.meshgrid(j,j,jr,indexing="ij"))
    K=(2*np.pi/L)*J;K2=np.sum(K*K,axis=0);cut=(N-1)//3
    mask=np.max(abs(J),axis=0)<=cut
    inv=np.divide(1.,K2,out=np.zeros_like(K2),where=K2>0)
    weight=np.full(N//2+1,2.);weight[0]=weight[-1]=1.
    weight=weight[None,None,:];vol=L**3
    def fft(a):return rfftn(a,axes=axes,norm="forward",workers=1)
    def back(a):return irfftn(a,s=(N,N,N),axes=axes,norm="forward",workers=1)
    def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def project(h):
        r=(h-K*np.sum(K*h,axis=0)*inv)*mask
        r[:,0,0,0]=0
        return r
    def vorticity(h):return 1j*cross(K,h)
    def nonlinear(h):
        a=back(h);w=back(vorticity(h))
        n=project(fft(cross(a,w)))
        return n,float(np.max(np.sqrt(np.sum(a*a,axis=0))))
    def rhs(h):return nonlinear(h)[0]-mu*K2*h
    h=project(fft(u))
    # Independent periodic pressure contraction: -int G*p, G=tr((grad omega)^2).
    # All products are projected in this finite periodic diagnostic.
    def source(h):
        grad=np.stack([back(1j*K[j]*h) for j in range(3)],axis=1)
        return np.einsum("ij...,ji...->...",grad,grad,optimize=True)
    R=source(h);G=source(vorticity(h))
    Rh=rfftn(R,norm="forward",workers=1)*mask
    Gh=rfftn(G,norm="forward",workers=1)*mask
    pressure=-vol*float(np.sum(weight*(Gh.conj()*Rh).real*inv))
    del R,G,Rh,Gh,u
    def measure(t,h):
        n,speed=nonlinear(h)
        e=weight*np.sum(abs(h)**2,axis=0);tr=weight*np.sum((h.conj()*n).real,axis=0)
        E=vol*float(e.sum())/2;Z=vol*float((K2*e).sum())/2
        P=vol*float((K2*tr).sum());D=mu*vol*float((K2*K2*e).sum())
        defect=vol*float(tr.sum())
        div=float(np.max(abs(np.sum(K*h,axis=0))))
        tail=float((K2*e)[np.max(abs(J),axis=0)>=0.8*cut].sum()/max(1e-300,(K2*e).sum()))
        require(np.isfinite([E,Z,P,D,defect,div,tail]).all() and E>0 and Z>0,"invalid finite trajectory")
        require(abs(defect)<1e-8*max(1.,E,abs(P)) and div<1e-8,"projection or energy cancellation")
        return [t,E,Z,P,D,P-D,defect,div,tail],n,speed
    samples=np.linspace(0,T,257);row,n,speed=measure(0.,h);rows=[row]
    step=0;t=0.;kmax=float(K2[mask].max())
    for target in samples[1:]:
        while target-t>1e-13:
            dt=min(1/H,target-t,.3*(L/N)/max(speed,1e-12),.4/(mu*kmax))
            require(dt>1e-12 and step<12000,"finite solver resource/CFL limit")
            a=n-mu*K2*h;b=rhs(project(h+dt*a/2));c=rhs(project(h+dt*b/2));d=rhs(project(h+dt*c))
            h=project(h+dt*(a+2*b+2*c+d)/6);step+=1;t+=dt
            n,speed=nonlinear(h)
        t=float(target);row,n,speed=measure(t,h);rows.append(row)
    r=np.asarray(rows)
    E0,Z0=r[0,1:3]
    energy_error=abs(r[-1,1]-E0+2*mu*np.trapezoid(r[:,2],r[:,0]))/E0
    enstrophy_error=abs(r[-1,2]-Z0-np.trapezoid(r[:,5],r[:,0]))/Z0
    positive=None;bracket=None
    for i,y in enumerate(r[:,5]):
        if y>0:positive=i
        elif y<0 and positive is not None:
            bracket=[float(r[positive,0]),float(r[i,0])];break
    err={k:abs(float(a)-float(b))/max(1e-12,abs(float(b)))
         for k,a,b in zip(("E","Z","P","D"),r[0,1:5],expected)}
    report=dict(N=N,L=L,H=H,steps=step,initial=r[0].tolist(),final=r[-1].tolist(),
        pressure_pair_periodic=pressure,initial_relative_errors=err,
        peak_Z=float(r[:,2].max()),peak_Z_time=float(r[r[:,2].argmax(),0]),
        first_sampled_positive_to_negative_bracket=bracket,max_tail_fraction=float(r[:,8].max()),
        energy_balance_error=float(energy_error),enstrophy_balance_error=float(enstrophy_error))
    return r,report

def numerical(out,profiles,cases,i):
    import numpy as np
    spec=profiles[i];pool=[c for c in cases if c["profile"]==i]
    growing=[c for c in pool if Q(c["Z_dot"])>0]
    c=min(growing or pool,key=lambda c:(c["q"],c["sign"]))
    q=c["q"];sign=c["sign"];mu=float(1/(A*q))
    E,Z,P,D,_=geo.stats(spec)
    expected=[float(E),float(Z),float(sign*P),float(D/(A*q))]
    require((sign*P-D/(A*q)>0)==(Q(c["Z_dot"])>0),"scaled initial growth")
    lo,hi,digest=pressure_interval(spec)
    variants=((48,4.,128),(48,4.,256),(64,4.,256),(96,6.,256))
    reports=[];trajectories=[];T=2.
    for N,L,H in variants:
        r,s=simulate(spec,sign,mu,N,L,H,T,expected)
        s["initial_pressure_sign_match"]=(lo>0 and s["pressure_pair_periodic"]>0) or (hi<0 and s["pressure_pair_periodic"]<0)
        center=float((lo+hi)/2)
        s["initial_pressure_relative_error"]=abs(s["pressure_pair_periodic"]-center)/max(1e-12,abs(center))
        s["numerical_quality"]=max(s["initial_relative_errors"].values())<=.03 and s["initial_pressure_sign_match"] and s["initial_pressure_relative_error"]<=.05 and s["max_tail_fraction"]<=.03 and s["energy_balance_error"]<=.005 and s["enstrophy_balance_error"]<=.02
        reports.append(s);trajectories.append(r)
        np.savetxt(out/f"trajectory_N{N}_L{L:g}_H{H}.csv",r,delimiter=",",comments="",header="tau,E,Z,P,muD,net,nonlinear_energy_defect,divergence,tail_fraction")
        print("NS_GRAND11_TRAJECTORY",json.dumps(s),flush=True)
    def difference(a,b):
        return {k:float(np.max(abs(a[:,j]-b[:,j]))/max(1e-12,float(np.max(abs(b[:,j])))))
                for k,j in (("E",1),("Z",2),("net",5))}
    comparisons={"time":difference(trajectories[0],trajectories[1]),"space":difference(trajectories[1],trajectories[2]),"box":difference(trajectories[2],trajectories[3])}
    brackets=[s["first_sampled_positive_to_negative_bracket"] for s in reports]
    all_cross=all(b is not None for b in brackets)
    agreement=all(max(v.values())<=.05 for v in comparisons.values())
    confirmed=bool(Q(c["Z_dot"])>0 and all_cross and agreement and all(s["numerical_quality"] for s in reports)
                   and max(b[1] for b in brackets)-min(b[0] for b in brackets)<=.1)
    for s in reports:s["sampled_crossing"]=s["first_sampled_positive_to_negative_bracket"] is not None
    dump(out/"candidates.json",dict(source=SOURCE,scope=SCOPE,rows=reports))
    saved=json.loads((out/"candidates.json").read_text())["rows"]
    require(saved==reports,"numeric archive drift")
    pool={j+1 for j,s in enumerate(saved) if s["sampled_crossing"] and s["numerical_quality"]}
    receipts={"qualified_sampled_crossing":core.native(out,"qualified_sampled_crossing",saved,pool,"SAT" if pool else "UNSAT"),
              "negative_control":core.native(out,"negative_control",saved,set(),"UNSAT")}
    return dict(scope=SCOPE,mode="numerical_periodic_proxy",profile=i,q=q,sign=sign,mu=mu,T=T,
        clock=clock(c),exact_initial_pressure=dict(lower=str(lo),upper=str(hi),correlation_sha256=digest),
        comparisons=comparisons,rows=reports,verdict="REFINED_SAMPLED_TURNOVER" if confirmed else "UNKNOWN",
        decisions=receipts,universal_regularity="UNKNOWN",registered_nhc_certificate=False)

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--profile",type=int,choices=(0,1,4,5))
    a=ap.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    profiles,cases=panel()
    summary=budgets(out,profiles,cases) if a.profile is None else numerical(out,profiles,cases,a.profile)
    dump(out/"summary.json",summary)
    print("NS_GRAND11_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
