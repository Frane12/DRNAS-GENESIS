#!/usr/bin/env python3
"""ORCH04: signed spectral feedback on the exact ORCH03 two-shell datum.
Native CORE gates exact conditional inequalities and sampled event selection.
Numerical Galerkin diagnostics are NOT certified continuous PDE bounds.
"""
import argparse,json,math,sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.fft import fftn,ifftn
import ns_sat_cross_theory02 as ct
import ns_sat_realizability03 as ex

def initial_exact(scale,case):
    if case=="shear":
        return (ex.times(ex.sin(1),16*scale),{}, {})
    return ex.vmul(next(u for name,u,_,_ in ex.witness_fields() if name=="two_shell"),scale)

def budget_theory(out,u,seconds):
    r=ct.row;eq=ct.eq
    high=ex.filtered(u,2)
    eh0=ex.inner(high,high)/2
    e0=ex.inner(u,u)/2
    el0=e0-eh0
    # e,el,eh are changes across a regular time interval; f and d are integrals.
    # Fixed Fourier partition is exhaustive; final energies are nonnegative.
    b=(eq(e=1,el=-1,eh=-1)+eq(el=1,fl=-1,dl=1)+eq(eh=1,fh=-1,dh=1)
       +eq(fl=1,fh=1)+[r(dl=1),r(dh=1),r(el=1,constant=el0),r(eh=1,constant=eh0)]
       +eq(fh=1,jp=-1,im=1)+[r(jp=1),r(im=1)])
    tests=[
      ("net_high_transfer_exceeds_low_reservoir", [r(True,fh=1,dl=1,constant=-el0)],"UNSAT"),
      ("total_dissipation_exceeds_initial_energy", [r(True,dl=1,dh=1,constant=-e0)],"UNSAT"),
      ("high_energy_gain_exceeds_initial_low_energy", [r(True,eh=1,constant=-el0)],"UNSAT"),
      ("large_positive_negative_transfer_with_zero_net",eq(fh=1)+[r(True,jp=1,constant=-e0)],"SAT"),
    ]
    rows=[ex.conditional(out,name,b,query,want,seconds) for name,query,want in tests]
    return {"E0":str(e0),"EL0":str(el0),"EH0":str(eh0),"tests":rows,
      "scope":"conditional exact time-integrated energy budgets; no control of positive transfer from signed transfer alone"}

def run(n,dt,T,s,case):
    x=np.arange(n)*2*np.pi/n
    X,Y,Z=np.meshgrid(x,x,x,indexing="ij")
    k=np.rint(np.fft.fftfreq(n)*n).astype(int)
    K=np.array(np.meshgrid(k,k,k,indexing="ij"))
    q=np.sum(K*K,axis=0);km=np.max(abs(K),axis=0);cut=(n-1)//3
    mask=(km<=cut)&(q>0);hi=(q>=2)&mask
    inv=np.divide(1.,q,out=np.zeros_like(q,dtype=float),where=q>0)
    ax=(1,2,3)
    ft=lambda a:fftn(a,axes=ax,norm="forward")
    it=lambda a:ifftn(a,axes=ax,norm="forward").real
    cross=lambda a,b:np.cross(a,b,axisa=0,axisb=0,axisc=0)
    proj=lambda h:(h-K*np.sum(K*h,axis=0)*inv)*mask
    inner=lambda a,b:float(np.sum((a.conj()*b).real))
    if case=="shear":
        u=np.array([16*np.sin(Y),np.zeros_like(X),np.zeros_like(X)])
    else:
        u=np.array([16*np.sin(Y)+np.sin(Z),np.zeros_like(X),
                    16*np.sin(X)-16*np.sin(Y)*np.cos(X)])
    h=proj(ft(s*u));h0=h.copy()
    def rhs(h):
        w=1j*cross(K,h)
        b=proj(ft(cross(it(h),it(w))))
        D=inner(h,q*h);P=inner(q*h,b);DZ=inner(q*h,q*h)
        FH=inner(h*hi,b);DH=inner(h*hi,q*h)
        bud=np.array([D,P,DZ,FH,DH,max(FH,0.),max(-FH,0.),
                      max(FH-DH,0.),max(DH-FH,0.)])
        return b-q*h,bud,b
    def diag(t,h,budget):
        _,bb,b=rhs(h)
        E=inner(h,h)/2;Z=inner(h,q*h)/2;EH=inner(h*hi,h)/2
        w=it(1j*cross(K,h))
        peak=float(np.sqrt(np.sum(w*w,axis=0)).max())
        D,P,DZ,FH,DH=bb[:5]
        return dict(t=t,E=E,Z=Z,EH=EH,EL=E-EH,omega_max=peak,E_dot=-D,Z_dot=P-DZ,
           EH_dot=FH-DH,FH=FH,DH=DH,P=P,DZ=DZ,
           nonlinear_energy_error=abs(inner(h,b)),
           div=float(np.max(abs(np.sum(K*h,axis=0)))),
           tail_enstrophy_fraction=inner(h*(km>max(1,cut-2)),q*h)/max(2*Z,1e-300),
           integral_D=float(budget[0]),integral_P=float(budget[1]),integral_DZ=float(budget[2]),
           integral_FH=float(budget[3]),integral_DH=float(budget[4]),
           integral_FH_pos=float(budget[5]),integral_FH_neg=float(budget[6]),
           integral_net_high_gain_pos=float(budget[7]),integral_net_high_gain_neg=float(budget[8]))
    targets=np.linspace(0,T,round(T/.005)+1)
    t=0.;budget=np.zeros(9);rows=[diag(t,h,budget)]
    for target in targets[1:]:
        while t<target-1e-13:
            d=min(dt,target-t)
            a,ba,_=rhs(h);b,bb,_=rhs(h+d*a/2)
            c,bc,_=rhs(h+d*b/2);e,be,_=rhs(h+d*c)
            h=proj(h+d*(a+2*b+2*c+e)/6)
            budget+=d*(ba+2*bb+2*bc+be)/6
            t+=d
            assert np.all(np.isfinite(h)), "unstable numerical step"
        rows.append(diag(float(target),h,budget))
    initial=rows[0];E0=initial["E"];Z0=initial["Z"];EH0=initial["EH"];EL0=initial["EL"]
    for row in rows:
        row["energy_balance_error"]=abs(row["E"]-E0+row["integral_D"])
        row["enstrophy_balance_error"]=abs(row["Z"]-Z0-row["integral_P"]+row["integral_DZ"])
        row["high_balance_error"]=abs(row["EH"]-EH0-row["integral_FH"]+row["integral_DH"])
        row["low_reservoir_slack"]=EL0-row["integral_FH"]-row["integral_D"]+row["integral_DH"]
    errors={
     "energy":max(r["energy_balance_error"] for r in rows)/max(1,E0),
     "enstrophy":max(r["enstrophy_balance_error"] for r in rows)/max(1,Z0),
     "high":max(r["high_balance_error"] for r in rows)/max(1,E0)}
    assert max(errors.values())<.001,errors
    assert max(r["nonlinear_energy_error"]/max(1.,abs(r["P"]),r["DZ"]) for r in rows)<1e-8
    assert max(r["div"] for r in rows)<1e-8
    assert min(r["low_reservoir_slack"] for r in rows)>-1e-3*max(1,E0)
    if case=="shear":
        assert np.max(abs(h-h0*np.exp(-T)))<1e-7
    return rows,errors

def sign_events(rows,key):
    # Numerical sample sign with tolerance; brackets are NOT rigorous root isolation.
    def sign(r):
        tol=1e-8*max(1.,abs(r["FH"]),r["DH"],abs(r["P"]),r["DZ"])
        return 1 if r[key]>tol else (-1 if r[key]<-tol else 0)
    signs=[sign(r) for r in rows];nz=[(i,x) for i,x in enumerate(signs) if x]
    transitions=[{"from":a,"to":b,"sample_bracket":[rows[i]["t"],rows[j]["t"]]}
                 for (i,a),(j,b) in zip(nz,nz[1:]) if a!=b]
    return signs,transitions

def sampled_native(out,rows,seconds):
    n=len(rows)
    # This encodes only the recorded sample table. No continuous claim is made.
    result=[]
    for key in ("FH","EH_dot","Z_dot"):
        signs,transitions=sign_events(rows,key)
        for name,indices in (
          ("positive",[i+1 for i,s in enumerate(signs) if s==1]),
          ("negative",[i+1 for i,s in enumerate(signs) if s==-1])):
            allowed=set(indices)
            # At-least-one selection is sufficient: every nonmatching row is blocked.
            clauses=[list(range(1,n+1))]+[[-i] for i in range(1,n+1) if i not in allowed]
            raw,cert,hashes=ex.core(out,key+"_"+name,n,clauses,seconds)
            assert (raw["status"]=="SAT")==bool(indices)
            witness=None
            if indices:
                selected=[int(x) for x in cert.read_text().split()[1:] if x!="v" and int(x)>0]
                assert selected and all(i in allowed for i in selected)
                witness=rows[selected[0]-1]["t"]
            result.append(dict(quantity=key,sign=name,verdict=raw["status"]+"_SAMPLED",
                witness_time=witness,samples=len(indices),**hashes))
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--scale",required=True);p.add_argument("--case",choices=("two_shell","shear"),default="two_shell")
    p.add_argument("--N",type=int,required=True);p.add_argument("--H",type=int,required=True)
    p.add_argument("--T",type=float,default=.6);p.add_argument("--seconds",type=float,default=10)
    a=p.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    scale=F(a.scale);assert scale and a.N>=24 and a.H>=1000 and a.T>0
    u=initial_exact(scale,a.case);exact=ex.audit(u)
    if a.case=="two_shell":
        assert F(exact["E_dot"])==-F(769,2)*scale**2
        assert F(exact["EH_dot"])==1024*scale**3-128*scale**2
        assert F(exact["Z_dot"])==1024*scale**3-F(1025,2)*scale**2
    theory=budget_theory(out,u,a.seconds)
    rows,errors=run(a.N,1/a.H,a.T,float(scale),a.case)
    for k in ("E_dot","Z_dot","EH_dot","FH","DH"):
        source={"FH":"high_transfer","DH":"high_dissipation"}.get(k,k)
        target=float(F(exact[source]));assert abs(rows[0][k]-target)<1e-8*max(1,abs(target)),(k,rows[0][k],target)
    native=sampled_native(out,rows,a.seconds)
    events={k:sign_events(rows,k)[1] for k in ("FH","EH_dot","Z_dot")}
    peaks={k:{"t":max(rows,key=lambda r:r[k])["t"],"value":max(r[k] for r in rows)}
           for k in ("EH","Z","omega_max")}
    last=rows[-1]
    result={"case":a.case,"scale":str(scale),"N":a.N,"H":a.H,"T":a.T,"exact_initial":exact,
       "conditional_theory":theory,"sampled_native":native,"sampled_sign_transitions":events,
       "sampled_peaks":peaks,"initial":rows[0],"last":last,"relative_balance_errors":errors,
       "max_tail_fraction":max(r["tail_enstrophy_fraction"] for r in rows),
       "scope":"finite dealiased numerical trajectory, exact initial jet, conditional integrated energy bounds",
       "universal_regularity":"UNKNOWN","registered_nhc_certificate":False}
    ct.dump(out/"trajectory.json",rows);ct.dump(out/"summary.json",result)
    print("NS_ORCH04_SUMMARY",json.dumps({k:v for k,v in result.items() if k not in ("exact_initial","conditional_theory","sampled_native")},allow_nan=False),flush=True)
    for row in theory["tests"]:print("NS_ORCH04_CONDITIONAL",json.dumps(row),flush=True)
    for row in native:print("NS_ORCH04_SAMPLED",json.dumps(row),flush=True)
if __name__=="__main__":main()
