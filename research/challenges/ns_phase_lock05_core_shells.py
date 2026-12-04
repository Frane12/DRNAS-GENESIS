#!/usr/bin/env python3
"""PHASE-LOCK05: dyadic core shell feeding, pressure/radial velocity covariance.
Numerics are finite periodic diagnostics only. Analytic implications conditional.
"""
import argparse,json,math
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from scipy.special import erf
import ns_phase_lock04_continuum_gap as parent
p=parent.p
EDGES=np.array([0.,1.5/32,1.5/16,1.5/8,1.5/4,1.5/2,1.5])
SCOPE="T3_FIXED_CENTER_DYADIC_EMPIRICAL_ONLY"

def audit():
    # Finite-dimensional exact fixtures for shell Cauchy and Young.
    # Actual continuum cancellation follows from div u=0 on every sphere,
    # not from a discrete shell average; no radial quadrature assumed exact.
    n=0
    for v in [(1,-1,0),(2,-3,1),(-4,1,3),(0,0,0)]:
        for B in [(3,1,2),(-2,4,0),(5,5,5)]:
            f=sum(Q(a*b) for a,b in zip(v,B))
            R=sum(Q(a*a) for a in v)
            for shift in (-19,0,5):
                b=[Q(x+shift) for x in B]
                assert sum(Q(a)*x for a,x in zip(v,b))==f
                mean=sum(b)/3
                A=sum((x-mean)**2 for x in b)
                assert f*f<=R*A
                D=R/2+1
                P=max(f,0)**2/(2*D)
                for theta in (Q(1,4),Q(1,2),Q(3,4)):
                    assert max(f,0)<=theta*D+P/(2*theta)
                    n+=1
    # Loss allocation on distinct shells: P=sum F_i+^2/(2D_i).
    for F in [(1,-2,3),(-1,-1,0),(4,7,-8)]:
        for D in [(1,2,3),(3,1,5)]:
            P=sum((Q(max(f,0)**2,2*d) for f,d in zip(F,D)),Q(0))
            assert max(sum(F),0)**2<=2*sum(D)*P
            assert max(sum(F),0)<=Q(sum(D),2)+P
            n+=1
    # A positive flux scales cubically in amplitude, losses quadratically.
    # No universal instantaneous gap follows merely from the weight identity.
    for a in (1,2,10,100):
        F=Q(a**3); S=Q(2*a*a)
        assert F/S==Q(a,2)
        n+=1
    return dict(scope="CONDITIONAL_R3_SHELL_ALGEBRA_ONLY",fixtures=n,
                pressure_gauge="exact spherical cancellation for smooth divergence-free fields",
                sufficient_condition="integral P_core <= C+(1-eta)*integral J, 0<eta<=1/2",
                outside_fixed_radius="finite by global energy and L3 space-time interpolation; analytic review pending",
                scalar_amplitude_control="not a PDE trajectory",
                uniform_core_bound="UNKNOWN",independent_review="PENDING",universal_regularity="UNKNOWN")

class ShellSolver(p.Adversary):
    def local(self,t,a,adot,v,B,grad2,omega2):
        rec=super().local(t,a,adot,v,B,grad2,omega2)
        # Parent calls fixed center first, then advected center.
        # We deliberately restrict the analytic comparison to fixed origin.
        if np.any(a!=0) or np.any(adot!=0):
            return rec
        tau=p.T-t; root=math.sqrt(tau)
        mask,r,unit,z,dz,lapz=self.geometry(a)
        u=v[:,mask]; speed2=np.sum(u*u,axis=0); e=speed2/2
        vr=np.sum(u*unit,axis=0); b=B[mask]; pressure=b-e
        y=r/root
        W1=np.divide(erf(y/2),y,out=np.full_like(y,1/math.sqrt(math.pi)),where=y>0)
        W2=1/(2+y*y)
        dW1=np.divide(y*np.exp(-y*y/4)/math.sqrt(math.pi)-erf(y/2),y*y,
                      out=np.zeros_like(y),where=y>0)
        W=W1+W2; dW=dW1-2*y/(2+y*y)**2
        damp=W2*(.25+(y*y-6)**2/(4*(y*y+2)**2))
        def mass(x): return float(self.dv*np.sum(x))
        def shell(m,lo,hi):
            d=mass((z*damp*e/root)[m])
            j=mass((root*z*W*grad2[mask])[m])
            rad=mass((z*damp*vr*vr/root)[m])
            wt=(root*z*dW*dW/damp)[m]
            den=mass(wt)
            shift=mass(wt*b[m])/den if den>0 else 0.
            dev=b[m]-shift
            A=mass(wt*dev*dev)
            kernel=(z*dW*vr)[m]
            raw=mass(kernel*b[m]); f=mass(kernel*dev)
            gauge=mass(kernel)
            P=max(f,0.)**2/(2*d) if d>0 else 0.
            gamma=rad/(2*d) if d>0 else 0.
            chi=max(f,0.)/math.sqrt(rad*A) if rad*A>0 else 0.
            assert gamma<=1+1e-10 and chi<=1+1e-8
            assert max(f,0.)<=d/2+P+1e-8*max(1.,abs(f))
            assert abs(raw-f-shift*gauge)<=1e-8*max(1.,abs(raw),abs(f),abs(shift*gauge))
            return dict(lo=lo,hi=hi,points=int(np.sum(m)),resolved=(hi-lo)>=4*self.dx,
                        D=d,J=j,R=rad,A=A,P=P,upper=gamma*A,gamma=gamma,chi=chi,
                        F_raw=raw,F_centered=f,pressure_raw=mass(kernel*pressure[m]),
                        transport_raw=mass(kernel*e[m]),gauge_error=shift*gauge)
        shells=[shell((r>=lo)&(r<hi),float(lo),float(hi)) for lo,hi in zip(EDGES[:-1],EDGES[1:])]
        for key,original in (("F_raw","F"),("D","D"),("J","J")):
            total=sum(x[key] for x in shells)
            assert abs(total-rec[original])<1e-7*max(1.,abs(total),abs(rec[original]))
        rec["shells"]=shells
        return rec

def integrate(rows):
    s=np.array([r["s"] for r in rows])
    def I(x):return float(np.trapezoid(x,s))
    def ratio(a,b):return a/b if b>0 else None
    shell_reports=[]
    for i,(lo,hi) in enumerate(zip(EDGES[:-1],EDGES[1:])):
        ss=[r["fixed"]["shells"][i] for r in rows]
        fields={k:I([a[k] for a in ss]) for k in ("D","J","P","upper","F_raw","F_centered","pressure_raw","transport_raw")}
        fields["F_positive"]=I([max(a["F_centered"],0.) for a in ss])
        fields["gauge_abs"]=I([abs(a["gauge_error"]) for a in ss])
        shell_reports.append(dict(lo=float(lo),hi=float(hi),resolved=ss[0]["resolved"],points=ss[0]["points"],
                             **fields,ratio=ratio(fields["F_positive"],fields["J"]+fields["D"]),
                             P_over_J=ratio(fields["P"],fields["J"])))
    cores=[]
    for j in range(len(shell_reports)):
        ss=shell_reports[:j+1]
        a={k:sum(x[k] for x in ss) for k in ("D","J","P","upper","F_positive","F_raw","F_centered","gauge_abs")}
        cores.append(dict(radius=ss[-1]["hi"],all_shells_resolved=all(x["resolved"] for x in ss),
                          **a,P_over_J=ratio(a["P"],a["J"]),upper_over_J=ratio(a["upper"],a["J"]),
                          shell_positive_over_loss=ratio(a["F_positive"],a["D"]+a["J"])))
    return dict(shells=shell_reports,cores=cores)

def main():
    a=argparse.ArgumentParser()
    a.add_argument("--audit",action="store_true")
    a.add_argument("--case",choices=p.CASES,default="strong")
    a.add_argument("--grid",choices=p.GRIDS,default="base")
    a.add_argument("--out",type=Path,required=True)
    args=a.parse_args()
    if args.audit:
        report=audit()
    else:
        raw=ShellSolver(args.case,args.grid).run()
        rows=raw["full_series"]
        assert all("shells" in r["fixed"] for r in rows)
        report=dict(scope=SCOPE,case=args.case,grid=args.grid,dx=raw["dx"],
                    full=integrate(rows),late=integrate(rows[-19:]),coarse=integrate(rows[::2]),
                    series=[dict(t=r["t"],s=r["s"],shells=r["fixed"]["shells"]) for r in rows],
                    universal_regularity="UNKNOWN",certificate=False)
    args.out.mkdir(parents=True,exist_ok=False)
    (args.out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("NS_PHASE_LOCK05",json.dumps({k:v for k,v in report.items() if k not in ("series","coarse","late")},allow_nan=False))
if __name__=="__main__":main()
