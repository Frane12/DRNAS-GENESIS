#!/usr/bin/env python3
"""Independent algebraic transcription of the localized weighted identities."""
import argparse
import json
from pathlib import Path
import sympy as s

def check(expr,name,checks):
    residual=s.simplify(expr)
    if residual!=0:
        raise AssertionError((name,str(residual)))
    checks[name]="EXACT_ZERO"

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    checks={}
    r,y,tau=s.symbols("r y tau",positive=True)
    w,z=s.Function("w"),s.Function("zeta")
    phi=z(r)*w(r/s.sqrt(tau))/s.sqrt(tau)
    base=w(r/s.sqrt(tau))/s.sqrt(tau)
    radial=lambda expr:s.diff(expr,r,2)+2/r*s.diff(expr,r)
    Lw=s.diff(w(y),y,2)+(2/y+y/2)*s.diff(w(y),y)+w(y)/2
    # t derivative = -tau derivative, ds/dt = 1/tau.
    check(tau*(-s.diff(phi,tau)+radial(phi))-
          (z(r)*Lw.subs(y,r/s.sqrt(tau))/s.sqrt(tau)+
           2*s.diff(w(y),y).subs(y,r/s.sqrt(tau))*s.diff(z(r),r)+
           s.sqrt(tau)*w(r/s.sqrt(tau))*radial(z(r))),
          "cutoff_diffusion_and_similarity_adjoint",checks)
    check(tau*s.diff(phi,r)-(z(r)*s.diff(w(y),y).subs(y,r/s.sqrt(tau))+
          s.sqrt(tau)*w(r/s.sqrt(tau))*s.diff(z(r),r)),
          "cutoff_mechanical_flux",checks)
    W1=s.erf(y/2)/y; W2=1/(2+y*y)
    L=lambda f:s.diff(f,y,2)+(2/y+y/2)*s.diff(f,y)+f/2
    check(L(W1),"W1_adjoint",checks)
    check(L(W2)+W2*(s.Rational(1,4)+(y*y-6)**2/(4*(y*y+2)**2)),
          "W2_damping",checks)
    v=s.symbols("v",real=True)
    q=1-10*v**3+15*v**4-6*v**5
    check(q.subs(v,0)-1,"cutoff_inner_value",checks)
    check(q.subs(v,1),"cutoff_outer_value",checks)
    for k in (1,2):
        check(s.diff(q,v,k).subs(v,0),"cutoff_inner_derivative_%d"%k,checks)
        check(s.diff(q,v,k).subs(v,1),"cutoff_outer_derivative_%d"%k,checks)
    check(s.diff(q,v)+30*v*v*(1-v)**2,"cutoff_monotone",checks)
    H2,R,A,F=s.symbols("H2 R A F",positive=True)
    check(R/(2*H2)*F**2/(R*A)*A-F**2/(2*H2),"phase_budget_identity",checks)
    check(H2/4+F**2/H2-F-(F-H2/2)**2/H2,"young_remainder",checks)
    # A finite prefix cannot certify an infinite tail, even for the scalar balance.
    # Both extensions start at s=1 with H=1, H2=1/2, J=1, D=1/8, F=9/8.
    # This is deliberately not a Navier-Stokes solution or an admissible PDE profile.
    x=s.symbols("x",nonnegative=True)
    H=1/(1+x*x); J=H; D=H/8; feed=s.diff(H,x)+J+D
    check(H.subs(x,0)-1,"tail_prefix_H",checks)
    check(s.diff(H,x).subs(x,0),"tail_prefix_derivative",checks)
    check(feed.subs(x,0)-s.Rational(9,8),"tail_prefix_F",checks)
    check(feed/H-(s.Rational(9,8)-2*x/(1+x*x)),"tail_feed_ratio",checks)
    check((1+x*x)-2*x-(x-1)**2,"tail_feed_positive_margin",checks)
    check(s.integrate(H,(x,0,s.oo))-s.pi/2,"tail_integrable_J",checks)
    check(s.Rational(9,8)-1-s.Rational(1,8),"plateau_scalar_balance",checks)
    report=dict(scope="EXACT_ALGEBRA_ONLY",identities=checks,
        cutoff_balance="H_s+J+D=F_raw+C_cut, with compact physical cutoff",
        signed_sufficient_condition="sup integral (F-D) < infinity implies integral J finite for the uncut exact balance",
        tail_control="same scalar prefix, integrable decaying extension or divergent constant extension; not PDE trajectories",
        analytic_review="algebraic cross-check only; independent theorem review pending",
        universal_regularity="UNKNOWN")
    a.out.mkdir(parents=True,exist_ok=False)
    (a.out/"audit.json").write_text(json.dumps(report,indent=2)+"\n")
    print("NS_PHASE_LOCK02_AUDIT",json.dumps(report,sort_keys=True))

if __name__=="__main__":main()
