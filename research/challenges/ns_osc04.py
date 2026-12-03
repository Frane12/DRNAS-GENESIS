#!/usr/bin/env python3
"""NS-OSC-04: energy-clock conditional bound and independently refined 4x data.
No continuum certificate from samples. Keep signed transfer and full
dealiased rotational NS nonlinearity of NS-OSC-02.
"""
import argparse,json
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from ns_osc02 import run,exact_initial
from ns_osc03 import audit,cumulative

def energy_clock(r):
    t,E,Z,m,C,D,mdot,B,Zdot,err=r.T
    assert np.all(E>0) and np.all(Z>0) and np.all(m>0)
    # nu=1, E'=-2Z, tau=(E(0)-E(t))/2. Numerical quadrature audit.
    tau=cumulative(Z,t)
    energy_tau=(E[0]-E)/2
    logm=np.log(m/m[0])
    rate=mdot/m
    coeff=rate/Z
    # m' <= C_+^2/(4D) (Young with D=2*variance).
    # D=0 implies C=0 by Cauchy-Schwarz; no division by zero.
    Cpos=np.maximum(C,0)
    upper=np.divide(Cpos*Cpos,4*D*m*Z,out=np.zeros_like(C),where=D>0)
    assert np.max(np.maximum(coeff-upper,0)/(1+abs(coeff)))<1e-8
    positive=cumulative(np.maximum(rate,0),t)
    signed=cumulative(rate,t)
    prefix=np.divide(signed,tau,out=np.zeros_like(tau),where=tau>0)
    prefix_pos=np.divide(positive,tau,out=np.zeros_like(tau),where=tau>0)
    # These are observed values, NOT bounds between sample points.
    return dict(max_sampled_instantaneous_coefficient=float(max(0,coeff.max())),
        max_sampled_alignment_upper=float(upper.max()),
        max_sampled_signed_prefix_coefficient=float(max(0,prefix.max())),
        max_sampled_positive_prefix_coefficient=float(prefix_pos.max()),
        log_m_end=float(logm[-1]),positive_log_m_budget=float(positive[-1]),
        energy_clock_end=float(energy_tau[-1]),
        energy_clock_quadrature_error=float(np.max(abs(tau-energy_tau))),
        log_m_quadrature_error=float(np.max(abs(logm-signed)))),np.column_stack((t,tau,energy_tau,logm,signed,positive,coeff,upper,prefix,prefix_pos))

def scaling_obstruction():
    # A compact smooth divergence-free field with positive stretching
    # is constructed analytically in the accompanying note. These symbolic
    # monomial exponents are for rescaling by lambda at fixed kinetic energy.
    # amplitude=lambda^(3/2), spatial frequency=lambda.
    # m'=lambda^(9/2) C0 - lambda^4 D0;
    # Z*m=lambda^4 Z0*m0. Thus the quotient grows as sqrt(lambda).
    # Rational proxy checks algebra, not a new simulated compact field.
    C0,D0,Q0=F(5),F(1),F(2)
    rows=[]
    for s in (1,2,4,8,16):
        lam=s*s
        transfer=s**9*C0
        dissipation=s**8*D0
        denominator=s**8*Q0
        ratio=(transfer-dissipation)/denominator
        assert ratio==(s*C0-D0)/Q0
        rows.append(dict(lambda_=lam,ratio=str(ratio)))
    return rows

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--scale",type=int,choices=(1,2,4,-1),required=True)
    p.add_argument("--N",type=int,required=True);p.add_argument("--H",type=int,required=True)
    p.add_argument("--T",type=float,default=3);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r,meta=run(a.N,a.H,a.scale,T=a.T)
    integral,budget=audit(r)
    clock,series=energy_clock(r)
    np.savetxt(a.out/"trajectory.csv",r,delimiter=",",comments="",header="t,E,Z,m,C,D,mdot,B,Zdot,identity_error")
    np.savetxt(a.out/"energy_clock.csv",series,delimiter=",",comments="",header="t,tau_quad,tau_energy,log_m,signed_log_m,positive_log_m,coefficient,alignment_upper,prefix_signed,prefix_positive")
    report=dict(N=a.N,H=a.H,scale=a.scale,T=a.T,exact_initial=exact_initial(a.scale),
        integral=integral,energy_clock=clock,scaling_algebra_proxy=scaling_obstruction(),
        scope="Conditional energy-clock lemma and fixed-energy scaling obstruction; finite numerical diagnostics only.",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    (a.out/"summary.json").write_text(json.dumps(report,indent=2))
    print("NS_OSC04_SUMMARY "+json.dumps(report),flush=True)
