#!/usr/bin/env python3
"""NS-OSC-03: signed cumulative feedback and completed-square audit.
Reuse the full dealiased 3D rotational nonlinearity of NS-OSC-02.
All trajectory integrals are numerical, not continuum proof certificates.
"""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from ns_osc02 import run, exact_initial

def initial_audit(scale):
    a=exact_initial(scale)
    m,C,D,B=(F(a[k]) for k in ("m","transfer","dissipation","nonlinear_norm_squared"))
    V=D/2
    Q=2*V-C+B/2
    assert Q>=0 and C-2*V==B/2-Q
    assert C*C<=4*V*B
    assert (C-D)/m-2*m==F(a["m_derivative"])/m-2*m
    return dict(a,completed_square=str(Q),normalized_enstrophy_log_rate=str((C-D)/m-2*m))

def cumulative(f,t):
    return np.r_[0.,np.cumsum(np.diff(t)*(f[:-1]+f[1:])/2)]

def audit(r):
    t,E,Z,m,C,D,mdot,B,Zdot,err=r.T
    assert np.isfinite(r).all() and np.all(E>0) and np.all(Z>0)
    V=D/2
    gain=B/2
    square=D-C+gain
    tol=1e-10*max(1.,np.max(B))
    assert np.min(square)>=-tol
    assert np.all(C*C<=4*V*B+tol*max(1.,np.max(B)))
    # Exact for the smooth equation: m'=gain-square.
    # log Z'= (C-D)/m -2m. Compare with independently evaluated Zdot/Z.
    zrate=(C-D)/m-2*m
    assert np.max(abs(zrate-Zdot/Z))<1e-8*max(1.,np.max(abs(zrate)))
    g=cumulative(gain,t);q=cumulative(square,t)
    pos=cumulative(np.maximum(mdot,0),t)
    neg=cumulative(np.maximum(-mdot,0),t)
    signed=cumulative(mdot,t)
    zp=cumulative(np.maximum(zrate,0),t)
    zn=cumulative(np.maximum(-zrate,0),t)
    ls=cumulative(zrate,t)
    # Alignment is a diagnostic only, never assumed to be small or negative.
    den=2*np.sqrt(np.maximum(0,V*B))
    align=np.divide(C,den,out=np.zeros_like(C),where=den>0)
    critical=np.sqrt(np.divide(V,B,out=np.zeros_like(V),where=B>0))
    assert np.max(abs(align))<=1+1e-9
    # Each sign-change interval contributes separately to the budget.
    breaks=np.r_[0,np.flatnonzero(mdot[:-1]*mdot[1:]<0)+1,len(t)-1]
    cycles=[dict(t0=float(t[i]),t1=float(t[j]),
                 signed_gain=float(signed[j]-signed[i]),m_change=float(m[j]-m[i]))
             for i,j in zip(breaks[:-1],breaks[1:]) if j>i]
    h1=np.sqrt(2*Z)
    # The numerical crossing is not an invariant-set certificate.
    small=np.flatnonzero(h1<.2)
    result=dict(T=float(t[-1]),m0=float(m[0]),m_end=float(m[-1]),m_max=float(m.max()),
      Z0=float(Z[0]),Z_end=float(Z[-1]),Z_max=float(Z.max()),
      cumulative_m_positive=float(pos[-1]),cumulative_m_negative=float(neg[-1]),
      cumulative_m_signed=float(signed[-1]),cumulative_m_peak=float(signed.max()),
      gross_nonlinear_budget=float(g[-1]),completed_square_budget=float(q[-1]),
      max_m_integral_error=float(np.max(abs(m-m[0]-signed))),
      max_logZ_integral_error=float(np.max(abs(np.log(Z/Z[0])-ls))),
      positive_logZ_budget=float(zp[-1]),negative_logZ_budget=float(zn[-1]),
      max_alignment=float(np.max(align)),min_alignment=float(np.min(align)),
      H1_end=float(h1[-1]),sampled_small_H1_crossing=float(t[small[0]]) if len(small) else None,
      sign_intervals=cycles)
    return result,np.column_stack((t,g,q,pos,neg,signed,zp,zn,ls,align,critical,h1))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--scale",type=int,choices=(1,-1,2,4),required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--T",type=float,default=3.)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for N,H in ((24,256),(32,512),(48,1024)):
        r,meta=run(N,H,a.scale,T=a.T)
        result,budget=audit(r)
        np.savetxt(a.out/f"trajectory_{N}.csv",r,delimiter=",",comments="",
                   header="t,E,Z,m,transfer,dissipation,mdot,nonlinear_norm2,Zdot,identity_error")
        np.savetxt(a.out/f"budget_{N}.csv",budget,delimiter=",",comments="",
                   header="t,gain,square,positive_m,negative_m,signed_m,positive_logZ,negative_logZ,signed_logZ,alignment,critical_alignment,H1")
        result.update(N=N,H=H)
        rows.append(result)
        print("NS_OSC03_ROW "+json.dumps(result),flush=True)
    metrics=("m_max","Z_max","m_end","Z_end","cumulative_m_positive","positive_logZ_budget")
    differences={k:abs(rows[-1][k]-rows[-2][k])/max(1e-12,abs(rows[-1][k])) for k in metrics}
    report=dict(initial_exact=initial_audit(a.scale),scale=a.scale,rows=rows,
        fine_relative_differences=differences,numerical_agreement=all(v<=.02 for v in differences.values()),
        scope="Exact smooth-solution identities; finite dealiased numerical trajectories and quadrature only.",
        missing_lemma="A priori uniform control of the signed cumulative spectral concentration or of its positive part, independent of resolution and assumed future smoothness.",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    (a.out/"summary.json").write_text(json.dumps(report,indent=2))
    print("NS_OSC03_SUMMARY "+json.dumps(report),flush=True)
