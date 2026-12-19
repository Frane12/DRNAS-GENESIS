#!/usr/bin/env python3
"""CAPTURE signed active budget, offline replay of LOCAL-BUDGET01 JSONL.

For a smooth unforced periodic or decaying R3 solution, r=|omega|,
R=running maximum of r, m=r^2+eps^2, D=R^2+eps^2,
b=(m/D)^(alpha/2) (omega.S.omega/m), A=max(0,sup b).
L=log(D/D0)/2, ell=L'. For positive active maxima the material
identity and wgt<=1 give A'+(1-alpha)A^2+alpha*ell*A<=F,
where F=pressure+alignment+net viscosity, all signed at the SAME
right-active maximizer. At a record, the vorticity maximum principle
gives ell<=A; off a record ell=0. Thus A'+ell^2<=F.
At A=0 include the zero branch in the upper envelope.

With W=1+L^2, differentiation gives
 (A/W)' + ell^2/W + 2*A*L*ell/W^2 <= F/W.
Hence integral(F/W) bounded above on [0,T) excludes R->infinity:
 integral ell^2/W >= asinh(L(T))^2/T by Cauchy-Schwarz.
The extra nonnegative term may be retained, rather than discarded.
This is a conditional continuation criterion, NOT an estimate of F.
A uniform bound of signed F/W by C*physical enstrophy suffices;
the near-field estimate remains open. On R3 the fixed-radius far
pressure Hessian is bounded by C*delta^-3*||grad u||_2^2 using the
Poisson source in L1 and the bounded far kernel (decaying fields).
The periodic analogue requires the periodic kernel including images.

On a finite grid include signed projection and transport plus the
nonnegative record defect, because ell<=A need not hold on the grid.
The samples and trapezoid sums below are not interval certificates.
No new DNS, no extrapolation, no proof-memory updates.
"""
import argparse
import json
import math
from pathlib import Path


def trap(t, y):
    return math.fsum((b-a)*(u+v)/2 for a,b,u,v in zip(t,t[1:],y,y[1:]))


def audit(rows):
    if len(rows)<2:
        raise ValueError("need at least two samples")
    t=[r["t"] for r in rows]
    if any(not math.isfinite(x) for x in t) or any(b<=a for a,b in zip(t,t[1:])):
        raise ValueError("time must increase strictly")
    out={}
    for key in rows[0]["variants"]:
        a=[r["variants"][key] for r in rows]
        L=[v["record_L"] for v in a]
        if abs(L[0])>1e-10 or any(y<x-1e-10 for x,y in zip(L,L[1:])):
            raise ValueError("expected complete monotone record stream from t=0")
        W=[1+x*x for x in L]
        A=[v["A"] for v in a]
        ell=[v["record_ell"] for v in a]
        alpha=a[0]["alpha"]
        if not 0<=alpha<=1 or any(x<0 for x in A+ell):
            raise ValueError("invalid active maximum/record")
        F=[v["active_physical_signed"]-v["active_record"] for v in a]
        P=[v["active_projection"] for v in a]
        U=[v["active_transport"] for v in a]
        defect=[v["record_grid_defect"] for v in a]
        grid=[f+p+u+d for f,p,u,d in zip(F,P,U,defect)]
        lhs=[v["A_right_rate"]+e*e for v,e in zip(a,ell)]
        rel=[max(0.,x-y)/(1+abs(x)+abs(y)) for x,y in zip(lhs,grid)]
        if max(rel)>1e-8:
            raise ValueError("signed grid inequality failed")
        norm=lambda x:[v/w for v,w in zip(x,W)]
        cost=[e*e/w for e,w in zip(ell,W)]
        extra=[2*x*l*e/w**2 for x,l,e,w in zip(A,L,ell,W)]
        slack=[(y-x)/w for y,x,w in zip(grid,lhs,W)]
        initial=A[0]/W[0]
        final=A[-1]/W[-1]
        lower=(math.asinh(L[-1])-math.asinh(L[0]))**2/(t[-1]-t[0])
        signed_dose=trap(t,norm(grid))
        positive_dose=trap(t,norm([max(0,x) for x in grid]))
        actual_cost=trap(t,cost)
        extra_dose=trap(t,extra)
        # Exact differential inequality at sample nodes, but quadrature
        # discrepancy is exposed rather than hidden by clipping.
        margin=initial-final+signed_dose-actual_cost-extra_dose
        info=dict(alpha=alpha,L_final=L[-1],signed_physical_dose=trap(t,norm(F)),
                  positive_physical_dose=trap(t,norm([max(0,x) for x in F])),
                  signed_grid_upper_dose=signed_dose,positive_grid_upper_dose=positive_dose,
                  projection_signed_dose=trap(t,norm(P)),transport_signed_dose=trap(t,norm(U)),
                  record_defect_dose=trap(t,norm(defect)),weighted_record_cost=actual_cost,
                  cauchy_lower_bound=lower,weighted_extra_damping=extra_dose,
                  sampled_margin=margin,pointwise_slack_dose=trap(t,slack),
                  quadrature_discrepancy=margin-trap(t,slack),
                  pointwise_max_relative_excess=max(rel),radii={})
        for tag in ("d0p75","d1p5"):
            loc=[v[tag+"_local_signed"] for v in a]
            far=[v[tag+"_far_signed"] for v in a]
            err=max(abs(f-l-r)/(1+abs(f)+abs(l)+abs(r)) for f,l,r in zip(F,loc,far))
            if err>1e-8:
                raise ValueError("local+far signed reconstruction failed")
            broad=[v[tag+"_grid_upper"] for v in a]
            z=[r["Z_physical"] for r in rows]
            ratios=[max(0,l)/(w*en) if en>0 else None for l,w,en in zip(loc,W,z)]
            info["radii"][tag]=dict(local_signed_dose=trap(t,norm(loc)),
                local_positive_dose=trap(t,norm([max(0,x) for x in loc])),
                far_signed_dose=trap(t,norm(far)),
                original_upper_dose=trap(t,norm(broad)),
                max_local_positive_over_weighted_Z=max((x for x in ratios if x is not None),default=None),
                reconstruction_relative_error=err)
        out[key]=info
    return dict(scope="SAMPLED_OFFLINE_ONLY",regularity_R3="OPEN",
                universal_bound="UNKNOWN",samples=len(rows),variants=out)


def selftest():
    # A=ell=1, L=t, F=1: equality before and after the weight.
    # This is a manufactured scalar ledger, NOT a fluid trajectory.
    rows=[]
    for i in range(1001):
        t=i/1000
        v=dict(alpha=.75,A=1.,A_right_rate=0.,record_L=t,record_ell=1.,
            active_physical_signed=.25,active_record=-.75,
            active_projection=0.,active_transport=0.,record_grid_defect=0.)
        for tag in ("d0p75","d1p5"):
            v.update({tag+"_local_signed":.8,tag+"_far_signed":.2,tag+"_grid_upper":1.})
        rows.append(dict(t=t,Z_physical=1.,variants={"manufactured":v}))
    r=audit(rows)["variants"]["manufactured"]
    assert abs(r["weighted_record_cost"]-math.pi/4)<1e-6
    assert abs(r["sampled_margin"])<1e-6
    assert r["pointwise_max_relative_excess"]==0
    assert r["weighted_record_cost"]>=r["cauchy_lower_bound"]
    print("SIGNED_ACTIVE_BUDGET02_SELFTEST_PASS")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stream",nargs="?",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--selftest",action="store_true")
    args=p.parse_args()
    if args.selftest:
        selftest()
    else:
        if args.stream is None:
            p.error("provide LOCAL-BUDGET01 stream JSONL")
        report=audit([json.loads(l) for l in args.stream.read_text().splitlines() if l.strip()])
        s=json.dumps(report,indent=2,allow_nan=False)
        if args.out:
            args.out.write_text(s+"\n")
        print(s)
