#!/usr/bin/env python3
"""R3 controlled-class research: exact arithmetic audit of an analytic sufficient condition.

Not a spatial discretization or a finite Fourier series on a torus. The inputs
are parameters of a whole continuum family on R^3. See NS_R3_CONTROLLED_COVER.md
for the analytic derivation and hypotheses. No production NHC claim.
"""
from fractions import Fraction as Q
from math import ceil
import argparse
import json
from pathlib import Path

def evaluate(nu,M,j,eps):
    nu,M,eps=Q(nu),Q(M),Q(eps)
    if nu<=0 or M<=0 or j<4 or eps<0:
        raise ValueError("outside packet assumptions")
    gamma=Q(1,2**j)
    delta=gamma**2
    # f is even, nonnegative, smooth, integral 1, supported in two boxes
    # 1<=|xi1|<=2, |xi2|,|xi3|<=delta, first-coordinate marginal <=2.
    # polarization a=(-xi2/xi1,1,0) is solenoidal and has norm <=1+delta.
    # Heat decay <= exp(-nu*t). Split |eta1+zeta1| at gamma:
    # small set mass <=4 gamma; elsewhere ratio <=3 delta/gamma.
    F=M*M*(1+delta)*(4*gamma*(1+delta)+3*delta/gamma)/(2*nu)
    J=M*M*(1+delta)**2/(2*nu)
    # ln(2)>2/3, hence 2^ceil(3*x/2) >= exp(x), x>=0.
    exponent=ceil(6*J/nu)
    B=2**exponent
    cap=(eps+F)*B
    # |xi|<3 and |a|>=1 give X^-1(v0)>=M/3.
    lower=M/3-eps
    return dict(nu=str(nu),M=str(M),gamma_power=j,delta_power=2*j,
        epsilon=str(eps),F_upper=str(F),J_upper=str(J),
        exp2_power=exponent,bootstrap_upper=str(cap),
        margin=str(nu/4-cap),initial_critical_norm_lower=str(lower),
        sufficient_condition=cap<nu/4,
        beyond_small_data_ball=lower>nu,
        universal_regularity="UNKNOWN",registered_nhc_certificate=False)

def construct(nu,M):
    nu,M=Q(nu),Q(M)
    # Preselect an upper bound uniform in every permitted gamma.
    B=2**ceil(3*(M/nu)**2*Q(257,256)**2)
    eps=nu/(16*B)
    j=4
    while Q(5)*M*M/(nu*2**j)>eps:
        j+=1
    r=evaluate(nu,M,j,eps)
    assert r["sufficient_condition"]
    return r

def verify(record):
    try:
        # Recompute all quantities; do not trust claimed margins.
        actual=evaluate(Q(record["nu"]),Q(record["M"]),
            record["gamma_power"],Q(record["epsilon"]))
        return actual==record and actual["sufficient_condition"]
    except (ValueError,TypeError,KeyError,OverflowError,ZeroDivisionError):
        return False

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    rows=[]
    for nu,M in ((1,1),(1,4),(1,8),(1,16),(2,8)):
        r=construct(nu,M)
        assert verify(r)
        bad=dict(r,margin="999")
        assert not verify(bad)
        bad=dict(r,gamma_power=4)
        assert not verify(bad)
        rows.append(r)
        print("NS_R3_CONTROLLED "+json.dumps(dict(nu=nu,M=M,
            gamma_power=r["gamma_power"],delta_power=r["delta_power"],
            exp2_power=r["exp2_power"],epsilon=r["epsilon"],
            verified=verify(r),beyond_small_data_ball=r["beyond_small_data_ball"])),flush=True)
    # Reject overly broad support, despite the favorable polarization.
    broad=evaluate(1,4,4,0)
    assert not broad["sufficient_condition"] and not verify(broad)
    # An excessively large perturbation must also be rejected.
    wide=evaluate(1,4,rows[1]["gamma_power"],1)
    assert not wide["sufficient_condition"] and not verify(wide)
    report=dict(scope="Sufficient analytic condition, rational arithmetic replay only",
        cases=rows,negative_controls=[broad,wide],universal_regularity="UNKNOWN",
        registered_nhc_certificate=False)
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"summary.json").write_text(json.dumps(report,indent=2))
    print("NS_R3_CONTROLLED_SUMMARY "+json.dumps(dict(positive=len(rows),
        negative=2,universal_regularity="UNKNOWN")),flush=True)

if __name__=="__main__":
    main()
