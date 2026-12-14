"""Cross-blowup audit: scalar and native affine checks, NOT a PDE proof."""
from fractions import Fraction as F
from pathlib import Path
import json
import math
import sys

def row(a,sense="<="):
    return {"a":a,"sense":sense,"b":0}

# I: actual clipped signed occupation; E: envelope upper budget;
# L: logarithmic scale; C: finite overhead. Premises supplied, not proved by CORE.
hit=row({"L":1,"I":-1,"C":-1})
dom=row({"I":1,"E":-1})
strict=row({"E":100,"L":-99})
overhead=row({"C":200,"L":-1})
equal=row({"E":1,"L":-1})
zero=row({"C":1},"=")
no_positive_scale=row({"L":1})
# z is the homogenizing unit for rational constant comparisons.
exact_lower=row({"z":681299,"B":-100000})
approx_upper=row({"Ba":10000,"z":-67959})
error_upper=row({"d":1000,"z":-17})
lipschitz=row({"B":1,"Ba":-1,"d":-1})
# P = integrated enstrophy production, Q = second derivative dissipation,
# D = integrated first derivative squared; dimensionless periodic profile.
period_balance=row({"P":4,"Q":-4,"D":-1},"=")
q_positive=row({"Q":-1})
d_positive=row({"D":-1})
# Impulse is signed relative to heat-only evolution, not relative to initial energy.
heat=[row({"C":1,"Et":-1,"Eh":1},"="),
      row({"Et":1,"E0":-1}),row({"Eh":1,"E0":-1}),
      row({"Et":-1}),row({"Eh":-1})]
tests=[
 ("necessary_envelope",[hit,dom],row({"L":1,"C":-1,"E":-1}),"IMPLICATION_PROVED"),
 ("missing_envelope_domination",[hit],row({"L":1,"C":-1,"E":-1}),"IMPLICATION_REFUTED"),
 ("strict_subcritical_budget",[hit,dom,strict,overhead],no_positive_scale,"IMPLICATION_PROVED"),
 ("missing_overhead_control",[hit,dom,strict],no_positive_scale,"IMPLICATION_REFUTED"),
 ("threshold_equality_not_exclusion",[hit,dom,equal,zero],no_positive_scale,"IMPLICATION_REFUTED"),
 ("profile_with_certified_error",[exact_lower,approx_upper,error_upper,lipschitz],row({"z":1}),"IMPLICATION_PROVED"),
 ("profile_without_error_control",[exact_lower,approx_upper,lipschitz],row({"z":1}),"IMPLICATION_REFUTED"),
 ("periodic_enstrophy_balance",[period_balance,q_positive,d_positive],row({"D":1,"P":-4}),"IMPLICATION_PROVED"),
 ("missing_viscous_sign",[period_balance,d_positive],row({"D":1,"P":-4}),"IMPLICATION_REFUTED"),
 ("heat_impulse_not_universally_nonpositive",heat,row({"C":1}),"IMPLICATION_REFUTED"),
 ("heat_impulse_not_universally_nonnegative",heat,row({"C":-1}),"IMPLICATION_REFUTED"),
]
def scalar_checks():
    # Known rational enclosure of pi; conservative threshold brackets, not
    # a computed profile or validation of the external paper's error bound.
    plo=F("3.14159265358979")
    phi=F("3.14159265358980")
    k=F(10,3)
    cmin=F(8192)*plo**4/(3*k**4)
    cmax=F(8192)*phi**4/(3*k**4)
    assert F("2154.53323")<cmin<cmax<F("2154.53325")
    assert F("6.81299")**4<cmin<cmax<F("6.81300")**4
    assert F("6.7959")+F(".017")<F("6.81299")
    # Energy-only countermodel (not NS): D=2^j on lengths 4^-j.
    for n in (1,8,32,128):
        assert sum((F(1,2**j) for j in range(1,n+1)),F(0))<1
        assert sum((F(2**j)**2/F(4**j) for j in range(1,n+1)),F(0))==n
    # Synthetic periodic log-time fixtures. On dyadic time cell j,
    # X^2=b[j]/tau. Compute truncated occupation integral exactly in
    # analytic form (logs evaluated in float), including infinite tail.
    def clipped(b,m):
        total=1.0 # for j>=m: cap active throughout, sum of lengths * 2^m
        for j in range(m):
            v=b[j%len(b)]
            gap=m-j
            if gap>=math.ceil(math.log2(2*max(b))):
                total+=v*math.log(2)
                continue
            cap=2**gap
            if cap<=v:
                total+=cap/2
            elif cap>=2*v:
                total+=v*math.log(2)
            else:
                r=v/cap
                total+=cap*(r-.5)+v*math.log(1/r)
        return total/(m*math.log(2))
    profiles={}
    for b in ([1,4,9,16],[1,1,1,1],[9,1,4,16]):
        target=sum(b)/len(b)
        seq={str(m):clipped(b,m) for m in (128,512,2048)}
        assert abs(seq["2048"]-target)<.05
        profiles[str(b)]={"period_mean":target,"clipped_ratios":seq}
    return {"threshold_interval":[str(cmin),str(cmax)],
            "fourth_root_bracket":["6.81299","6.81300"],
            "energy_countermodel":"finite integral D, unbounded integral D^2; not PDE",
            "synthetic_log_periodic_fixtures":profiles}

def main():
    out=Path("cross_blowup01_results.json")
    results={"scope":"synthetic scalar controls and conditional affine implications only; R3 OPEN",
             "scalar":scalar_checks(),"tests":{}}
    out.write_text(json.dumps(results,indent=2))
    print("CROSS_BLOWUP01_SCALAR",json.dumps(results["scalar"]),flush=True)
    if "--scalar-only" in sys.argv:
        return
    from integration.controller import Controller
    from integration.runtime import Budget
    for name,premises,conclusion,expected in tests:
        receipt=Controller(Path("cross_blowup01_state")/name).run(
            {"kind":"ns_lemma","premises":premises,"conclusion":conclusion},Budget(600))
        actual=receipt.get("ns_lemma",{}).get("outcome")
        results["tests"][name]={"expected":expected,"actual":actual,"receipt":receipt}
        out.write_text(json.dumps(results,indent=2))
        print("CROSS_BLOWUP01_NATIVE",name,actual,flush=True)
        assert actual==expected,receipt
        assert not receipt.get("physical_validation"),receipt

if __name__=="__main__":
    main()
