#!/usr/bin/env python3
"""GRAND-01 first scoped experiment: finite Lyapunov correction synthesis.
Exact R3 compact initial-field budgets; no continuum theorem or trajectory claim.
Native CORE selects/refutes finite catalogs. No CDCL fallback.
"""
import argparse
import copy
import itertools
import json
import math
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_r3_geometry15 as geo
import ns_sat_r3_cover07 as core
import ns_sat_live_graph12 as lg

ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_COMPACT_C3_INITIAL_LYAPUNOV_DERIVATIVE_NU1"
GRID=(Q(0),Q(1,2),Q(1),Q(2))
COEFFS=tuple(itertools.product(GRID,repeat=3))
NAMES=("E","Z","P","D","H","J")

def require(test,msg):
    if not test: raise ValueError(msg)

def dump(p,obj):
    p.write_text(json.dumps(obj,sort_keys=True,indent=2)+"\n")

def reflected(u):
    # Polar vector reflection x -> -x. Parity of b^(d) times x^m
    # follows from the original monomial times the even bump.
    return tuple({k:v*((-1)**(k[0][0]+k[0][1]+(i==0))) for k,v in p.items()}
                 for i,p in enumerate(u))

def measures(u):
    w=geo.curl(u); cw=geo.curl(w)
    grad=[[geo.deriv(u[i],j) for j in range(3)] for i in range(3)]
    require(not geo.add(*[(grad[i][i],1) for i in range(3)]),"not solenoidal")
    E=sum((geo.integ(p,p) for p in u),Q(0))/2
    Z=sum((geo.integ(p,p) for p in w),Q(0))/2
    D=sum((geo.integ(geo.deriv(p,j),geo.deriv(p,j)) for p in w for j in range(3)),Q(0))
    P=sum((geo.integ(w[i],w[j],grad[i][j]) for i in range(3) for j in range(3)),Q(0))
    H=sum((geo.integ(u[i],w[i]) for i in range(3)),Q(0))
    J=sum((geo.integ(w[i],cw[i]) for i in range(3)),Q(0))
    require(E>0 and Z>0 and D>0 and H*H<=4*E*Z,"moment identities")
    return E,Z,P,D,H,J

def source():
    u=geo.field(geo.SPEC); x=measures(u); m=measures(reflected(u))
    require(x[:4]==geo.stats(geo.SPEC)[:4],"independent original budget mismatch")
    require(m==x[:4]+(-x[4],-x[5]),"reflection mismatch")
    pair=tuple(a+b for a,b in zip(x,m))
    require(pair[2]>0 and pair[4:]==(0,0),"paired positive stretching control")
    return x,pair

def make_case(base,name,paired,amp,q,group):
    # Two translated disjoint copies if paired. The integrals add.
    # Fixed-energy concentration u_q=q^3 u(q^2 x).
    x=base[int(paired)]
    scale=(amp**2,amp**2*q**4,amp**3*q**9,amp**2*q**8,amp**2*q**2,amp**2*q**6)
    return dict(name=name,scope=SCOPE,paired=paired,amp=str(amp),q=q,group=group,
                **{n:str(v*f) for n,v,f in zip(NAMES,x,scale)})

def score(case,coeff):
    a,b,c=coeff
    E,Z,P,D,H,J=(Q(case[k]) for k in NAMES)
    # E_* is the initial energy, fixed along the trajectory.
    # nu=1, Z_*=1/E_*; E'= -2Z, Z'=P-D, H'= -2J.
    zstar=1/E; Zd=P-D; Ed=-2*Z; Hd=-2*J
    hd=(2*H*Hd*E*Z-H*H*(Ed*Z+E*Zd))/(4*E*E*Z*Z)
    vd=Zd/(Z+zstar)+a*Ed/E-b*zstar*Zd/(Z+zstar)**2+c*hd
    return E*vd/Z

def replay_score(case,coeff,base):
    # Independent algebra: reconstruct all scaled source moments and
    # use logarithmic/quotient product rules, not score().
    require(case["scope"]==SCOPE,"foreign domain")
    q=case["q"];amp=Q(case["amp"]); paired=case["paired"]
    require(type(q) is int and q>=1 and type(paired) is bool and amp>0,"invalid source")
    E0,Z0,P0,D0,H0,J0=base[int(paired)]
    e=E0*amp**2;z=Z0*amp**2*q**4;p=P0*(amp*q**3)**3;d=D0*(amp*q**4)**2
    # p above uses amplitude q^3 cubed; no derivative normalization omitted.
    h=H0*amp**2*q**2;j=J0*amp**2*q**6
    require(tuple(Q(case[k]) for k in NAMES)==(e,z,p,d,h,j),"scaled moments changed")
    a,b,c=coeff
    require(all(x in GRID for x in coeff),"unregistered coefficient")
    k=e*z;d_z=p-d
    # reciprocal correction is b/(1+e*z); E_ref=e stays fixed.
    # normalized H^2/(4EZ) derivative via product rule.
    helicity=(-4*h*j-h*h*(-2*z/e+d_z/z))/(4*e*z)
    return e/z*(e*d_z/(1+k)-2*a*z/e-b*e*d_z/(1+k)**2+c*helicity)

def stress_q(case,cap):
    # For q large, mirrored pair H=J=0 and Z>=4 Z_*.
    # Then dV/Z >= P_q/(8 Z_q^2)-2 a/E, uniformly a,b,c in GRID.
    E,Z,P,D=(Q(case[k]) for k in ("E","Z","P","D"))
    require(case["paired"] and case["q"]==1 and P>0,"bad adversary")
    return max(256,math.ceil(2*D/P)+1,math.ceil(4/(E*Z))+1,
               math.ceil((cap+2*max(GRID))*8*Z*Z/(E*P))+1)

def row(cases,coeff,budget):
    values=[score(c,coeff) for c in cases]
    train=[v for c,v in zip(cases,values) if c["group"]=="TRAIN"]
    stress=[v for c,v in zip(cases,values) if c["group"]=="ADVERSARIAL"]
    fixed=[v for c,v in zip(cases,values) if c["group"]=="FIXED_HOLDOUT"]
    return dict(scope=SCOPE,coeff=list(map(str,coeff)),scores=list(map(str,values)),
                max_train=str(max(train)),max_fixed_holdout=str(max(fixed)),
                adversarial_score=str(max(stress)),train_admissible=max(train)<=budget,
                adversarial_violation=max(stress)>budget)

def audit_row(rowdata,cases,coeff,budget,base):
    require(rowdata["scope"]==SCOPE and rowdata["coeff"]==list(map(str,coeff)),"candidate scope/identity")
    vals=[replay_score(c,coeff,base) for c in cases]
    require(rowdata["scores"]==list(map(str,vals)),"derivative replay mismatch")
    train=max(v for c,v in zip(cases,vals) if c["group"]=="TRAIN")
    fixed=max(v for c,v in zip(cases,vals) if c["group"]=="FIXED_HOLDOUT")
    adv=max(v for c,v in zip(cases,vals) if c["group"]=="ADVERSARIAL")
    require((rowdata["max_train"],rowdata["max_fixed_holdout"],rowdata["adversarial_score"])==
            tuple(map(str,(train,fixed,adv))),"extremum mismatch")
    require(rowdata["train_admissible"] is (train<=budget) and
            rowdata["adversarial_violation"] is (adv>budget),"verdict mismatch")

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    base=source()
    train=[make_case(base,("pair" if pair else "single")+"_"+str(q),pair,Q(geo.AMP),q,"TRAIN")
           for pair,q in itertools.product((False,True),(1,2,4,8))]
    train += [make_case(base,"small_"+str(pair),pair,Q(1,1024),1,"TRAIN") for pair in (False,True)]
    cap=max(Q(0),max(score(c,(Q(0),)*3) for c in train))
    fixed=[make_case(base,"fixed_"+str(q),True,Q(geo.AMP),q,"FIXED_HOLDOUT") for q in (16,64,256)]
    seed=next(c for c in train if c["paired"] and c["q"]==1 and Q(c["amp"])==geo.AMP)
    q=stress_q(seed,cap)
    adv=make_case(base,"stress",True,Q(geo.AMP),q,"ADVERSARIAL")
    E,Z,P,D=(Q(adv[k]) for k in ("E","Z","P","D"))
    require(Z>=4/E and P>=2*D,"stress premises")
    lower=E*P/(8*Z*Z)-2*max(GRID)
    require(lower>cap,"stress bound too small")
    cases=train+fixed+[adv]
    rows=[row(cases,coef,cap) for coef in COEFFS]
    payload=dict(scope=SCOPE,source_revision=lg.git_head(ROOT),source_sha256=lg.sha(Path(__file__)),
                 geometry_sha256=lg.sha(Path(geo.__file__)),nu="1",budget=str(cap),
                 budget_role="BASELINE_TRAINING_MAX_NOT_GLOBAL_BOUND",
                 source=[dict(zip(NAMES,map(str,x))) for x in base],cases=cases,rows=rows)
    table=out/"candidates.json";dump(table,payload)
    frozen=json.loads(table.read_text());rows=frozen["rows"];cases=frozen["cases"]
    require(frozen["scope"]==SCOPE and frozen["budget"]==str(cap) and frozen["source"]==payload["source"],"archive identity")
    require(len(rows)==len(COEFFS),"catalog cardinality")
    for item,coef in zip(rows,COEFFS):
        audit_row(item,cases,coef,cap,base)
        require(Q(item["adversarial_score"])>=lower,"analytic lower bound mismatch")
    admissible={i+1 for i,x in enumerate(rows) if x["train_admissible"]}
    require(1 in admissible,"baseline must pass training")
    best=min(Q(rows[i-1]["max_train"]) for i in admissible)
    opt={i for i in admissible if Q(rows[i-1]["max_train"])==best}
    survivor={i for i in admissible if not rows[i-1]["adversarial_violation"]}
    receipts={
        "training_selection":core.native(out,"training_selection",rows,admissible,"SAT"),
        "finite_best":core.native(out,"finite_best",rows,opt,"SAT"),
        "strict_improvement":core.native(out,"strict_improvement",rows,
            {i for i in admissible if Q(rows[i-1]["max_train"])<best},"UNSAT"),
        "adversarial_survivor":core.native(out,"adversarial_survivor",rows,survivor,"UNSAT"),
        "refuted_training_candidate":core.native(out,"refuted_training_candidate",rows,
            admissible-survivor,"SAT"),
    }
    # The independent replay must reject altered arithmetic, coefficient,
    # domain and result classification; no proof promotion.
    for field,val in (("scope","T3"),("scores",["0"]*len(cases)),
                      ("coeff",["99","0","0"]),("adversarial_violation",False)):
        bad=copy.deepcopy(rows[0]);bad[field]=val
        try:audit_row(bad,cases,COEFFS[0],cap,base)
        except ValueError:pass
        else:raise ValueError("tamper accepted: "+field)
    selected=receipts["finite_best"]["selected"]
    summary=dict(scope=SCOPE,objective="GRAND_CHALLENGE_01",stage="FIRST_FINITE_BARRIER_CATALOG",
        source_revision=frozen["source_revision"],source_sha256=frozen["source_sha256"],
        catalog_sha256=lg.sha(table),candidates=len(rows),training_cases=len(train),
        fixed_holdout_cases=len(fixed),adversarial_q=q,training_budget=str(cap),
        training_admitted=len(admissible),adversarial_survivors=len(survivor),
        best_training_candidate=rows[selected-1],uniform_lower_bound=str(lower),
        decisions=receipts,tamper_controls=4,arithmetic_replay=True,
        analytic_status="REQUIRES_INDEPENDENT_REVIEW_SMOOTH_EXTENSION_AND_SCALING",
        obstruction_scope="FIXED_ENERGY_ONLY_A_FIXED_COEFFICIENTS_AND_REFERENCE_NOT_DATUM_DEPENDENT_A",
        next_obligation="Find state corrections with unbounded-scale sensitivity or datum-dependent uniform temporal control",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary)
    print("NS_ORCH24_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
