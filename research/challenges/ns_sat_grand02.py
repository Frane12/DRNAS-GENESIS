#!/usr/bin/env python3
"""GRAND-02: exact multiscale vorticity feedback, finite synthesis and obstruction.
Initial-field derivative tests only. Native CORE selection and independent replay.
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
SCOPE="R3_COMPACT_C3_INITIAL_MULTISCALE_LYAPUNOV_NU1"
NAMES=("E","Z","P","D","N","W")
POWER=(0,4,9,8,13,12)
DEGREE=(2,2,3,2,3,2)
GRID=(Q(0),Q(1,2),Q(1),Q(2))
COEFFS=tuple(itertools.product(GRID,repeat=3))
AMP=Q(10000)
PROFILES={
    "single":((Q(1),1),),
    "two_scale":((Q(1,2),1),(Q(1,2),1),(Q(1,2),2),(Q(1,2),2))
}

def require(ok,msg):
    if not ok: raise ValueError(msg)

def dump(path,obj):
    path.write_text(json.dumps(obj,sort_keys=True,indent=2)+"\n")

def d(p,j): return geo.deriv(p,j)
def dd(p,j,k): return d(d(p,j),k)
def lap(p): return geo.add(*[(dd(p,j,j),1) for j in range(3)])

def moments(u):
    w=geo.curl(u); L=tuple(lap(p) for p in w)
    require(not geo.add(*[(d(u[i],i),1) for i in range(3)]),"divergence")
    E=sum((geo.integ(p,p) for p in u),Q(0))/2
    Z=sum((geo.integ(p,p) for p in w),Q(0))/2
    D=sum((geo.integ(d(p,j),d(p,j)) for p in w for j in range(3)),Q(0))
    P=sum((geo.integ(w[i],w[k],d(u[i],k)) for i,k in itertools.product(range(3),repeat=2)),Q(0))
    W=sum((geo.integ(p,p) for p in L),Q(0))
    # Curl equation: D' = N - 2 nu W. No approximation to pressure.
    N=-2*sum((geo.integ(L[i],w[k],d(u[i],k))-geo.integ(L[i],u[k],d(w[i],k))
               for i,k in itertools.product(range(3),repeat=2)),Q(0))
    # Independent differentiated-vorticity identity. The advective
    # derivative of |grad omega|^2 integrates to zero.
    N2=2*sum((geo.integ(d(w[i],j),d(w[k],j),d(u[i],k))
               +geo.integ(d(w[i],j),w[k],dd(u[i],k,j))
               -geo.integ(d(w[i],j),d(u[k],j),d(w[i],k))
               for i,j,k in itertools.product(range(3),repeat=3)),Q(0))
    W2=sum((geo.integ(dd(p,j,k),dd(p,j,k)) for p in w
            for j,k in itertools.product(range(3),repeat=2)),Q(0))
    require(N==N2 and W==W2,"vorticity derivative replay")
    require(E>0 and Z>0 and D>0 and W>0 and E*D>=2*Z*Z,"moment positivity")
    return E,Z,P,D,N,W

def source():
    u=geo.field(geo.SPEC); x=moments(u)
    rev=moments(tuple({k:-v for k,v in p.items()} for p in u))
    require(x[:4]==geo.stats(geo.SPEC)[:4],"ORCH15 source mismatch")
    require(rev==tuple(v*((-1)**a) for v,a in zip(x,DEGREE)),"sign reversal")
    require(x[2]>0 and x[4]!=0,"nondegenerate source")
    return x

def profile(raw,name):
    # Disjoint translated copies, with support separated by more than
    # two original box widths; local initial budgets add exactly.
    return tuple(v*sum((a**degree*k**power for a,k in PROFILES[name]),Q(0))
                 for v,power,degree in zip(raw,POWER,DEGREE))

def scaled(raw,name,amp,q,sign):
    return tuple(v*(amp*sign)**degree*q**power
                 for v,degree,power in zip(profile(raw,name),DEGREE,POWER))

def make_case(raw,name,amp,q,sign,group):
    x=scaled(raw,name,amp,q,sign)
    return dict(scope=SCOPE,profile=name,amp=str(amp),q=q,sign=sign,group=group,
                **{k:str(v) for k,v in zip(NAMES,x)})

def read_case(item,raw):
    require(item["scope"]==SCOPE and item["profile"] in PROFILES,"foreign source")
    q=item["q"];s=item["sign"];amp=Q(item["amp"])
    require(type(q) is int and q>=1 and type(s) is int and s in (-1,1) and amp>0,"invalid source")
    E=Z=P=D=N=W=Q(0)
    # Independent accumulation: apply physical scaling directly to
    # each constituent, not the pre-summed profile.
    for a,k in PROFILES[item["profile"]]:
        A=a*amp*s; L=(k*q)**2
        e,z,p,d0,n,w=raw
        E+=A*A*e
        Z+=A*A*L**2*z
        P+=A**3*(k*q)**9*p
        D+=A*A*L**4*d0
        N+=A**3*(k*q)**13*n
        W+=A*A*L**6*w
    x=(E,Z,P,D,N,W)
    require(tuple(Q(item[k]) for k in NAMES)==x,"altered scaled moment")
    require(E*D>=2*Z*Z and E>0 and Z>0 and D>0,"shape ratio")
    return x

def score(x,coef):
    E,Z,P,D,N,W=x;a,b,c=coef
    zs=1/E;ds=1/E**3;zd=P-D;ddot=N-2*W
    # E_ref = E(u0), fixed in differentiation.
    return E/Z*((1/(Z+zs)-2*b/Z)*zd+(a/(D+ds)+b/D)*ddot)-2*(b+c)

def replay_score(x,coef):
    e,z,p,d0,n,w=x;a,b,c=coef
    ed=-2*z;zd=p-d0;dt=n-2*w
    # Independent chain rule for log(1+E_ref Z),
    # log(1+E_ref^3 D), log(E D/(2 Z^2)), E/E_ref.
    return e/z*(e*zd/(1+e*z)+a*e**3*dt/(1+e**3*d0)
                 +b*(ed/e+dt/d0-2*zd/z)+c*ed/e)

def leading_error(x,coef):
    e,z,p,d0,n,w=x;a,b,c=coef
    zs=1/e;ds=1/e**3
    L=e/z*((1-2*b)*p/z+(a+b)*n/d0)
    # For q>=1, score(q,sign)>=sign*q*L-K.
    K=e/z*(abs(1-2*b)*d0/z+2*(a+b)*w/d0
           +zs/z*(abs(p)/z+d0/z)+a*ds/d0*(abs(n)/d0+2*w/d0))+2*(b+c)
    require(K>=0,"error bound")
    return L,K

def stats(values,cases):
    def peak(group): return max(v for v,k in zip(values,cases) if k["group"]==group)
    return peak("TRAIN"),peak("HOLDOUT"),peak("STRESS")

def row(cases,values,coef,budget):
    vs=[score(x,coef) for x in values]
    train,held,stress=stats(vs,cases)
    return dict(scope=SCOPE,coeff=list(map(str,coef)),scores=list(map(str,vs)),
                train=str(train),holdout=str(held),stress=str(stress),
                admitted=train<=budget,refuted=stress>budget)

def audit_row(rowdata,cases,values,coef,budget):
    require(rowdata["scope"]==SCOPE and rowdata["coeff"]==list(map(str,coef)),"candidate identity")
    vs=[replay_score(x,coef) for x in values]
    require(rowdata["scores"]==list(map(str,vs)),"derivative replay")
    tr,ho,st=stats(vs,cases)
    require((rowdata["train"],rowdata["holdout"],rowdata["stress"])==tuple(map(str,(tr,ho,st))),"extremum mismatch")
    require(rowdata["admitted"] is (tr<=budget) and rowdata["refuted"] is (st>budget),"verdict mismatch")

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    raw=source()
    x={name:scaled(raw,name,AMP,1,1) for name in PROFILES}
    require(x["single"][0]==x["two_scale"][0],"fixed energy")
    u=x["single"];v=x["two_scale"]
    det=u[2]/u[1]*v[4]/v[3]-v[2]/v[1]*u[4]/u[3]
    require(det!=0 and det*u[1]*v[1]*u[3]*v[3]==
            u[2]*v[4]*v[1]*u[3]-v[2]*u[4]*u[1]*v[3],"rank replay")
    train=[make_case(raw,name,AMP,q,s,"TRAIN") for name,q,s in
           itertools.product(PROFILES,(1,2,4,8),(-1,1))]
    train += [make_case(raw,name,Q(1,1024),1,s,"TRAIN") for name,s in
              itertools.product(PROFILES,(-1,1))]
    tv=[read_case(c,raw) for c in train]
    cap=max(Q(0),max(score(t,(Q(0),)*3) for t in tv))
    # The exact rank means that for any fixed a,b>=0, at least one of
    # the two leading slopes is nonzero: otherwise b=1/2,a=-1/2.
    # Choose the sign of that profile and a common stress scale after
    # freezing training. No finite search is a PDE proof.
    bounds=[]
    for coef in COEFFS:
        choices=[(name,*leading_error(vals,coef)) for name,vals in x.items()]
        name,L,K=max(choices,key=lambda item:abs(item[1]))
        require(L!=0,"rank obstruction lost")
        q_needed=math.floor((cap+K)/abs(L))+1
        bounds.append((name,L,K,q_needed))
    qstress=max(256,max(t[3] for t in bounds))
    held=[make_case(raw,name,AMP,q,s,"HOLDOUT") for name,q,s in
          itertools.product(PROFILES,(16,64),(-1,1))]
    stress=[make_case(raw,name,AMP,qstress,s,"STRESS") for name,s in
            itertools.product(PROFILES,(-1,1))]
    cases=train+held+stress;values=[read_case(c,raw) for c in cases]
    rows=[row(cases,values,c,cap) for c in COEFFS]
    payload=dict(scope=SCOPE,source_revision=lg.git_head(ROOT),source_sha256=lg.sha(Path(__file__)),
                 geometry_sha256=lg.sha(Path(geo.__file__)),raw=dict(zip(NAMES,map(str,raw))),
                 profiles={k:[[str(a),q] for a,q in v] for k,v in PROFILES.items()},
                 rank_det=str(det),budget=str(cap),budget_role="FINITE_BASELINE_NOT_GLOBAL",
                 cases=cases,rows=rows)
    table=out/"candidates.json";dump(table,payload)
    frozen=json.loads(table.read_text());require(frozen==payload,"archive identity")
    cases=frozen["cases"];rows=frozen["rows"];values=[read_case(c,raw) for c in cases]
    require(len(rows)==len(COEFFS),"catalog cardinality")
    for item,coef,(name,L,K,needed) in zip(rows,COEFFS,bounds):
        audit_row(item,cases,values,coef,cap)
        sign=1 if L>0 else -1
        index=next(i for i,c in enumerate(cases) if c["group"]=="STRESS" and
                   c["profile"]==name and c["sign"]==sign)
        lower=qstress*abs(L)-K
        require(lower>cap and Q(item["scores"][index])>=lower and item["refuted"],
                "strict scale obstruction or replay failed")
    admitted={i+1 for i,t in enumerate(rows) if t["admitted"]}
    require(1 in admitted,"baseline absent")
    optimum=min(Q(rows[i-1]["train"]) for i in admitted)
    best={i for i in admitted if Q(rows[i-1]["train"])==optimum}
    survive={i for i in admitted if not rows[i-1]["refuted"]}
    require(not survive,"unexpected survivor")
    receipts={
      "training":core.native(out,"training",rows,admitted,"SAT"),
      "finite_optimum":core.native(out,"finite_optimum",rows,best,"SAT"),
      "strict_better":core.native(out,"strict_better",rows,
          {i for i in admitted if Q(rows[i-1]["train"])<optimum},"UNSAT"),
      "stress_survivor":core.native(out,"stress_survivor",rows,survive,"UNSAT"),
      "strict_refutation":core.native(out,"strict_refutation",rows,admitted-survive,"SAT"),
    }
    for field,val in (("scope","T3"),("N","0"),("sign",0)):
        bad=copy.deepcopy(cases[0]);bad[field]=val
        try:read_case(bad,raw)
        except ValueError:pass
        else:raise ValueError("case tamper accepted: "+field)
    for field,val in (("scores",["0"]*len(cases)),("coeff",["99","0","0"]),("refuted",False)):
        bad=copy.deepcopy(rows[0]);bad[field]=val
        try:audit_row(bad,cases,values,COEFFS[0],cap)
        except ValueError:pass
        else:raise ValueError("row tamper accepted: "+field)
    chosen=receipts["finite_optimum"]["selected"]
    summary=dict(scope=SCOPE,objective="GRAND_CHALLENGE_01",stage="GRAND02_MULTISCALE",
        source_revision=frozen["source_revision"],source_sha256=frozen["source_sha256"],
        catalog_sha256=lg.sha(table),candidates=len(rows),training_cases=len(train),
        holdout_cases=len(held),stress_cases=len(stress),stress_q=qstress,
        training_admitted=len(admitted),stress_survivors=len(survive),
        rank_det=str(det),profile_ratios={k:{"P_over_Z":str(t[2]/t[1]),"N_over_D":str(t[4]/t[3])}
                                      for k,t in x.items()},
        training_budget=str(cap),best_coeff=rows[chosen-1]["coeff"],best_train=str(optimum),
        min_nonzero_leading_abs=str(min(abs(t[1]) for t in bounds)),
        min_stress_lower=str(min(qstress*abs(t[1])-t[2] for t in bounds)),
        decisions=receipts,tamper_controls=6,arithmetic_replay=True,
        analytic_status="REQUIRES_INDEPENDENT_REVIEW_SMOOTH_EXTENSION_AND_SCALING",
        obstruction_scope="FIXED_ENERGY_ONLY_A_FIXED_NONNEGATIVE_COEFFICIENTS_NOT_DATUM_DEPENDENT_A",
        next_obligation="Nonlocal geometric or trajectory-dependent estimates without a circular regularity assumption",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary)
    print("NS_GRAND02_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
