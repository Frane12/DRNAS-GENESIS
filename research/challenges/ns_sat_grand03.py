#!/usr/bin/env python3
"""GRAND03: exact two-point directional-coherence lower witnesses on R3.
Finite tests can refute a proposed upper bound, never certify the continuum
supremum. This does not compute a time trajectory or a regularity theorem.
"""
import argparse,itertools,json,math
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import ns_sat_r3_geometry15 as geo
import ns_sat_r3_cover07 as core
import ns_sat_live_graph12 as lg

ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_COMPACT_C3_TWO_POINT_HIGH_VORTICITY_DIRECTION_NU1"
AMP=10000
LEVELS=(Q(1,16),Q(1,4))
GRID=tuple(Q(i,4) for i in range(-2,3))
SPECS=(geo.SPEC,tuple((i,m,c*(j+1)) for j,(i,m,c) in enumerate(geo.SPEC)),
       tuple((i,m,c) for i,m,c in geo.SPEC)+((0,(1,0,1),2),))

def require(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,x):
    p.write_text(json.dumps(x,sort_keys=True,indent=2)+"\n")
def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),Q(0))
def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
@lru_cache(None)
def evaluate_factor(m,d,x):
    # Horner evaluation and separate power-sum replay.
    c=geo.poly(m,d);v=Q(0)
    for a in reversed(c):v=v*x+a
    require(v==sum((a*x**i for i,a in enumerate(c)),Q(0)),"polynomial evaluation drift")
    return v
def evaluate(p,x):
    return sum((v*math.prod(evaluate_factor(m,d,z) for (m,d),z in zip(k,x))
                for k,v in p.items()),Q(0))
def vector(w,x):
    return tuple(evaluate(p,x) for p in w)

def pair_value(a,b,d):
    aa,bb=dot(a,a),dot(b,b)
    require(aa>0 and bb>0 and d>0,"invalid pair")
    cc=dot(cross(a,b),cross(a,b))
    require(cc==aa*bb-dot(a,b)**2 and 0<=cc<=aa*bb,"angle replay")
    return cc/(aa*bb*d)

def scan(spec,level):
    w=geo.curl(geo.field(spec))
    points={x:vector(w,x) for x in itertools.product(GRID,repeat=3)}
    max2=max(dot(v,v) for v in points.values())
    require(max2>0,"zero sample maximum")
    pairs=[]
    for x,a in points.items():
        aa=dot(a,a)
        if aa<level*max2 or AMP**2*aa<=1:continue
        for j in range(3):
            for yj in GRID:
                if yj<=x[j]:continue
                y=x[:j]+(yj,)+x[j+1:]
                b=points[y];bb=dot(b,b)
                if bb<level*max2 or AMP**2*bb<=1:continue
                d=yj-x[j]
                require(d<=1,"near-field radius")
                pairs.append((pair_value(a,b,d),x,y))
    require(pairs,"no high-vorticity pair")
    k2,x,y=max(pairs)
    # Positivity is an observed witness, not assumed for every profile.
    return k2,x,y,len(pairs),max2

def make_case(profile,level,q,sign,group,base,stats):
    k2,x,y,count,max2=base;E,Z,P,D,_=stats
    # Fixed kinetic energy concentration u_q(x)=sign*AMP*q^3*u(q^2*x).
    # All selected pairs remain inside the absolute M=1, r=1 gate.
    w=geo.curl(geo.field(SPECS[profile]))
    a,b=vector(w,x),vector(w,y)
    factor=sign*AMP*q**5
    aa=tuple(factor*v for v in a);bb=tuple(factor*v for v in b)
    xx=tuple(v/q**2 for v in x);yy=tuple(v/q**2 for v in y)
    dist=sum(abs(s-t) for s,t in zip(xx,yy))
    require(dot(aa,aa)>1 and dot(bb,bb)>1 and 0<dist<=1,"gate lost")
    require(pair_value(aa,bb,dist)==q**2*k2,"scaled pair replay")
    E*=AMP**2;Z*=AMP**2*q**4;D*=AMP**2*q**8
    P*=sign*AMP**3*q**9
    return dict(scope=SCOPE,profile=profile,level=str(level),q=q,sign=sign,group=group,
                E=str(E),Z=str(Z),D=str(D),P=str(P),K2_pair_lower=str(q**2*k2),
                spectral_W=str(D/(2*Z)),sample_pairs=count,
                point_x=list(map(str,xx)),point_y=list(map(str,yy)),
                omega_x=list(map(str,aa)),omega_y=list(map(str,bb)))

def score(row,p):
    return Q(row["K2_pair_lower"])**2/Q(row["spectral_W"])**p

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    bases={(i,l):scan(s,l) for i,s in enumerate(SPECS) for l in LEVELS}
    stat=[geo.stats(s) for s in SPECS]
    # At least one strictly nonparallel strong pair on the training fields.
    require(any(bases[i,l][0]>0 for i in (0,1) for l in LEVELS),"zero training angle")
    cases=[]
    for i,l in bases:
        qs=(1,2,4,8,16,32,64,256) if i<2 else (1,8,32,256)
        for q in qs:
            group="TRAIN" if i<2 and q<=8 else ("STRESS" if q>=64 else "HOLDOUT")
            cases.append(make_case(i,l,q,1 if q%4==0 else -1,group,bases[i,l],stat[i]))
    # Explicit same-profile fixed-energy check.
    for i in range(len(SPECS)):
        require(len({c["E"] for c in cases if c["profile"]==i})==1,"energy changed")
    caps={p:max(score(c,p) for c in cases if c["group"]=="TRAIN") for p in (0,1,2)}
    rows=[]
    for p,m in itertools.product((0,1,2),(1,2,4,8)):
        B=caps[p]*m
        # The true supremum is at least this exact pair lower bound.
        bad=[j+1 for j,c in enumerate(cases) if score(c,p)>B]
        rows.append(dict(power=p,multiplier=m,B=str(B),violations=bad,
                         train_clear=not any(cases[j-1]["group"]=="TRAIN" for j in bad),
                         stress_clear=not any(cases[j-1]["group"]=="STRESS" for j in bad),
                         holdout_clear=not any(cases[j-1]["group"]=="HOLDOUT" for j in bad)))
    payload=dict(scope=SCOPE,cases=cases,rows=rows)
    path=out/"candidates.json";dump(path,payload)
    data=json.loads(path.read_text());require(data==payload,"archive identity")
    # Independent rational pair and spectral replay for every row, then
    # reconstruct the strict violation sets from archived fields.
    for c in data["cases"]:
        x,y,a,b=([Q(v) for v in c[k]] for k in ("point_x","point_y","omega_x","omega_y"))
        d=sum(abs(s-t) for s,t in zip(x,y))
        aa,bb=dot(a,a),dot(b,b)
        k2=(aa*bb-dot(a,b)**2)/(aa*bb*d)
        require(k2==Q(c["K2_pair_lower"]) and Q(c["spectral_W"])==Q(c["D"])/(2*Q(c["Z"])),"pair archive replay")
    for r in data["rows"]:
        want=[j+1 for j,c in enumerate(cases)
              if Q(c["K2_pair_lower"])**2>Q(r["B"])*Q(c["spectral_W"])**r["power"]]
        require(want==r["violations"],"violation ledger replay")
    def query(tag,pool):
        return core.native(out,tag,rows,pool,"SAT" if pool else "UNSAT")
    fixed={j+1 for j,r in enumerate(rows) if r["power"]==0 and r["train_clear"] and r["stress_clear"]}
    matched={j+1 for j,r in enumerate(rows) if r["power"]==1 and r["train_clear"] and r["stress_clear"]}
    all_survive={j+1 for j,r in enumerate(rows) if r["train_clear"] and r["stress_clear"] and r["holdout_clear"]}
    # For p=0 each fixed positive training maximum scales as q^4;
    # p=1 is invariant along each fixed-energy concentration family.
    require(not fixed,"fixed bound unexpectedly not refuted")
    # Shape holdout may refute every scale-matched candidate; retain that result.
    receipts=dict(fixed_energy_only_survivor=query("fixed_energy_only_survivor",fixed),
                  scale_matched_stress_survivor=query("scale_matched_stress_survivor",matched),
                  all_finite_survivor=query("all_finite_survivor",all_survive),
                  contradictory_control=query("contradictory_control",set()))
    summary=dict(scope=SCOPE,profiles=len(SPECS),cases=len(cases),candidates=len(rows),
        train_cases=sum(c["group"]=="TRAIN" for c in cases),
        holdout_cases=sum(c["group"]=="HOLDOUT" for c in cases),
        stress_cases=sum(c["group"]=="STRESS" for c in cases),
        fixed_energy_only_survivors=len(fixed),scale_matched_stress_survivors=len(matched),
        all_finite_survivors=len(all_survive),decisions=receipts,
        conditional_criterion="Integral_0^T K(t)^2 Z(t) dt finite uniformly on smooth prefixes; see accompanying analytic note.",
        open_obligation="Bound actual continuum near-field coherence clock (not sampled lower witnesses), without assuming regularity.",
        analytic_status="CONDITIONAL_ESTIMATE_REQUIRES_INDEPENDENT_REVIEW",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary)
    print("NS_GRAND03_SUMMARY",json.dumps(summary),flush=True)
if __name__=="__main__":main()
