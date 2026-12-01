#!/usr/bin/env python3
"""R3 common-rate heat clock: exact scalar integrating factor, all residual."""
import argparse,copy,json,sys
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import ns_sat_r3_cover07 as core
import ns_sat_live_graph12 as lg

ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_SINGLE_PACKET_COMMON_HEAT_CLOCK_POSITIVE_VISCOSITY"
CASES=((1,1),(1,4),(1,8),(1,16),(2,8))
GROUPS=("BASE","CLOCK")
def require(ok,msg):
    if not ok:raise ValueError(msg)
def dump(path,obj):path.write_text(json.dumps(obj,indent=2,sort_keys=True)+"\n")
def terms(nu,M,j,i):
    b,a=(nu*z for z in core.GRID[i])
    gamma=Q(1,2**j);delta=gamma**2;A=1+delta
    J=M*M*A*A/(2*nu)
    F0=M*M*A*(4*gamma*A+3*delta/gamma)/(2*nu)
    F1=M*M*A*delta*(4*A+24*j+3)/(2*nu)
    F=min(F0,F1);K=J/a
    k=ceil(100*K/69);B=2**k
    h=Q(5,8)*K
    W=F*(Q(2,3)+1/(3*(1+h+h*h/2)))
    # Exact integrating-factor solution for the common upper rate.
    Wclock=F*(1-Q(1,B))/K
    Wbest=min(W,Wclock)
    eps=b/(4*B)
    return b,a,F0,F1,F,J,K,k,B,W,Wclock,Wbest,eps

def first(nu,M,i,mode):
    for j in range(4,2049):
        b,a,_,_,_,_,_,_,B,W,Wclock,Wbest,eps=terms(nu,M,j,i)
        if B*(eps+(W if mode=="BASE" else Wbest))<b:return j
    raise ValueError("finite support search incomplete")

def record(nu,M,i,j,mode):
    b,a,F0,F1,F,J,K,k,B,W,Wclock,Wbest,eps=terms(nu,M,j,i)
    t0=b/B-W;t1=b/B-Wbest
    # Retain strict margin at half the available slack over old target.
    radius0=(eps+t0)/2;radius1=(eps+t1)/2
    require(radius1>=radius0 and b+a<nu,"comparison or dissipation")
    return dict(scope=SCOPE,nu=str(nu),M=str(M),index=i,mode=mode,j=j,
        b=str(b),a=str(a),F_original=str(F0),F_dyadic=str(F1),F=str(F),J=str(J),K=str(K),
        exponent=k,weighted_old=str(W),weighted_exact_clock=str(Wclock),weighted_best=str(Wbest),
        target=str(eps),radius_old=str(radius0),radius_clock=str(radius1),
        old_admitted=t0>eps,clock_admitted=t1>eps,
        old_margin=str(b-B*(radius0+W)),clock_margin=str(b-B*(radius1+Wbest)),
        dissipation=str(nu-b-a))

def audit(r,nu,M,i,j,mode):
    require(r["scope"]==SCOPE and Q(r["nu"])==nu and Q(r["M"])==M and
        r["index"]==i and r["j"]==j and r["mode"]==mode and type(j) is int and 4<=j<=2048,
        "foreign scope or source")
    b,a=map(Q,(r["b"],r["a"]))
    require((b/nu,a/nu)==core.GRID[i] and nu-b-a>0,"Young pair")
    q=2**j
    # Independent expanded rational expressions in q.
    F0=M*M*Q((q*q+1)*(7*q*q+4),2*q**5)/nu
    F1=M*M*Q((q*q+1)*((24*j+7)*q*q+4),2*q**6)/nu
    J=M*M*Q((q*q+1)**2,2*q**4)/nu
    F=min(F0,F1);K=J/a;k=r["exponent"];B=2**k
    require(type(k) is int and 69*(k-1)<100*K<=69*k,"exponent")
    require(tuple(Q(r[x]) for x in ("F_original","F_dyadic","F","J","K"))==
        (F0,F1,F,J,K),"full residual and heat clock")
    h=5*K/8
    # ORCH10 split weighting and exact clock cap expanded separately.
    W=F*(2*h*h+4*h+6)/(3*(h*h+2*h+2))
    WC=F*(B-1)/(B*K);WB=min(W,WC)
    eps=b/(4*B);t0=b/B-W;t1=b/B-WB
    e0,e1=Q(r["radius_old"]),Q(r["radius_clock"])
    require((Q(r["weighted_old"]),Q(r["weighted_exact_clock"]),Q(r["weighted_best"]))==(W,WC,WB)
        and Q(r["target"])==eps and 2*e0==eps+t0 and 2*e1==eps+t1,
        "weighted residual or radius")
    m0=b-B*(e0+W);m1=b-B*(e1+WB)
    require(Q(r["old_margin"])==m0 and Q(r["clock_margin"])==m1 and
        Q(r["dissipation"])==nu-b-a and r["old_admitted"] is (t0>eps) and
        r["clock_admitted"] is (t1>eps),"strict admission")
    return t0>eps,t1>eps

def run_case(out,nu,M):
    out.mkdir(parents=True,exist_ok=False)
    descriptors=[];rows=[]
    for i in range(len(core.GRID)):
        j0=first(nu,M,i,"BASE");j1=first(nu,M,i,"CLOCK")
        require(j1<=j0,"clock must retain baseline")
        for mode,j in (("BASE",j0),("CLOCK",j1)):
            descriptors.append((i,j,mode));rows.append(record(nu,M,i,j,mode))
    path=out/"candidates.json"
    dump(path,dict(scope=SCOPE,source_revision=lg.git_head(ROOT),consumer_sha256=lg.sha(Path(__file__)),
        cover07_sha256=lg.sha(Path(core.__file__)),rows=rows))
    data=json.loads(path.read_text());require(data["rows"]==rows,"archive identity")
    rows=data["rows"];valid0=set();valid1=set()
    for n,(r,(i,j,mode)) in enumerate(zip(rows,descriptors),1):
        a,b=audit(r,nu,M,i,j,mode)
        # Recheck the whole preceding finite integer support grid.
        for prev in range(4,j):
            x=record(nu,M,i,prev,mode)
            old_ok,clock_ok=audit(x,nu,M,i,prev,mode)
            require(not (old_ok if mode=="BASE" else clock_ok),"nonminimal support")
        require(a if mode=="BASE" else b,"selected support")
        if mode=="BASE" and a:valid0.add(n)
        if mode=="BASE" and b:valid1.add(n)
    require(valid0==valid1 and valid0,"paired base panel")
    decisions={}
    selections={}
    for name,pool,keyname in (("baseline",valid0,"radius_old"),("clock_fixed",valid1,"radius_clock")):
        best=max(pool,key=lambda i:(Q(rows[i-1][keyname]),-i))
        decisions[name]=core.native(out,name,rows,{best},"SAT")
        better={i for i in pool if Q(rows[i-1][keyname])>Q(rows[best-1][keyname])}
        decisions[name+"_strictly_better"]=core.native(out,name+"_strictly_better",rows,better,"UNSAT")
        selections[name]=best
    gain={i for i in valid1 if Q(rows[i-1]["radius_clock"])>Q(rows[i-1]["radius_old"])}
    width={i+1 for i,(k,j,mode) in enumerate(descriptors) if mode=="CLOCK" and j<descriptors[i-1][1]}
    for name,pool in (("radius_gain",gain),("support_gain",width),("negative",set())):
        decisions[name]=core.native(out,name,rows,pool,"SAT" if pool else "UNSAT")
    nbad=0;good=rows[0];i,j,mode=descriptors[0]
    for k,v in (("scope","T3"),("F","0"),("weighted_exact_clock","0"),("radius_clock","999"),
                ("clock_margin","0"),("exponent",good["exponent"]-1),("clock_admitted",False)):
        try:audit(dict(good,**{k:v}),nu,M,i,j,mode)
        except ValueError:nbad+=1
        else:raise ValueError("tamper accepted "+k)
    b=Q(good["b"]);B=2**good["exponent"];W=Q(good["weighted_best"])
    boundary=b/B-W
    require(B*(boundary+W)==b and not B*(boundary+W)<b,"strict boundary")
    x=rows[selections["baseline"]-1];y=rows[selections["clock_fixed"]-1]
    result=dict(scope=SCOPE,nu=str(nu),M=str(M),candidates=len(rows),
        old_radius=x["radius_old"],clock_radius=y["radius_clock"],
        radius_ratio=str(Q(y["radius_clock"])/Q(x["radius_old"])),
        paired_radius_gains=len(gain),support_gains=len(width),
        largest_support_exponent_reduction=max(descriptors[i-1][1]-descriptors[i][1]
            for i in range(1,len(descriptors),2)),decisions=decisions,tamper_controls=nbad,
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",result);print("NS_R3_COMMON_RATE_CASE",json.dumps(result),flush=True)
    return result

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    results=[run_case(a.out/("case-%d"%i),Q(nu),Q(M)) for i,(nu,M) in enumerate(CASES)]
    summary=dict(scope=SCOPE,cases=len(results),candidates=sum(r["candidates"] for r in results),
        improved_radius_cases=sum(Q(r["radius_ratio"])>1 for r in results),
        broader_support_cases=sum(r["support_gains"]>0 for r in results),
        tamper_controls=sum(r["tamper_controls"] for r in results),
        results=results,open_obligation="Common-rate single packet only; mixed rates, arbitrary R3 data, independent analytic review",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(a.out/"summary.json",summary)
    print("NS_R3_COMMON_RATE_SUMMARY",json.dumps({k:v for k,v in summary.items() if k!="results"}),flush=True)
if __name__=="__main__":main()
