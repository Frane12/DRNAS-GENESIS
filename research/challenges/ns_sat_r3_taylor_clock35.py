#!/usr/bin/env python3
"""R3 single-packet strict radius: rational range-reduced exponential cap."""
import argparse,json,sys
from fractions import Fraction as Q
from math import ceil,factorial
from pathlib import Path
import ns_sat_r3_common_rate27 as parent
import ns_sat_r3_cover07 as core
import ns_sat_live_graph12 as lg
ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_SINGLE_PACKET_COMMON_RATE_TAYLOR_CAP"
L=Q(693147,10**6)
R=2**24
def need(ok,msg):
    if not ok: raise ValueError(msg)
def dump(path,obj):
    path.write_text(json.dumps(obj,sort_keys=True,indent=2)+"\n")
def cap(K,B):
    k=K//L
    r=Q(ceil(R*(K-k*L)),R)
    p=sum((r**n/factorial(n) for n in range(7)),Q(0))+r**7/factorial(7)/(1-r/8)
    z=ceil(R*p)
    return k,r,z,min(Q(B),2**k*Q(z,R))
def radius(target,sup):
    return (target+sup)/2 if sup>target else Q(0)
def row(nu,M,i,j,mode):
    b,a,_,_,F,_,K,_,B,_,_,W,eps=parent.terms(nu,M,j,i)
    k,r,z,B1=cap(K,B)
    old=b/B-W
    new=b/B1-F*(1-1/B1)/K
    best=max(old,new)
    e0,e1=radius(eps,old),radius(eps,best)
    return dict(scope=SCOPE,nu=str(nu),M=str(M),index=i,j=j,mode=mode,
        old_source=parent.record(nu,M,i,j,"CLOCK"),k=k,r=str(r),z=z,
        B1=str(B1),old_sup=str(old),taylor_sup=str(new),best_sup=str(best),
        radius_old=str(e0),radius_new=str(e1),old_ok=old>eps,new_ok=best>eps)
def audit(x,nu,M,i,j,mode):
    need(x["scope"]==SCOPE and Q(x["nu"])==nu and Q(x["M"])==M and
        x["index"]==i and x["j"]==j and x["mode"]==mode,"source")
    p=x["old_source"]
    parent.audit(p,nu,M,i,j,"CLOCK")
    b,a,F,K,eps,W=map(Q,(p["b"],p["a"],p["F"],p["K"],p["target"],p["weighted_best"]))
    B=2**p["exponent"]
    # Independent ln(2) lower witness: positive atanh series terms 0..6.
    need(2*sum((Q(1,(2*n+1)*3**(2*n+1)) for n in range(7)),Q(0))>L,"log bound")
    k=x["k"];r=Q(x["r"]);z=x["z"]
    need(type(k) is int and k>=0 and k*L<=K<(k+1)*L,"range reduction")
    need((r*R).denominator==1 and r-Q(1,R)<K-k*L<=r and 0<=r<1,"rounded argument")
    # Horner form, distinct from producer's power sum.
    t=Q(1)
    for n in range(6,0,-1):
        t=1+r*t/n
    t+=r**7/Q(630,1)/(8-r)
    need(type(z) is int and z-1<R*t<=z,"rounded Taylor cap")
    B1=min(Q(B),Q((2**k)*z,R))
    old=b/B-W
    new=(b*K-F*(B1-1))/(B1*K)
    best=max(old,new)
    e0,e1=Q(x["radius_old"]),Q(x["radius_new"])
    need(tuple(Q(x[s]) for s in ("B1","old_sup","taylor_sup","best_sup"))==(B1,old,new,best),"caps")
    for e,sup,key in ((e0,old,"old_ok"),(e1,best,"new_ok")):
        ok=sup>eps
        need(x[key] is ok and ((2*e==eps+sup and eps<e<sup) if ok else e==0),"strict radius")
    if x["new_ok"]:
        need((B*(e1+W)<b or B1*e1+(B1-1)*F/K<b) and nu-b-a>0,"full strict bound")
    return x["old_ok"],x["new_ok"]
def run_case(out,nu,M):
    out.mkdir(parents=True,exist_ok=False)
    descriptors=[]
    for i in range(len(core.GRID)):
        j=parent.first(nu,M,i,"CLOCK")
        descriptors.append((i,j,"PAIRED"))
        if j>4: descriptors.append((i,j-1,"WIDER"))
    rows=[row(nu,M,*d) for d in descriptors]
    path=out/"candidates.json"
    dump(path,dict(scope=SCOPE,source_revision=lg.git_head(ROOT),consumer_sha256=lg.sha(Path(__file__)),
        parent_sha256=lg.sha(Path(parent.__file__)),rows=rows))
    frozen=json.loads(path.read_text())
    need(frozen["rows"]==rows,"archive identity")
    rows=frozen["rows"];pools={"old":set(),"new":set(),"gain":set(),"wider":set()}
    for n,(x,d) in enumerate(zip(rows,descriptors),1):
        old,new=audit(x,nu,M,*d)
        if d[2]=="PAIRED":
            need(old and new,"lost old admission")
            pools["old"].add(n);pools["new"].add(n)
            if Q(x["radius_new"])>Q(x["radius_old"]):pools["gain"].add(n)
        elif new and not old:pools["wider"].add(n)
    decisions={};selected={}
    for name in ("old","new"):
        key="radius_"+name;pool=pools[name]
        best=max(pool,key=lambda n:(Q(rows[n-1][key]),-n))
        selected[name]=best
        decisions[name]=core.native(out,name,rows,{best},"SAT")
        better={n for n in pool if Q(rows[n-1][key])>Q(rows[best-1][key])}
        decisions[name+"_strictly_better"]=core.native(out,name+"_strictly_better",rows,better,"UNSAT")
    for name,pool in (("gain",pools["gain"]),("wider",pools["wider"]),("empty",set())):
        decisions[name]=core.native(out,name,rows,pool,"SAT" if pool else "UNSAT")
    good=rows[0];bad=0
    for key,value in (("scope","T3"),("k",good["k"]+1),("r","-1"),("z",good["z"]-1),
                      ("B1","1"),("radius_new",good["best_sup"]),("new_ok",False)):
        try:audit(dict(good,**{key:value}),nu,M,*descriptors[0])
        except ValueError:bad+=1
        else:raise ValueError("tamper accepted: "+key)
    old=Q(rows[selected["old"]-1]["radius_old"])
    new=Q(rows[selected["new"]-1]["radius_new"])
    result=dict(scope=SCOPE,nu=str(nu),M=str(M),candidates=len(rows),
        old_radius=str(old),new_radius=str(new),ratio=str(new/old),paired_gains=len(pools["gain"]),
        wider_witnesses=len(pools["wider"]),tamper_rejected=bad,decisions=decisions,
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",result)
    print("NS_R3_TAYLOR_CLOCK35_CASE",json.dumps(result),flush=True)
    return result
def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    out=p.parse_args().out;out.mkdir(parents=True,exist_ok=False)
    results=[run_case(out/("case-%d"%i),Q(nu),Q(M)) for i,(nu,M) in enumerate(parent.CASES)]
    summary=dict(scope=SCOPE,cases=len(results),candidates=sum(x["candidates"] for x in results),
        paired_gains=sum(x["paired_gains"] for x in results),wider_witnesses=sum(x["wider_witnesses"] for x in results),
        tamper_rejected=sum(x["tamper_rejected"] for x in results),results=results,
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    dump(out/"summary.json",summary)
    print("NS_R3_TAYLOR_CLOCK35_SUMMARY",json.dumps({k:v for k,v in summary.items() if k!="results"}),flush=True)
if __name__=="__main__":main()
