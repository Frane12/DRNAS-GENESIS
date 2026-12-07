"""CRITICAL-BOUND01: dimensionless threshold discovery + conditional time bounds.
All interval calculations use exact rational arithmetic. Input interval validity
as enclosures of a continuum solution is NOT certified by this module.
"""
from fractions import Fraction as Q
from itertools import product
import json
import re
import sys
from pathlib import Path

# L,T powers. Gamma is magnitude of circulation; tau is characteristic time.
DIMS={"r":(1,0),"h":(1,0),"Gamma":(2,-1),"nu":(2,-1),
      "U":(1,-1),"tau":(0,1)}
NAMES=tuple(DIMS)
def need(ok,message):
    if not ok:
        raise ValueError(message)

def q(x):
    need(type(x) in (str,int) and len(str(x))<=24 and
         re.fullmatch(r"[+-]?\d+(?:/[1-9]\d*)?",str(x)), "exact rational required")
    return Q(x)

def interval(x,positive=False):
    need(type(x) is list and len(x)==2,"interval pair required")
    a,b=map(q,x)
    need(a<=b and (not positive or a>0),"invalid interval")
    return a,b

def mul(a,b):
    # used only on positive factors
    return a[0]*b[0],a[1]*b[1]

def power(a,k):
    return (a[0]**k,a[1]**k) if k>=0 else (a[1]**k,a[0]**k)

def candidates(names):
    for e in product((-1,0,1), repeat=len(names)):
        if not any(e) or next(x for x in e if x)!=1:
            continue
        if all(sum(k*DIMS[n][i] for n,k in zip(names,e))==0 for i in range(2)):
            yield dict((n,k) for n,k in zip(names,e) if k)
    # Parabolic clock needs degree two in radius.
    if {"tau","nu","r"}<=set(names):
        yield {"tau":1,"nu":1,"r":-2}
    if {"tau","U","r"}<=set(names):
        # Already present in the generic enumeration up to reciprocal.
        pass

def feature(values,exponents):
    result=(Q(1),Q(1))
    for k,e in exponents.items():
        result=mul(result,power(values[k],e))
    return result

def parse(task):
    need(type(task) is dict and set(task)=={"cases"},"cases required")
    cases=task["cases"]
    need(type(cases) is list and 2<=len(cases)<=32,"2..32 distinct cases")
    seen=set()
    rows=[]
    for case in cases:
        need(type(case) is dict and set(case)=={"id","split","windows"},"invalid case")
        name=case["id"]
        need(type(name) is str and 0<len(name)<=80 and name not in seen,"unique case IDs")
        seen.add(name)
        split=case["split"]
        need(split in ("train","holdout"),"invalid case split")
        windows=case["windows"]
        need(type(windows) is list and 1<=len(windows)<=64,"1..64 windows")
        previous=None
        for w in windows:
            need(type(w) is dict and set(w)=={"t","Z","P","D","features"},"invalid window")
            t=interval(w["t"])
            need(t[0]>=0 and t[1]>t[0] and (previous is None or t[0]==previous),"contiguous positive windows")
            previous=t[1]
            z=interval(w["Z"],True)
            p=interval(w["P"])
            d=interval(w["D"])
            need(d[0]>=0,"dissipation must be nonnegative")
            v=w["features"]
            need(type(v) is dict and set(v)<=set(NAMES),"unknown physical feature")
            values={k:interval(x,True) for k,x in v.items()}
            rate=(p[0]-d[1],p[1]-d[0])
            label="GROWTH" if rate[0]>0 else "DECAY" if rate[1]<0 else "UNRESOLVED"
            chi=None if d[0]<=0 else [min(a/b for a in p for b in d),max(a/b for a in p for b in d)]
            rows.append(dict(case=name,split=split,t=t,Z=z,P=p,D=d,values=values,
                             rate=rate,label=label,chi=chi,
                             upper=(t[1]-t[0])*max(Q(0),rate[1])/z[0]))
    need(len(rows)<=256 and {r["split"] for r in rows}=={"train","holdout"},"both splits; at most 256 windows")
    return rows

def classify(value,threshold,direction):
    if value[0]>threshold:
        return "GROWTH" if direction=="INCREASING" else "DECAY"
    if value[1]<threshold:
        return "DECAY" if direction=="INCREASING" else "GROWTH"
    return "UNRESOLVED"

def discover(rows):
    names=[k for k in NAMES if all(k in r["values"] for r in rows)]
    found=[]
    # Fit only the train cases. Holdout never changes the threshold.
    for e in candidates(names):
        train=[(feature(r["values"],e),r["label"]) for r in rows if r["split"]=="train" and r["label"]!="UNRESOLVED"]
        for direction in ("INCREASING","DECREASING"):
            low="DECAY" if direction=="INCREASING" else "GROWTH"
            high="GROWTH" if direction=="INCREASING" else "DECAY"
            left=[a[1] for a,l in train if l==low]
            right=[a[0] for a,l in train if l==high]
            if not left or not right or max(left)>=min(right):
                continue
            lo,hi=max(left),min(right)
            th=(lo+hi)/2
            counts={"MATCH":0,"COUNTEREXAMPLE":0,"UNRESOLVED":0}
            labels=set()
            for r in rows:
                if r["split"]!="holdout":
                    continue
                actual=r["label"]
                predicted=classify(feature(r["values"],e),th,direction)
                if actual=="UNRESOLVED" or predicted=="UNRESOLVED":
                    counts["UNRESOLVED"]+=1
                elif actual!=predicted:
                    counts["COUNTEREXAMPLE"]+=1
                else:
                    counts["MATCH"]+=1
                    labels.add(actual)
            status=("REFUTED_ON_SUPPLIED_WINDOWS" if counts["COUNTEREXAMPLE"] else
                    "FINITE_HOLDOUT_SUPPORTED" if counts["UNRESOLVED"]==0 and labels=={"GROWTH","DECAY"} else
                    "INSUFFICIENT_HOLDOUT")
            found.append({"powers":e,"direction":direction,"training_separation":[lo,hi],
                          "test_threshold":th,"holdout":counts,"status":status})
    # Deterministic output, no holdout tuning or winner selection.
    return found

def clock_budget(task):
    """Separate additive CLOCK threshold arithmetic, not enstrophy A."""
    need(set(task)=={"clock_threshold","clock_cases"},"invalid CLOCK task")
    threshold=q(task["clock_threshold"])
    need(threshold>0,"positive threshold")
    cases=task["clock_cases"]
    need(type(cases) is list and 1<=len(cases)<=32,"CLOCK cases")
    results={}
    for c in cases:
        need(type(c) is dict and set(c)=={"id","partial","extra"},"CLOCK case fields")
        name=c["id"]
        need(type(name) is str and 0<len(name)<=80 and name not in results,"unique ID")
        a,b=interval(c["partial"])
        need(a>=0,"nonnegative partial budget")
        x,y=interval(c["extra"])
        need(x>=0,"nonnegative extra budget")
        lower,upper=a+x,b+y
        verdict=("BELOW" if upper<threshold else
                 "AT_OR_ABOVE" if lower>=threshold else "UNRESOLVED")
        results[name]={"partial":[a,b],"extra":[x,y],"total":[lower,upper],
                       "reserve":[threshold-b,threshold-a],"verdict":verdict}
    return {"status":"UNKNOWN","scope":"conditional additive CLOCK arithmetic only",
            "global_regularity":"OPEN","physical_validation":False,
            "threshold":threshold,"cases":results,
            "memory":{"write":"NOT_STORED"}}

def run(task):
    if type(task) is dict and 'clock_threshold' in task:
        return clock_budget(task)
    rows=parse(task)
    bycase={}
    for r in rows:
        rec=bycase.setdefault(r["case"],{"split":r["split"],"time":[r["t"][0],r["t"][1]],"A_upper":Q(0),"windows":[]})
        rec["time"][1]=r["t"][1]
        rec["A_upper"]+=r["upper"]
        rec["windows"].append({"t":r["t"],"P_minus_D":r["rate"],"chi":r["chi"],
                               "label":r["label"],"A_upper_increment":r["upper"]})
    return {"status":"UNKNOWN","scope":"conditional global enstrophy balance on supplied windows",
            "interval_source":"USER_SUPPLIED_NOT_CERTIFIED","physical_validation":False,
            "global_regularity":"OPEN","memory":{"write":"NOT_STORED"},
            "conditional_formula":"Z(t_end) <= Z(t_start) exp(A_upper); assumes valid continuum enclosures and Z'=P-D",
            "cases":bycase,"candidates":discover(rows)}

def encode(value):
    if isinstance(value,Q):
        return str(value)
    raise TypeError("not serializable")

if __name__=="__main__":
    req=json.loads(Path(sys.argv[1]).read_text())
    if req.get("action")=="execute":
        req=req["task"]
    need(req.get("kind")=="critical_bound","invalid task kind")
    print(json.dumps(run(req["task"]),default=encode,allow_nan=False))
