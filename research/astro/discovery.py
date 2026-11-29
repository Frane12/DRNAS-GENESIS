"""Bounded, dimension-typed symbolic discovery. No eval, code execution or holdout feedback."""
import itertools
import json
import math
import time
from pathlib import Path
import numpy as np

ZERO=(0,0,0) # length, mass, time
def dimadd(a,b,sign=1):return tuple(x+sign*y for x,y in zip(a,b))
def dimension(v):
    if type(v) is not list or len(v)!=3 or any(type(x) is not int or abs(x)>8 for x in v):raise ValueError("Invalid dimension [L,M,T]")
    return tuple(v)

def synthesize(task,seconds=60):
    if type(task) is not dict or set(task)-{"variables","target_dimension","train","holdout","max_nodes","budget","beam"}:raise ValueError("Unsupported search task")
    variables=task["variables"]
    if type(variables) is not dict or not 1<=len(variables)<=12 or any(not k.isidentifier() or len(k)>24 for k in variables):raise ValueError("Invalid variables")
    dims={k:dimension(v) for k,v in variables.items()}
    target=dimension(task["target_dimension"])
    max_nodes=task.get("max_nodes",9);budget=task.get("budget",30000);beam=task.get("beam",48)
    if type(max_nodes) is not int or not 3<=max_nodes<=15 or type(budget) is not int or not 100<=budget<=200000 or type(beam) is not int or not 4<=beam<=128:raise ValueError("Invalid search limits")
    if not math.isfinite(seconds) or not 0<seconds<=600:raise ValueError("Invalid deadline")
    def dataset(rows):
        if type(rows) is not list or not 8<=len(rows)<=5000:raise ValueError("Dataset must contain 8..5000 rows")
        if any(type(r) is not dict or set(r)!=set(dims)|{"target"} or any(type(v) not in (int,float) or not math.isfinite(v) for v in r.values()) for r in rows):raise ValueError("Invalid data row")
        return {k:np.array([r[k] for r in rows],dtype=float) for k in [*dims,"target"]}
    if "target" in dims:raise ValueError("Reserved variable name")
    train=dataset(task["train"]);test=dataset(task["holdout"])
    if {tuple(r[k] for k in dims) for r in task["train"]}&{tuple(r[k] for k in dims) for r in task["holdout"]}:raise ValueError("Overlapping inputs")
    y=train["target"];scale=max(float(np.sqrt(np.mean(y*y))),1e-30)
    start=time.monotonic()
    # Expressions are immutable typed tuples. Each operator is explicitly interpreted.
    def interpret(e,data):
        op=e[0]
        if op=="var":return data[e[1]]
        if op=="const":return np.full(len(data["target"]),e[1])
        a=interpret(e[1],data)
        if op=="sqrt":return np.sqrt(a)
        if op=="abs":return np.abs(a)
        if op=="atan":return np.arctan(a)
        if op=="log":return np.log(a)
        b=interpret(e[2],data)
        if op=="+":return a+b
        if op=="-":return a-b
        if op=="*":return a*b
        if op=="/":return a/b
        raise ValueError("Unknown operator")
    def show(e):
        if e[0] in ("var","const"):return str(e[1])
        if len(e)==2:return e[0]+"("+show(e[1])+")"
        return "("+show(e[1])+e[0]+show(e[2])+")"
    def loss(values):
        return float(np.sqrt(np.mean((values-y)**2))/scale)
    levels={};seen=set();best=[];attempts=0;rejected=0;exhausted=False
    def submit(e,d,n,values):
        nonlocal attempts,rejected,exhausted
        if attempts>=budget or time.monotonic()-start>=seconds:exhausted=True;return
        attempts+=1
        if e in seen:return
        seen.add(e)
        if any(abs(x)>12 for x in d) or not np.isfinite(values).all() or np.max(np.abs(values))>1e100:
            rejected+=1;return
        # Dimensionless shape similarity allows intermediate dimensional factors to survive.
        norm=max(float(np.linalg.norm(values)),1e-30)
        yn=max(float(np.linalg.norm(y)),1e-30)
        shape=float(np.linalg.norm(values/norm-y/yn))
        error=loss(values) if d==target else shape
        if not math.isfinite(error):return
        pool=levels.setdefault(n,{}).setdefault(d,[])
        pool.append((error,e,values));pool.sort(key=lambda q:(q[0],show(q[1])))
        if len(pool)>beam:pool.pop()
        if d==target:
            best.append((error,n,e));best.sort(key=lambda q:(q[0],q[1],show(q[2])))
            if len(best)>beam:best.pop()
    with np.errstate(all="ignore"):
        for k,d in dims.items():submit(("var",k),d,1,train[k])
        for v in (0.,1.,2.,3.,.5,-1.,math.pi):submit(("const",v),ZERO,1,np.full(len(y),v))
        for n in range(2,max_nodes+1):
            if exhausted:break
            for d,pool in list(levels.get(n-1,{}).items()):
                for _,e,a in pool:
                    for op,dd,v in [("abs",d,np.abs(a))]+([("sqrt",tuple(x//2 for x in d),np.sqrt(a))] if all(x%2==0 for x in d) else [])+([("atan",ZERO,np.arctan(a)),("log",ZERO,np.log(a))] if d==ZERO else []):
                        submit((op,e),dd,n,v)
                        if exhausted:break
                    if exhausted:break
                if exhausted:break
            for left in range(1,n-1):
                if exhausted:break
                right=n-1-left
                for da,pa in list(levels.get(left,{}).items()):
                    if exhausted:break
                    for db,pb in list(levels.get(right,{}).items()):
                        if exhausted:break
                        for _,ea,a in pa:
                            if exhausted:break
                            for _,eb,b in pb:
                                for op,d,v in [("*",dimadd(da,db),a*b),("/",dimadd(da,db,-1),a/b)]+([("+",da,a+b),("-",da,a-b)] if da==db else []):
                                    if op in ("+","*") and show(ea)>show(eb):continue
                                    submit((op,ea,eb),d,n,v)
                                    if exhausted:break
                                if exhausted:break
            if best and best[0][0]<1e-10:break
    if not best:return {"job_state":"COMPLETED","verdict":"UNKNOWN","claims":[],"attempts":attempts,"rejected":rejected,"physical_validation":False}
    # Only the single preselected expression accesses holdout. No retry using holdout.
    error,n,e=best[0]
    with np.errstate(all="ignore"):pred=interpret(e,test)
    den=max(float(np.sqrt(np.mean(test["target"]**2))),1e-30)
    hold=float(np.sqrt(np.mean((pred-test["target"])**2))/den) if np.isfinite(pred).all() else None
    if hold is not None and not math.isfinite(hold):hold=None
    return {"job_state":"COMPLETED","verdict":"RESEARCH_ONLY","claims":[],"physical_validation":False,"memory":{"write":"NOT_STORED"},"expression":show(e),"ast":e,"dimension":list(target),"nodes":n,"train_relative_rmse":error,"holdout_relative_rmse":hold,"holdout_gate":hold is not None and hold<.001,"attempts":attempts,"rejected":rejected,"budget_or_time_exhausted":exhausted,"elapsed_s":time.monotonic()-start,"limitations":["Scalar typed grammar, bounded beam search; not exhaustive and not arbitrary native code generation.","Empirical fit is not proof; domain, invariants, causality and physical admissibility require separate verification. Holdout used once for chosen expression."]}

def example():
    # Synthetic target computed directly from the known Newton law.
    # Synthetic exercise only, no real asteroid risk inference.
    rng=np.random.default_rng(1206)
    def make(n):
        rows=[]
        for _ in range(n):
            mu=float(rng.uniform(1e4,1e6));r=float(rng.uniform(1e3,1e5))
            rows.append({"mu":mu,"r":r,"target":mu/r**2})
        return rows
    return {"variables":{"mu":[3,0,-2],"r":[1,0,0]},"target_dimension":[1,0,-2],"train":make(32),"holdout":make(24),"max_nodes":7,"budget":30000,"beam":32}

def run(task,out,seconds=60):
    result=synthesize(task if task else example(),seconds)
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    (out/"discovery.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
