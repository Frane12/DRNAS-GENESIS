#!/usr/bin/env python3
"""NS construction campaign: certified routes, then experimental reference synthesis.
Only claims returned by the existing NHC gate are classified as verified.
"""
import argparse
from copy import deepcopy
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
CLAIM = "NS_PERIODIC_REGULARITY_CERTIFIED"
METHODS = ("vector_abel", "time_ordered", "local_bootstrap", "shear_switch")
def mode(k, a, wave="sin"):
    assert sum(x*F(y) for x,y in zip(k,a)) == 0
    return {"k":k,"amplitude":a,"wave":wave}
def datum(j=16, a=None, k=(0,1,1), direction=(1,0,0), phase="cos"):
    modes=[mode([1,0,0],[0,2,0]),mode([0,0,j],[8,0,0]),
           mode([0,1,j],[8,0,0]),mode([1,0,j],[0,8,0])]
    if a is not None:
        modes.append(mode(list(k),[str(F(a)*v) for v in direction],phase))
    return {"kind":"navier_stokes","viscosity":1,"modes":modes,"max_order":2}
def write(path, obj):
    path.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
def run_trial(out, name, task, seconds):
    target=out/name
    target.mkdir(parents=True,exist_ok=True)
    proposal={"schema_version":"1.0","action":"execute","user_message":name,
        "summary":"NS construction route comparison","assumptions":[],"task":task}
    path=target/"input.json";write(path,proposal)
    t=time.monotonic()
    try:
        p=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(path),
                          "--out",str(target/"runs"),"--seconds",str(seconds)],
                         cwd=ROOT,capture_output=True,text=True,timeout=seconds+15)
        (target/"stderr.log").write_text(p.stderr)
        (target/"stdout.log").write_text(p.stdout)
        res=json.loads(p.stdout)
        claims=[c for c in res.get("claims",[]) if c.get("claim")==CLAIM]
        row={"id":name,"method":task.get("method","order2"),"state":res.get("job_state"),
             "reason":res.get("reason"),"verdict":res.get("verdict"),
             "verified":res.get("verdict")=="VERIFIED_CLAIMS" and bool(claims),
             "claims":claims,"diagnostics":res.get("navier_stokes"),
             "returncode":p.returncode}
    except (subprocess.TimeoutExpired,ValueError,OSError) as e:
        row={"id":name,"method":task.get("method","order2"),"verified":False,
             "state":"ERROR_OR_TIMEOUT","reason":str(e)}
    row["seconds"]=round(time.monotonic()-t,3)
    write(target/"summary.json",row)
    print(json.dumps({k:v for k,v in row.items() if k not in ("claims","diagnostics")}),flush=True)
    return row
def prototype(out, task, seconds):
    # Research-only: generate rational reference coefficients outside the fixed
    # registered recipe grid. Never publish a proof claim from this route.
    sys.path.insert(0,str(ROOT/"runtime/core"))
    from integration import ns_fourier as ns, ns60
    from math import ceil
    deadline=time.monotonic()+seconds
    def check():
        if time.monotonic()>=deadline: raise TimeoutError()
    results=[]; seen=set()
    def evaluate(a,b):
        check()
        if (a,b) in seen or a<0 or b<0 or a>2 or b>2:return
        seen.add((a,b))
        ref=ns60.recipe(w,a,b,F(0),"none",check)
        if ns.initial(ref)!=ns.initial(w) or any(ns.dot(k,v) for (k,_,_,_),v in ref.items()):
            raise ArithmeticError("reference invariant")
        defect=ns60.direct_defect(ref,check)
        B,J=ns60.majorants(ref,defect,check)
        scores=[]
        for q in ns.CAPS:
            check()
            val=ns.ratio_bound(B,J,q)
            if val is not None:scores.append((val,q))
        row={"alpha":str(a),"beta":str(b),"B":str(B),"J":str(J),
             "reference_terms":len(ref),"defect_terms":len(defect)}
        if scores:
            val,q=min(scores)
            row.update(ratio_upper_ppm=ceil(val*1000000),cap=str(q),
                       candidate_below_one=val<1)
        results.append(row)
    reason="SEARCH_COMPLETE"
    try:
        _,_,w=ns.parse(task)
        for a,b in [(F(1),F(1)),(F(1),F(3,4)),(F(3,4),F(3,4))]:
            evaluate(a,b)
        for step in [F(1,8),F(1,16),F(1,32)]:
            ranked=[r for r in results if "ratio_upper_ppm" in r]
            if not ranked:break
            best=min(ranked,key=lambda r:r["ratio_upper_ppm"])
            a,b=F(best["alpha"]),F(best["beta"])
            for da,db in [(step,0),(-step,0),(0,step),(0,-step)]:
                evaluate(a+da,b+db)
    except (TimeoutError,ns.WorkLimit,ArithmeticError,ValueError) as e:
        reason=type(e).__name__
    result={"classification":"RESEARCH_ONLY_NO_NHC","reason":reason,"attempts":results,
            "best":min((r for r in results if "ratio_upper_ppm" in r),
                       key=lambda r:r["ratio_upper_ppm"],default=None)}
    write(out/"prototype.json",result)
    print(json.dumps({"prototype":result},ensure_ascii=False),flush=True)
    return result
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=int,default=45);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
    rows=[]
    def trial(name,field,method=None):
        task=deepcopy(field)
        if method:task.update(max_order=3,method=method)
        r=run_trial(out,name,task,a.seconds)
        rows.append(r);write(out/"trials.json",rows);return r
    control=trial("control_j16",datum())
    if not control["verified"]:
        write(out/"campaign02.json",{"status":"CONTROL_FAILED","trials":rows})
        return 1
    cases={"j15":datum(15),"a1_8":datum(a="1/8"),"a23_64":datum(a="23/64")}
    for name,field in cases.items():
        for method in METHODS:trial(name+"_"+method,field,method)
    # Choose a method by actual successes, with a deterministic fallback for ties.
    # No certificate score from different methods is treated as comparable.
    counts={m:sum(r["verified"] for r in rows if r["method"]==m) for m in METHODS}
    chosen=max(METHODS,key=lambda m:counts[m])
    # Same amplitude, alternative frequency, polarization and phase: change geometry.
    variants={"high_frequency":datum(a="1/8",k=(0,1,16)),
              "vertical_polarization":datum(a="1/8",k=(0,1,1),direction=(0,1,-1)),
              "phase_sine":datum(a="1/8",phase="sin")}
    # high_frequency would duplicate only sin at k=(0,1,16); cosine is distinct.
    for name,field in variants.items():
        r=trial(name+"_"+chosen,field,chosen)
        if r["verified"]:trial(name+"_fresh_replay",field,chosen)
    proto=prototype(out,cases["a1_8"],90)
    write(out/"campaign02.json",{"status":"COMPLETED","control_verified":True,
         "method_success_counts":counts,"selected_method":chosen,"trials":rows,
         "prototype":proto,"scope":"Individual periodic data only; prototype not NHC certified."})
    return 0
if __name__=="__main__":sys.exit(main())
