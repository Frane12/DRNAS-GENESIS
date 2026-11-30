#!/usr/bin/env python3
"""Finite directional search and independent numerical refinement for periodic MHD."""
import argparse,json,math,sys
from pathlib import Path
import numpy as np
from ns_mhd import run,compare,control

DIRS={
    "z":[0,0,1],"diag":[1,1,1],"face":[1,1,0],
    "mixed":[1,1,-1],"skew":[1,2,3],"near_diag":[1,1,2],
    "opposite_face":[1,-1,0],"x":[1,0,0],
}
AMPS=[.5,1.,1.5,2.]
CASES=["tg","cyclic"]
def dump(p,obj):p.write_text(json.dumps(obj,indent=2,allow_nan=False))
def emit(tag,obj):print(tag,json.dumps(obj,allow_nan=False),flush=True)
def score(r,b):
    return .65*r["BKM_sampled"]/b["BKM_sampled"]+.35*r["peak_M"]/b["peak_M"]
def decorate(r):
    r["summary"]["peak_current"]=max(q["Mcurrent"] for q in r["trace"])
    r["summary"]["peak_magnetic_energy"]=max(q["Kb"] for q in r["trace"])
    return r
def one(n,case,amp,direction,T,factor,nu,eta):
    return decorate(run(n,nu,eta,case,amp,DIRS[direction],0.,T,factor))
def screen(a):
    a.out.mkdir(parents=True,exist_ok=True)
    c=control();dump(a.out/"control.json",c)
    baseline=one(32,a.case,0.,"z",4.,1.,.02,.02)
    dump(a.out/"baseline.json",baseline)
    if not baseline["summary"]["audit_pass"]:raise RuntimeError("baseline audit")
    rows=[]
    for name in DIRS:
        r=one(32,a.case,a.amp,name,4.,1.,.02,.02)
        dump(a.out/(name+".json"),r)
        s=r["summary"]
        row=dict(case=a.case,amp=a.amp,direction=name,vector=DIRS[name],score=score(s,baseline["summary"]),
                 baseline=baseline["summary"],summary=s)
        rows.append(row);emit("MHD_OPT_SCREEN",row)
    dump(a.out/"screen.json",dict(case=a.case,amp=a.amp,rows=rows))
    if not all(r["summary"]["audit_pass"] for r in rows):raise RuntimeError("screen audit")
def pareto(rows):
    # Include field energy, sampled peak and integrated vorticity, all minimized.
    def v(r):return (r["amp"]**2/2,r["summary"]["peak_M"],r["summary"]["BKM_sampled"])
    def dominates(a,b):return all(x<=y for x,y in zip(v(a),v(b))) and any(x<y for x,y in zip(v(a),v(b)))
    return [dict(amp=r["amp"],direction=r["direction"],score=r["score"]) for r in rows if not any(dominates(q,r) for q in rows)]
def select(a):
    screens=[json.loads(p.read_text()) for p in sorted(a.root.glob("*/screen.json"))]
    expected={(c,b) for c in CASES for b in AMPS}
    if {(s["case"],s["amp"]) for s in screens}!=expected or len(screens)!=len(expected):
        raise RuntimeError("incomplete or duplicate screen shards")
    by={c:{} for c in CASES}
    for s in screens:
        if len(s["rows"])!=len(DIRS) or {r["direction"] for r in s["rows"]}!=set(DIRS):
            raise RuntimeError("incomplete direction screen")
        for r in s["rows"]:
            if not (r["summary"]["audit_pass"] and r["baseline"]["audit_pass"]):raise RuntimeError("failed screen audit")
            by[s["case"]][(s["amp"],r["direction"])]=r
    keys=list(by[CASES[0]])
    # Score first, lower guide-field energy second. Coarse-screen rankings are provisional.
    robust=sorted(keys,key=lambda k:(max(by[c][k]["score"] for c in CASES),k[0],k[1]))
    winner=robust[0];matrix=[];rankings={}
    for c in CASES:
        ranked=sorted(keys,key=lambda k:(by[c][k]["score"],k[0],k[1]))
        cmp_dir="z" if winner[1]!="z" else "diag"
        alt=next(k for k in ranked if k not in (winner,(winner[0],cmp_dir)))
        for role,(amp,direction) in (("zero",(0.,"z")),("common",winner),("alternate",alt),("orientation",(winner[0],cmp_dir))):
            matrix.append(dict(id=c+"-"+role,case=c,role=role,amp=amp,direction=direction))
        rankings[c]=[dict(amp=k[0],direction=k[1],score=by[c][k]["score"],
                       peak=by[c][k]["summary"]["peak_M"],integral=by[c][k]["summary"]["BKM_sampled"],
                       tail=max(by[c][k]["summary"]["max_tail_u"],by[c][k]["summary"]["max_tail_b"]))
                     for k in ranked]
    report=dict(screen_count=sum(len(s["rows"]) for s in screens),winner=dict(amp=winner[0],direction=winner[1],
        score=max(by[c][winner]["score"] for c in CASES)),rankings=rankings,
        pareto={c:pareto(list(by[c].values())) for c in CASES},matrix={"include":matrix},
        scope="Best finite coarse-screen candidate only; selection bias and coarse resolution require confirmation.")
    dump(a.out,report);emit("MHD_OPT_SELECTION",report)
    with a.github_output.open("a") as f:f.write("matrix="+json.dumps(report["matrix"],separators=(",",":"))+"\n")
def confirm(a):
    a.out.mkdir(parents=True,exist_ok=True)
    records={}
    # Extend horizon to six and test actual half CFL/diffusion cap.
    for label,n,factor in (("coarse",48,1.),("fine",64,1.),("half",48,.5)):
        r=one(n,a.case,a.amp,a.direction,6.,factor,.02,.02)
        dump(a.out/(label+".json"),r);records[label]=r
    x,y,z=[records[k]["summary"] for k in ("coarse","fine","half")]
    sp=compare(records["coarse"],records["fine"]);tm=compare(records["coarse"],records["half"])
    # Current density is also a safety-relevant optimization tradeoff, not only vorticity.
    for d,p,q in ((sp,x,y),(tm,x,z)):
        d["peak_current"]=abs(p["peak_current"]-q["peak_current"])/max(q["peak_current"],1e-4)
    audit=all(q["audit_pass"] for q in (x,y,z))
    valid=audit and max(sp.values())<=.02 and max(tm.values())<=.02 and max(y["max_tail_u"],y["max_tail_b"])<=.01 and z["steps"]/x["steps"]>=1.8 and z["maxdt"]/x["maxdt"]<=.55
    # Compare screen horizon separately, with the longer horizon retained.
    t4=[q for q in records["fine"]["trace"] if q["t"]<=4+1e-10]
    p4=max(q["Momega"] for q in t4);b4=float(np.trapezoid([q["Momega"] for q in t4],[q["t"] for q in t4]))
    report=dict(id=a.case+"-"+a.role,case=a.case,role=a.role,amp=a.amp,direction=a.direction,vector=DIRS[a.direction],
      fine=y,space=sp,time=tm,step_ratio=z["steps"]/x["steps"],dt_ratio=z["maxdt"]/x["maxdt"],
      horizon4=dict(peak_M=p4,BKM_sampled=b4),audit_pass=audit,
      status="NUMERICALLY_RESOLVED_ON_TESTED_GRIDS" if valid else "UNKNOWN_REFINEMENT_REQUIRED",
      universal_regularity="UNKNOWN")
    dump(a.out/"summary.json",report);emit("MHD_OPT_CONFIRM",report)
    if not audit:raise RuntimeError("confirmation audit")
def collect(a):
    rows={r["id"]:r for r in (json.loads(p.read_text()) for p in sorted(a.root.glob("*/summary.json")))}
    comparisons=[]
    for c in CASES:
        base=rows.get(c+"-zero")
        if not base:continue
        for role in ("common","alternate","orientation"):
            r=rows.get(c+"-"+role)
            if not r:continue
            f,b=r["fine"],base["fine"]
            comparisons.append(dict(id=r["id"],case=c,role=role,amp=r["amp"],direction=r["direction"],
              score6=score(f,b),score4=score(r["horizon4"],base["horizon4"]),
              peak_ratio=f["peak_M"]/b["peak_M"],integral_ratio=f["BKM_sampled"]/b["BKM_sampled"],
              end_ratio=f["end_M"]/b["end_M"],peak_current=f["peak_current"],
              guide_energy=r["amp"]**2/2,viscous_loss=f["viscous_loss"],resistive_loss=f["resistive_loss"],
              reversible_exchange=f["exchange_sign_reversal"],
              paired_resolved=r["status"]==base["status"]=="NUMERICALLY_RESOLVED_ON_TESTED_GRIDS"))
    common=[r for r in comparisons if r["role"]=="common"]
    report=dict(expected=8,completed=len(rows),comparisons=comparisons,rows=rows,
      common_robust_improvement=bool(len(common)==2 and all(r["paired_resolved"] and r["score6"]<1 and r["score4"]<1 for r in common)),
      universal_regularity="UNKNOWN",registered_nhc_certificate=False,
      scope="Fixed two flow families, sampled grid maxima and horizons 4/6; no universal optimum, no physical hardware claim.")
    dump(a.out,report);emit("MHD_OPT_SUMMARY",report)
def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest="action",required=True)
    q=sub.add_parser("screen");q.add_argument("--case",choices=CASES,required=True);q.add_argument("--amp",type=float,choices=AMPS,required=True);q.add_argument("--out",type=Path,required=True)
    q=sub.add_parser("select");q.add_argument("--root",type=Path,required=True);q.add_argument("--out",type=Path,required=True);q.add_argument("--github-output",type=Path,required=True)
    q=sub.add_parser("confirm");q.add_argument("--case",choices=CASES,required=True);q.add_argument("--role",choices=("zero","common","alternate","orientation"),required=True);q.add_argument("--amp",type=float,required=True);q.add_argument("--direction",choices=DIRS,required=True);q.add_argument("--out",type=Path,required=True)
    q=sub.add_parser("collect");q.add_argument("--root",type=Path,required=True);q.add_argument("--out",type=Path,required=True)
    a=p.parse_args();globals()[a.action](a)
if __name__=="__main__":main()
