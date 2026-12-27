#!/usr/bin/env python3
"""Compare independently computed reference and NEMESIS numerical intervals AFTER both locked.
No actual interval-certification claim for arbitrary field grids. Mutation checks are deterministic
transforms of candidate coordinates, not new PDE or independent physical fields.
"""
import json,argparse,math
from pathlib import Path
import numpy as np
from INDEPENDENT_REFERENCE_SPATIAL_QSP_7_5 import SP,VS
from INDEPENDENT_REFERENCE_PANEL_ADAPTER import interval,sum_interval,divide_interval
def key(f):return (f["field_sha"],float(f["nu"]))
def excludes(a,b):return a["upper"]<b["lower"] or b["upper"]<a["lower"]
def same_sign(a,b):
    if a["lower"]>0 and b["lower"]>0:return "positive"
    if a["upper"]<0 and b["upper"]<0:return "negative"
    return "unresolved"
def sign_range(lo,hi):return "positive" if lo>0 else "negative" if hi<0 else "zero-containing"
def transform(x,f):
    a=x["lower"]*f;b=x["upper"]*f
    lo=min(a,b);hi=max(a,b)
    return dict(lower=lo,upper=hi,classification=sign_range(lo,hi))
def shift(x,d):
    lo=x["lower"]+d;hi=x["upper"]+d
    return dict(lower=lo,upper=hi,classification=sign_range(lo,hi))
def abs_interval(x):
    lo=x["lower"];hi=x["upper"]
    return (0 if lo<=0<=hi else min(abs(lo),abs(hi)),max(abs(lo),abs(hi)))
def cancellation(d):
    # True arithmetic condition number only of the physical signed coordinates,
    # distinct from synthetic manufactured stress.
    lo,hi=abs_interval(d["raw_total"])
    vals=[abs_interval(d[k]) for k in SP]
    sl=sum(x[0] for x in vals);sh=sum(x[1] for x in vals)
    return dict(lower=sl/hi if hi>0 else None,upper=sh/lo if lo>0 else None,total_sign=d["raw_total"]["classification"])
def files(path):return [Path(path)] if Path(path).is_file() else sorted(Path(path).rglob("*.json"))
def read_ref(path):
    out={};unresolved=[]
    for p in files(path):
        obj=json.load(open(p))
        if not isinstance(obj,dict) or "rows" not in obj:continue
        for f in obj["rows"]:
            if f["status"]!="evaluated":unresolved.append(f["field_sha"]);continue
            for r in f["rows"]:
                k=(f["field_sha"],float(r["nu"]));assert k not in out
                out[k]=r
    return out,unresolved
def read_direct(path):
    out={};unresolved=[]
    for p in files(path):
        obj=json.load(open(p))
        if not isinstance(obj,dict) or "rows" not in obj:continue
        for f in obj["rows"]:
            if f["status"]!="evaluated":unresolved.append(f["field_sha"]);continue
            lo=f["low"];hi=f["high"]
            for x,y,z in zip(lo["rows"],hi["rows"],f["checks"]):
                k=(f["field_sha"],float(y["nu"]));assert k not in out
                out[k]=dict(lo=x,hi=y,check=z,loBase=lo,hiBase=hi)
    return out,unresolved
def observed_interval(a,b,scale):
    # Only two direct grids available: duplicate low so frozen 8x diff rule remains.
    return interval([a,a,b],max(scale,abs(a),abs(b)))
def flat_intervals(r,d):
    R={};C={};nu=float(r["nu"])
    for q in ["Qsp","QKsp"]:
        for s in SP:
            name=q+"."+s;R[name]=r["intervals"][q][s]
            a=d["lo"]["terms"][q]["raw"][s];b=d["hi"]["terms"][q]["raw"][s]
            scale=r["reference"][q]["pointwise_abs_scales"][s]
            C[name]=observed_interval(a,b,scale)
    for s in VS:
        name="V."+s;R[name]=r["intervals"]["V_components"][s]
        a=d["lo"]["Fisher"][s];b=d["hi"]["Fisher"][s]
        scale=nu**2*r["reference"]["V_abs_unscaled"][s];C[name]=observed_interval(a,b,scale)
    return R,C
def totals(r,d,C):
    out={};nu=float(r["nu"])
    for q in ["Qsp","QKsp"]:
        cs=[C[q+"."+s] for s in SP]
        ct=sum_interval(cs,math.fsum(x["center"] for x in cs))
        if nu>0:
            den=[]
            for e in [d["loBase"],d["hiBase"]]:
                den.append(2*nu**2*(e["Z"]/e["U"])**2*e["Be"])
            di=observed_interval(den[0],den[1],max(den));cn=divide_interval(ct,di)
        else:cn=None
        rt=r["intervals"][q]["raw_total"];rn=r["intervals"][q]["normalized_total"]
        out[q]=dict(raw_compatible=not excludes(rt,ct),normalized_compatible=(not excludes(rn,cn) if rn is not None and cn is not None else None),reference_cancellation=cancellation(r["intervals"][q]))
    return out
def compare(ref,direct):
    R,C=flat_intervals(ref,direct)
    mismatches=[n for n in R if excludes(R[n],C[n])]
    signs={n:same_sign(R[n],C[n]) for n in R}
    # Test omission, wrong sign, x2 independently for every raw coordinate. Skip as
    # unresolvable baseline if original coordinates already disagree. Never force
    # a sign when intervals overlap or the matched value lies below error.
    muts=[]
    if not mismatches:
        for name in R:
            for label,f in [("omit",0.),("flip",-1.),("double",2.)]:
                muts.append(dict(coordinate=name,mutation=label,rejected=excludes(R[name],transform(C[name],f))))
        # Total-preserving pair perturbation stress on each actual Q vector:
        # shift largest |component| by +δ, next by −δ. Set δ from absolute scale
        # and requested ratios; this is synthetic arithmetic on real coordinates,
        # not actual physical cancellation ratio.
        for q in ["Qsp","QKsp"]:
            keys=sorted([q+"."+s for s in SP],key=lambda n:abs(C[n]["center"]),reverse=True)
            a,b=keys[:2]
            scale=sum(abs(C[k]["center"]) for k in keys)
            for ratio in [1e6,1e9,1e12]:
                dd=scale/ratio
                muts.append(dict(coordinate=[a,b],mutation="synthetic_balanced_"+str(ratio),rejected=excludes(R[a],shift(C[a],dd)) or excludes(R[b],shift(C[b],-dd))))
    return dict(mismatches=mismatches,signs=signs,mutations=muts,totals=totals(ref,direct,C),direct_grid_gate=direct["check"]["gate"])
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("reference");p.add_argument("direct");p.add_argument("output");a=p.parse_args()
    R,ru=read_ref(a.reference);D,du=read_direct(a.direct)
    rows=[]
    for k in sorted(R.keys()&D.keys()):
        rows.append(dict(field_sha=k[0],nu=k[1],**compare(R[k],D[k])))
    report=dict(scope="NUMERICAL_ONLY; interval exclusion empirical, not outward certification",matched=len(rows),
                reference_only=[list(k) for k in sorted(R.keys()-D.keys())],direct_only=[list(k) for k in sorted(D.keys()-R.keys())],
                unresolved_reference=ru,unresolved_direct=du,rows=rows)
    json.dump(report,open(a.output,"w"),indent=2,allow_nan=False,default=lambda v: v.item() if isinstance(v,np.generic) else (_ for _ in ()).throw(TypeError(type(v).__name__)))
    print("MATCHED",len(rows),"MISMATCH_ROWS",sum(bool(x["mismatches"]) for x in rows),"MUTATION_REJECTED",sum(y["rejected"] for x in rows for y in x["mutations"]),"MUTATION_TOTAL",sum(len(x["mutations"]) for x in rows))
