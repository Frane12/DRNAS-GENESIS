#!/usr/bin/env python3
"""Frozen adapter: verified canonical input, sharded independent reference.
No candidate outputs read. Numerical convergence envelopes only, not interval certificates.
"""
import json,argparse,hashlib,math,sys
from pathlib import Path
import numpy as np
from INDEPENDENT_REFERENCE_SPATIAL_QSP_7_5 import arr_modes,raw,SP,VS
def interval(v,scale):
    center=v[-1]
    radius=8*max(abs(v[2]-v[1]),abs(v[1]-v[0]))+128*np.finfo(float).eps*max(abs(center),scale,1e-300)
    lo=center-radius;hi=center+radius
    return dict(center=center,radius=radius,lower=lo,upper=hi,classification="positive" if lo>0 else "negative" if hi<0 else "zero-containing")
def sum_interval(parts,center):
    rad=math.fsum(x["radius"] for x in parts)
    return dict(center=center,radius=rad,lower=center-rad,upper=center+rad,classification="positive" if center-rad>0 else "negative" if center+rad<0 else "zero-containing")
def divide_interval(x,d):
    if d["lower"]<=0:return None
    vals=[a/b for a in [x["lower"],x["upper"]] for b in [d["lower"],d["upper"]]]
    return dict(lower=min(vals),upper=max(vals),classification="positive" if min(vals)>0 else "negative" if max(vals)<0 else "zero-containing")
def run_field(c,grids,nus):
    modes=c["modes"];eps=float(c.get("epsilon",1/16))
    out=[]
    for nu in nus:
        rr=[raw(arr_modes(modes,n),nu,eps) for n in grids]
        z={"id":c.get("id"),"nu":nu,"grids":grids,"reference":rr[-1],"status":"NUMERICAL_ONLY","intervals":{}}
        D=z["intervals"]
        dvals=[2*nu**2*x["c"]**2*x["Be"] for x in rr]
        den=interval(dvals,max(dvals)) if nu>0 else None;z["denominator_interval"]=den
        for name in ["Qsp","QKsp"]:
            d=D[name]={}
            for key in SP:d[key]=interval([x[name]["raw_terms"][key] for x in rr],max(x[name]["pointwise_abs_scales"][key] for x in rr))
            d["raw_total"]=sum_interval(list(d.values()),rr[-1][name]["raw_total"])
            d["normalized_total"]=divide_interval(d["raw_total"],den) if nu>0 else None
        d=D["V_components"]={}
        for key in VS:d[key]=interval([x["V_components"][key] for x in rr],nu**2*max(x["V_abs_unscaled"][key] for x in rr))
        D["V_total"]=sum_interval(list(d.values()),rr[-1]["V_total"])
        out.append(z)
    return out
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("fixture");p.add_argument("output");p.add_argument("--shard",type=int,required=True);p.add_argument("--shards",type=int,required=True);a=p.parse_args()
    buf=Path(a.fixture).read_bytes();src=json.loads(buf);cases=src["cases"] if isinstance(src,dict) and "cases" in src else src
    if isinstance(src,dict):nus_global=src.get("viscosities",[1e-2,1e-4,1e-6,1e-8,0.])
    else:nus_global=[1e-2,1e-4,1e-6,1e-8,0.]
    rows=[]
    for i,c in enumerate(cases):
        if i%a.shards!=a.shard:continue
        K=max(max(abs(int(x)) for x in m["k"]) for m in c["modes"])
        # Freeze resolution from input frequency, not any observed output.
        g0=max(32,int(math.ceil((6*K+1)/8))*8);g1=max(48,int(math.ceil(1.5*g0/8))*8);g2=max(64,2*g0)
        nus=[float(c["nu"])] if "nu" in c else [float(x) for x in nus_global]
        rows.extend(run_field(c,[g0,g1,g2],nus));print("reference",i,c.get("id"),flush=True)
    json.dump(dict(fixture_sha256=hashlib.sha256(buf).hexdigest(),shard=a.shard,shards=a.shards,rows=rows),open(a.output,"w"),indent=2,allow_nan=False)
