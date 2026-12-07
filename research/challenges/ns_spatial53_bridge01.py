#!/usr/bin/env python3
"""SPATIAL53-BRIDGE01: conditional same-slab comparison, no new PDE claim.

Use the current SPATIAL48 R3 compact slab receipt and the unchanged
ADAPTIVE53 scalar upper rate. Replace the restrictive growth-search
cap by a bounded geometric partition of the scalar comparison integral.
All right sums are exact outward rational lower bounds. No fresh
trajectory, handoff, global regularity, or independent residual audit.
"""
import argparse
import json
from fractions import Fraction as Q
from pathlib import Path
import ns_adaptive49 as old
import ns_adaptive53 as a53

SCOPE = "SPATIAL53_BRIDGE01_CONDITIONAL_RECEIPT_COMPARISON_ONLY"
EXPECTED = {
    Q(1,1000): Q("3259267161500000003/500000000000000000"),
    Q(1,100): Q("3561758077000000003/500000000000000000"),
}
KS = (1,2,4)
PARTS = 16
req = old.req

def read_receipt(path):
    s = json.loads(path.read_text())
    req(s["scope"] == "SPATIAL48_CONTINUOUS_SLAB_CONDITIONAL_STABILITY_ONLY", "source scope")
    h,R = Q(s["h"]),Q(s["exact_R"])
    req(h in EXPECTED and R == EXPECTED[h], "pinned source residual")
    req(s["universal_regularity"] == "UNKNOWN", "source scope overclaim")
    b = {key:Q(s["bounds"][key]) for key in ("mu","G","H")}
    req(min(b.values()) >= 0 and R > 0, "positive comparison inputs")
    p = s["propagation"]
    initial = {int(row["k"]):Q(row["initial_y_upper"]) for row in p}
    req(len(p)==3 and set(initial)==set(KS) and min(initial.values())>0,"nonzero initial ledger")
    e0 = (initial[2]-initial[1])/3
    e1 = initial[1]-e0
    req(min(e0,e1)>=0 and all(initial[k]==k*k*e0+e1 for k in KS),"coupled initial error identity")
    # No trace-free J from SPATIAL48: use only the conservative valid J<=2mu.
    b["J"]=2*b["mu"]
    return h,R,b,initial,{int(row["k"]):bool(row["accepted"]) for row in p}

def geometric(b,R,k,y,h):
    req(0<=y<old.LIMIT and h>0,"comparison domain")
    x=y; inc=Q(1,8); total=Q(0); panels=[]
    while x<old.LIMIT:
        z=min(old.LIMIT,x+inc)
        lower=a53.lower_time(b,R,k,x,z,PARTS)
        req(lower>0,"positive lower time")
        panels.append(dict(a=str(x),b=str(z),lower=str(lower)))
        total+=lower; x=z
        if total>h:break
        inc*=2
    return dict(y_start=str(y),y_upper=str(x),time_lower=str(total),
                accepted=total>h,panels=panels,parts=PARTS)

def replay(b,R,k,y,h,row):
    req(Q(row["y_start"])==y and row["parts"]==PARTS,"no reset")
    x=y; total=Q(0)
    for panel in row["panels"]:
        z=Q(panel["b"])
        req(Q(panel["a"])==x and x<z<=old.LIMIT,"contiguous panels")
        L=a53.lower_time(b,R,k,x,z,PARTS)
        req(L==Q(panel["lower"]) and L>0,"exact right-sum replay")
        total+=L; x=z
    req(x==Q(row["y_upper"]) and total==Q(row["time_lower"]),"endpoint replay")
    req(row["accepted"]==(total>h),"strict comparison criterion")
    return total

def run(args):
    a53.spectral_certificate()
    h,R,b,initial,prior=read_receipt(args.receipt)
    rows={}
    for k,y in initial.items():
        cap=min(old.LIMIT,max(y+1,2*y))
        legacy=a53.lower_time(b,R,k,y,cap,24)
        row=geometric(b,R,k,y,h)
        replay(b,R,k,y,h,row)
        row.update(legacy_cap=str(cap),legacy_time_lower=str(legacy),
                   legacy_accepted=legacy>h,spatial48_accepted=prior[k])
        rows[str(k)]=row
        print("NS_SPATIAL53_BRIDGE_STEP",json.dumps(dict(k=k,h=str(h),
            old_cap_time=float(legacy),old_cap_accepted=legacy>h,
            new_time=float(Q(row["time_lower"])),y_upper=float(Q(row["y_upper"])),
            accepted=row["accepted"])),flush=True)
    # Negative control: changing the starting error must be rejected.
    bad=dict(rows["1"],y_start="0")
    try:replay(b,R,1,initial[1],h,bad)
    except ValueError:pass
    else:raise ValueError("reset accepted")
    result=dict(scope=SCOPE,source_run=47178256354,h=str(h),R_exact=str(R),
        bounds={k:str(v) for k,v in b.items()},rows=rows,
        all_three=all(r["accepted"] for r in rows.values()),
        residual_independent_replay=False,later_handoff="NOT_AUDITED",
        conditional_on_independent_analytic_review=True,
        actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN",
        registered_nhc_certificate=False)
    args.out.mkdir(parents=True,exist_ok=False)
    old.dump(args.out/"summary.json",result)
    print("NS_SPATIAL53_BRIDGE_RESULT",json.dumps({k:v for k,v in result.items() if k!="rows"}),flush=True)
    req(result["all_three"],"pinned geometric pilot not reproduced")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--receipt",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    run(p.parse_args())
