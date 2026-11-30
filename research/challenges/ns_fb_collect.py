#!/usr/bin/env python3
import json,sys
from pathlib import Path
root=Path(sys.argv[1])
rows={p.parent.name:json.loads(p.read_text()) for p in root.glob("*/summary.json")}
traces={p.parent.name:json.loads(p.read_text()) for p in root.glob("*/trace.json")}
def compare(a,b):
    if a not in rows or b not in rows or a not in traces or b not in traces:return None
    x,y=rows[a],rows[b]
    mx,my=traces[a],traces[b]
    if len(mx)!=len(my) or any(abs(u["t"]-v["t"])>1e-10 for u,v in zip(mx,my)):return None
    d={k:abs(x[k]-y[k])/max(abs(y[k]),1e-3) for k in ("peak_M","end_M","BKM_sampled","positive_g","negative_g")}
    d["M_trace"]=max(abs(u["M_refined"]-v["M_refined"]) for u,v in zip(mx,my))/max(y["peak_M"],1e-3)
    d["g_trace"]=max(abs(u["g_galerkin"]-v["g_galerkin"]) for u,v in zip(mx,my))/max(abs(y["min_g"]),abs(y["max_g"]),1)
    return d
def case(name,low,mid,fine):
    c=compare(low,mid);s=compare(mid,fine);t=compare(mid,mid+"-half")
    required=[low,mid,fine,mid+"-half"]
    if not all(k in rows for k in required) or None in (c,s,t):return dict(status="INCOMPLETE",space_low=c,space_high=s,time=t)
    a,b=rows[mid],rows[mid+"-half"]
    step_ratio=b["steps"]/a["steps"];dt_ratio=b["maxdt"]/a["maxdt"]
    f=rows[fine]
    # Only tested discretization agreement, not rigorous continuum enclosure.
    ok=all(rows[k]["audit_pass"] for k in required) and max(s.values())<=.02 and max(t.values())<=.02 and step_ratio>=1.8 and dt_ratio<=.55 and f["max_tail"]<=.01 and f["max_grad"]<=1e-5 and f["max_projection_residual"]<=.02 and f["optimizer_failures"]==0 and f["capped_near_seed_samples"]==0
    return dict(status="NUMERICALLY_RESOLVED_ON_TESTED_GRIDS" if ok else "UNKNOWN_REFINEMENT_REQUIRED",
         space_low=c,space_high=s,time=t,step_ratio=step_ratio,dt_ratio=dt_ratio,fine=f)
report=dict(expected=8,completed=len(rows),universal_regularity="UNKNOWN",
  FB03=case("FB03","FB03-64","FB03-96","FB03-128"),
  FB04=case("FB04","FB04-48","FB04-64","FB04-96"),rows=rows)
Path(sys.argv[2]).write_text(json.dumps(report,indent=2,allow_nan=False))
print(json.dumps(report,indent=2,allow_nan=False))
