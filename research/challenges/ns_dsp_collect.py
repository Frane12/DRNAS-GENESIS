#!/usr/bin/env python3
import json,sys
from pathlib import Path
root=Path(sys.argv[1])
rows={p.parent.name:json.loads(p.read_text()) for p in root.glob("*/summary.json")}
traces={p.parent.name:json.loads(p.read_text()) for p in root.glob("*/trace.json")}
def compare(a,b):
    if a not in rows or b not in rows or a not in traces or b not in traces:return None
    x,y=rows[a],rows[b];u,v=traces[a],traces[b]
    if len(u)!=len(v) or any(abs(c["t"]-d["t"])>1e-10 for c,d in zip(u,v)):return None
    rel={k:abs(x[k]-y[k])/max(abs(y[k]),1e-3) for k in ("peak_M","end_M","BKM_sampled")}
    for k in ("selfterm","geometry","pressure","viscous","direct"):
        # Compare trajectories of regional rates; near-zero signs need absolute scale.
        rel[k]=max(abs(c["region"][k]-d["region"][k]) for c,d in zip(u,v))/max(1.,max(abs(d["region"][k]) for d in v))
    return rel
cs=compare("DSP01-cyc48","DSP02-cyc64");ct=compare("DSP02-cyc64","DSP03-cyc64-half")
ts=compare("DSP04-tg48","DSP05-tg64")
def status(space,time,ids):
    if space is None or any(k not in rows for k in ids):return "INCOMPLETE"
    if time is None:return "TIME_REFINEMENT_MISSING"
    a,b=rows[ids[-2]],rows[ids[-1]]
    valid=all(rows[k]["audit_pass"] for k in ids) and a["max_tail"]<=.01 and b["max_tail"]<=.01 and a["max_projection_rms"]<=.02 and b["max_projection_rms"]<=.02 and b["steps"]/a["steps"]>=1.8 and b["maxdt"]/a["maxdt"]<=.55 and max(space.values())<=.02 and max(time.values())<=.02
    return "NUMERICALLY_RESOLVED_ON_TESTED_GRIDS" if valid else "UNKNOWN_REFINEMENT_REQUIRED"
report=dict(expected=8,completed=len(rows),universal_regularity="UNKNOWN",
  cyclic=dict(space=cs,time=ct,status=status(cs,ct,["DSP01-cyc48","DSP02-cyc64","DSP03-cyc64-half"])),
  tg=dict(space=ts,status="TIME_REFINEMENT_MISSING" if ts is not None else "INCOMPLETE"),
  rows=rows)
Path(sys.argv[2]).write_text(json.dumps(report,indent=2,allow_nan=False))
print(json.dumps(report,indent=2,allow_nan=False))
