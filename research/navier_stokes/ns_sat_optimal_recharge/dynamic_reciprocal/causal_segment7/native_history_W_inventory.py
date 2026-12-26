"""Inventory actual native checkpoint files and evaluate W only at saved fields. No invented midstate."""
import json,sys,hashlib,subprocess
from pathlib import Path
import numpy as np
root=Path(sys.argv[1]);here=Path(__file__).parent
traces=[]
for f in root.rglob("trace.jsonl"):
    traces.extend(json.loads(l) for l in f.read_text().splitlines() if l.strip())
cache={r["field_sha"]:r for r in json.loads((here/"NEMESIS-JOINED-SIGNED-NATIVE-LEDGER.json").read_text())["w"]}
rows=[]
for f in sorted(root.rglob("*.npz")):
    with np.load(f) as z:
        sha=hashlib.sha256(z["u"].tobytes()).hexdigest();pair=hashlib.sha256(z["x"].tobytes()).hexdigest();t=float(z["t"]);n=int(z["n"]);steps=int(z["steps"])
    with f.open("rb") as v: archive=hashlib.file_digest(v,"sha256").hexdigest()
    sf=f.with_suffix(".sha256")
    if sf.exists():assert sf.read_text().split()[0]==archive
    matches=[r for r in traces if abs(r["t"]-t)<1e-10 and r["n"]==n]
    if matches:assert any(r["hash"]==sha and r["pairSha"]==pair for r in matches),(f,t,n)
    if sha in cache and cache[sha]["pair_sha"]==pair and cache[sha]["archive_sha"]==archive:
        d=cache[sha];status="previously verified native W, no duplicate FFT"
    else:
        ftmp=Path("native_w_one.json")
        subprocess.run([sys.executable,str(here/"native_signed_W_dynamics.py"),"--input",str(f),"--t",str(t),"--field",sha,"--pair",pair,"--output",str(ftmp)],check=True)
        d=json.loads(ftmp.read_text());status="fresh native field reconstruction"
    d.pop("endpoints",None)
    r=dict(file=f.name,steps=steps,trace_hash_verified=bool(matches),sidecar_verified=sf.exists(),status=status,W=d)
    if matches:
        mm=next(r for r in matches if r["hash"]==sha and r["pairSha"]==pair)
        assert abs(d["GammaPrime"]-mm["grad_rate"])<1e-7*max(1.,abs(mm["grad_rate"]))
    rows.append(r);Path("actual_native_history_W.json").write_text(json.dumps({"checkpoints":rows,"trace":traces},indent=2))
    print("HISTORY_NATIVE_RESULT",json.dumps(r),flush=True)
print("HISTORY_INVENTORY",json.dumps({"files":len(rows),"trace_rows":len(traces),"first":min(x["W"]["t"] for x in rows),"last":max(x["W"]["t"] for x in rows),"total_saved_step_index_max":max(x["steps"] for x in rows)}),flush=True)
