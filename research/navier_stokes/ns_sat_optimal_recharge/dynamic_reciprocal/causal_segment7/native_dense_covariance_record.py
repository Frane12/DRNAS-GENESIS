"""Actual covariance on replay checkpoints with all accepted discrete steps providing record M."""
import json,sys
from pathlib import Path
import native_actual_gradient_covariance as C
roots=[Path(p) for p in sys.argv[1:]]
rows={}
for root in roots:
    for f in root.rglob("dense_native_signed_steps.jsonl"):
        for l in f.read_text().splitlines():
            q=json.loads(l);s=int(q.get("steps",q.get("step",-1)));assert s>=0 and "Z" in q
            if s in rows:
                a=rows[s];assert abs(a["t"]-q["t"])<1e-10
                assert a["hash"]==q["hash"] and a["pairSha"]==q["pairSha"],(s,a["hash"],q["hash"])
            rows[s]=q
assert sorted(rows)==list(range(max(rows)+1))
allr=[rows[s] for s in sorted(rows)]
assert abs(allr[0]["t"])<1e-12
assert all(b["t"]>a["t"] for a,b in zip(allr,allr[1:]))
print("DENSE_COVARIANCE_RECORD_INVENTORY",json.dumps(dict(steps=max(rows),samples=len(rows),T=allr[-1]["t"],M_discrete=max(q["Z"] for q in allr))),flush=True)
history=dict(complete_t0=True,Z0=allr[0]["Z"],samples=[dict(t=q["t"],Z=q["Z"]) for q in allr])
done=set();out=[]
for root in roots:
    meta,_=C.inventory(root)
    for m in meta:
        if m["field"] in done:continue
        matches=[q for q in allr if abs(q["t"]-m["t"])<1e-10 and q["n"]==m["n"]]
        assert any(q["hash"]==m["field"] and q["pairSha"]==m["pair"] for q in matches),(m["path"],m["t"])
        q=C.audit(Path(m["path"]),m,history,.5);q["record"]["record_scope"]="max over every accepted discrete step of exact same replay through this checkpoint, not continuum-time maximum";q["record"]["M_discrete_exact"]=q["record"]["M_sampled_lower"]
        q["matched_dense_step"]=next(s for s,a in rows.items() if abs(a["t"]-m["t"])<1e-10 and a["hash"]==m["field"] and a["pairSha"]==m["pair"])
        out.append(q);done.add(m["field"])
        Path("actual_dense_covariance.json").write_text(json.dumps(out,indent=2))
        print("DENSE_COVARIANCE_RESULT",json.dumps(q),flush=True)
