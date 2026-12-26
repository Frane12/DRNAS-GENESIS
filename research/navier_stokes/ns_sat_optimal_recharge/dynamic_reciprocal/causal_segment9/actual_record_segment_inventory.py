"""Read-only actual accepted record rows truncated at chosen verified lineage splice."""
import argparse,json,hashlib
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument("--root",required=True);p.add_argument("--end",type=float,required=True);p.add_argument("--start-sha",required=True);p.add_argument("--end-sha",required=True);a=p.parse_args()
root=Path(a.root);terminal=json.loads(next(root.rglob("terminal.json")).read_text());assert terminal["anchor_sha256"]==a.start_sha
rows=[x for x in terminal["rows"] if x["t"]<=a.end+1e-12];assert rows and abs(rows[-1]["t"]-a.end)<1e-12
last=rows[-1];step=int(last["step"]);f=next(root.rglob(f"state_{step:06d}.npz"));meta=json.loads(f.with_suffix(".json").read_text())
with f.open("rb") as fp:sha=hashlib.file_digest(fp,"sha256").hexdigest()
assert sha==a.end_sha==meta["checkpoint_sha256"] and abs(meta["row"]["t"]-a.end)<1e-12
assert abs(meta["recordM"]-last["M_segment"])<1e-9*max(1.,meta["recordM"])
# M_segment is tracked by actual solver on each accepted endpoint even when intermediate rows omitted.
out=dict(anchor_sha256=a.start_sha,end_sha256=sha,start=rows[0]["t"],end=last["t"],accepted_steps_to_splice=step,observed_rows=len(rows),unlogged_accepted_steps=step+1-len(rows),recordM_segment=meta["recordM"],all_accepted_h_prefix=terminal["accepted_h"][:step],rows=rows)
assert len(out["all_accepted_h_prefix"])==step
assert abs(sum(out["all_accepted_h_prefix"])-(out["end"]-out["start"]))<1e-10
Path("actual_record_segment.json").write_text(json.dumps(out,indent=2));print("ACTUAL_EXTREME_RECORD_SEGMENT",json.dumps(out),flush=True)
