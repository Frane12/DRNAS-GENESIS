#!/usr/bin/env python3
import argparse,json
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument("input",type=Path);p.add_argument("output",type=Path);a=p.parse_args()
ss=[json.loads(f.read_text()) for f in sorted(a.input.glob("**/summary.json"))]
assert len(ss)==4 and {s["shard"] for s in ss}==set(range(4))
rows=[r for f in a.input.glob("**/jets3.json") for r in json.loads(f.read_text())]
high=[r for f in a.input.glob("**/jets5.json") for r in json.loads(f.read_text())]
assert len(rows)==len({r["id"] for r in rows})==256 and len(high)==len({r["id"] for r in high})==32
rules=[]
for name in ["rule_%02d"%i for i in range(11)]:
    group=[r for s in ss for r in s["rules"] if r["rule"]==name]
    assert len(group)==4
    support=sum(r["support"] for r in group);counter=sum(r["counterexamples"] for r in group)
    verdict="REFUTED" if any(r["status"]=="SAT" for r in group) else (
       "NO_COUNTEREXAMPLE_IN_TESTED_SET" if all(r["status"]=="UNSAT" for r in group) and support else "UNKNOWN")
    rules.append(dict(rule=name,support=support,counterexamples=counter,classification=verdict,
      native_status=[r["status"] for r in group],witnesses=[r["witness"] for r in group if "witness" in r]))
summary=dict(fields=len(rows),fifth_order=len(high),rules=rules,universal_regularity="UNKNOWN",
    registered_nhc_certificate=False)
a.output.write_text(json.dumps(summary,indent=2))
print("NS04_CAMPAIGN",json.dumps({**summary,"rules":[{k:v for k,v in r.items() if k!="witnesses"} for r in rules]}),flush=True)
