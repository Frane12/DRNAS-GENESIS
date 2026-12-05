#!/usr/bin/env python3
"""Independent cross-panel source, arithmetic and native certificate replay."""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from fractions import Fraction as Q
import ns_sat_global_clock42 as clock
import ns_sat_r3_cover07 as core
ROOT=Path(__file__).resolve().parents[2]
def req(v,msg):
    if not v: raise ValueError(msg)
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--artifacts",type=Path,required=True)
    a.add_argument("--out",type=Path,required=True)
    a=a.parse_args()
    reg={w["id"]:w for w in read(ROOT/"research/challenges/ns_sat_workers.json")}
    results=[]; seen=set(); decisions=0
    for n in clock.PANELS:
        wid="R3-GLOBAL-CLOCK42-"+str(n)
        d=a.artifacts/("ns-orchestrator-evidence-"+wid)
        ledger=read(d/"ledger.json")
        req(ledger["worker"]==wid and ledger["worker_sha"]==reg[wid]["sha"]
            and ledger["worker_status"]=="EXECUTED_RESEARCH"
            and ledger["universal_regularity"]=="UNKNOWN","worker status")
        for entry in ledger["artifacts"]:
            path=(d/entry["path"]).resolve()
            req(path.is_relative_to(d.resolve()) and path.is_file()
                and sha(path)==entry["sha256"],"artifact hash")
        base=d/"worker-evidence/ns_global_clock42_results"
        summary=read(base/"summary.json")
        req(summary["source_revision"]==reg[wid]["sha"] and
            summary["worker_sha256"]==sha(Path(clock.__file__)) and
            summary["universal_regularity"]=="UNKNOWN" and
            not summary["registered_nhc_certificate"],"source or scope")
        for name,entry in summary["sources"].items():
            req(sha(Path(clock.__file__).parent/name)==entry["sha256"],"source provenance")
        req(summary["continuous_power_family"]==clock.continuous_power_family(),"polygon replay")
        pdir=base/("panel-"+str(n)); cat=read(pdir/"candidates.json")
        rows=cat["rows"]; K=Q(cat["K"]); L=cat["L"]
        pairs=list(clock.grids(n))
        req(cat["denominator"]==n and K==1 and K*L**2>=16
            and len(rows)==len(pairs),"catalog")
        for row,(p,q) in zip(rows,pairs):
            clock.replay(row,p,q,K,L)
            req((p,q) not in seen,"duplicate exponent pair")
            seen.add((p,q))
        valid={i+1 for i,r in enumerate(rows) if r["admissible"]}
        near={i for i in valid if rows[i-1]["excess_tends_zero"]}
        pools={"balance_relaxation":valid,"ratio_tends_one":near,
               "near_one_and_finite_energy_weighted_excess":
                   {i for i in near if rows[i-1]["clocks"]["energy_weighted_excess"]["finite"]},
               "contradictory_control":set()}
        for name in clock.CLOCKS:
            pools["finite_"+name]={i for i in valid if rows[i-1]["clocks"][name]["finite"]}
        report=read(pdir/"summary.json")
        req(set(report["decisions"])==set(pools),"query coverage")
        req(report["catalog_sha256"]==sha(pdir/"candidates.json"),"catalog hash")
        for label,pool in pools.items():
            src=pdir/(label+".cnf"); cert=pdir/(label+".cert")
            receipt=report["decisions"][label]
            expected="SAT" if pool else "UNSAT"
            req(receipt["status"]==expected and receipt["eligible_count"]==len(pool)
                and receipt["rows_sha256"]==sha(pdir/"candidates.json")
                and receipt["cnf_sha256"]==sha(src)
                and receipt["certificate_sha256"]==sha(cert)
                and receipt["audit_sha256"]==sha(pdir/(label+".audit.json"))
                and src.read_text()==core.encode(len(rows),pool),"decision provenance")
            p=subprocess.run([sys.executable,str(ROOT/"runtime/core/verify.py"),str(src),
                str(cert),"10" if pool else "20","--seconds","15"],
                capture_output=True,text=True,timeout=25)
            req(p.returncode==0 and json.loads(p.stdout)["status"]==expected,"native replay")
            decisions+=1
        results.append(dict(panel=n,rows=len(rows),admissible=len(valid),near_one=len(near),
            statuses={name:report["decisions"][name]["status"] for name in pools}))
    req(len(seen)==184 and decisions==3*(len(clock.CLOCKS)+4),"incomplete campaign")
    out=dict(scope=clock.SCOPE,panels=results,unique_pairs=len(seen),
        independently_replayed_native_decisions=decisions,
        continuous_power_family=clock.continuous_power_family(),
        next_lemma="Derive a genuine R3 dynamical constraint excluding the surviving scalar relaxation; prioritize directional coherence, pressure/strain and signed flux.",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    a.out.mkdir(parents=True,exist_ok=False)
    (a.out/"summary.json").write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print("NS_GLOBAL_CLOCK42_AUDIT",json.dumps(out),flush=True)
if __name__=="__main__": main()
