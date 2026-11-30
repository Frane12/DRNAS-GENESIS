#!/usr/bin/env python3
"""IRS-23: archived IRS-20 candidates + exact IRS-22 continuous bridge.
The original datum, full PDE residual and infinite complement are retained.
The LP is an untrusted proposer; exact rational Bernstein replay decides.
Oscillator-informed signed growth is tested alongside the strain baseline;
no assumed negative feedback or measured energy-clock coefficient enters proof.
"""
import argparse,json,hashlib,sys,time
from pathlib import Path
from fractions import Fraction as Q
from copy import deepcopy
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration import ns66 as temporal, ns64 as mm, ns62 as h, ns61, ns_fourier as ns

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int,choices=(0,1,2),required=True)
    p.add_argument("--policy",choices=("free","jet"),required=True)
    p.add_argument("--artifact",type=Path,required=True)
    p.add_argument("--bridge-source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    # Load pinned research implementation, but use the already loaded IRS-20
    # integration package (higher-degree rational recipes).
    sys.path.insert(0,str(args.bridge_source.resolve()/"research/challenges"))
    import irs22_continuous_bridge as bridge
    args.out.mkdir(parents=True,exist_ok=True)
    raw=args.artifact.read_bytes();data=json.loads(raw)
    tasks=json.loads((ROOT/"research/challenges/DRNAS_IRS_19_TEMPORAL.json").read_text())["task"]["tasks"]
    task=tasks[args.case]
    assert data["case"]==args.case and data["policy"]==args.policy
    assert data["exact_residual_replay"] is True
    assert data["verdict"] in ("UNKNOWN","REPLAYED_SCOPED_CERTIFICATE")
    _,order,w=ns.parse(task);assert order==3
    x=data["best_candidate"]
    assert set(x)=={"degree","limit","c","coeff"}
    d,n,c,coeff=(x[k] for k in ("degree","limit","c","coeff"))
    start=time.monotonic()
    def check():
        if time.monotonic()-start>1200:raise TimeoutError("IRS23 search budget")
    candidate=temporal.record(w,d,n,c,coeff,check)
    assert candidate["bound"]==Q(data["best_exact_upper"]),"archived bound mismatch"
    P,D,R=(candidate[k] for k in ("P","D","R"))
    Au=bridge.endpoint_A(P,D)
    lattice,_=h.triad_constants(0)
    endpoint_allowance=(Q(1,3)-Au)/lattice
    report=dict(case=args.case,policy=args.policy,artifact_sha256=hashlib.sha256(raw).hexdigest(),
      task_sha256=ns61.digest(task),degree=d,limit=n,c=c,exact_F_over_z2_upper=str(candidate["bound"]),
      initial_F_upper=str(candidate["f"][-1]),reference_A_upper=str(Au),
      endpoint_H1_allowance_strict=str(endpoint_allowance),
      endpoint_z=str(bridge.ZT),attempts=[],verdict="UNKNOWN",
      scope="Specified unforced periodic initial datum only; no universal regularity claim.",
      registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    def save():
        (args.out/"summary.json").write_text(json.dumps(report,indent=2))
    print("IRS23_REFERENCE "+json.dumps({k:v for k,v in report.items() if k!="attempts"}),flush=True)
    save()
    # Independent reconstruction from the certificate: the search is not used.
    def replay(cert):
        if cert["task_sha256"]!=ns61.digest(task):return False
        p0,d0,r0=temporal.recipe(w,cert["degree"],cert["limit"],cert["c"],cert["reference"])
        g0,f0=mm.envelopes(p0,r0,cert["mode"],mm.ELEVATION)
        b0=cert["bridge"]
        exact=bridge.verify(bridge.setup(g0,f0,d0),bridge.endpoint_A(p0,d0),
                            list(map(Q,b0["coeff"])),b0["split"])
        return exact is not None and exact==b0["proof"]
    bridge.selftest()
    for mode in ("strain","signed"):
        try:
            g,f=mm.envelopes(P,R,mode,mm.ELEVATION,check)
            b,tries=bridge.search_barrier(bridge.setup(g,f,D),Au,check)
            row=dict(mode=mode,LP_tries=tries,status="PASS" if b else "NO_BRIDGE")
            report["attempts"].append(row)
            if b:
                cert=dict(task_sha256=ns61.digest(task),degree=d,limit=n,c=c,reference=coeff,
                          mode=mode,bridge=b)
                assert replay(cert),"exact replay rejected"
                bad=deepcopy(cert);bad["bridge"]["proof"]["margin_lower"]="99999"
                assert not replay(bad),"tampered certificate accepted"
                report["certificate"]=cert
                report["verdict"]="REPLAYED_RESEARCH_BRIDGE"
            print("IRS23_BARRIER "+json.dumps(row),flush=True);save()
            if b:break
        except (TimeoutError,ns.WorkLimit) as exc:
            report["attempts"].append(dict(mode=mode,status="LIMIT",reason=str(exc)))
            save();break
    report["elapsed_s"]=time.monotonic()-start
    save()
    print("IRS23_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="certificate"}),flush=True)
if __name__=="__main__":main()
