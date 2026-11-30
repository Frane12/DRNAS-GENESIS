#!/usr/bin/env python3
"""Research-only targeted residual minimax; unchanged normalized periodic PDE.
Floating search proposes candidates; exact rational reconstruction decides.
No production route changes. UNKNOWN is a valid result.
"""
import argparse,json,sys,time
from pathlib import Path
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration import ns66 as t, ns65 as s, ns64 as mm, ns62 as h, ns_fourier as ns

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int,choices=(0,1,2),required=True)
    p.add_argument("--policy",choices=("free","jet"),required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    task=json.loads((ROOT/"research/challenges/DRNAS_IRS_19_TEMPORAL.json").read_text())["task"]["tasks"][a.case]
    _,_,w=ns.parse(task)
    a.out.mkdir(parents=True,exist_ok=True)
    start=time.monotonic()
    report={"scope":"Periodic specified datum only; no universal regularity claim.","policy":a.policy,
            "case":a.case,"target":"10","attempts":[],"verdict":"UNKNOWN"}
    def check():
        if time.monotonic()-start>1200:raise TimeoutError("research budget")
    def save():
        (a.out/"result.json").write_text(json.dumps(report,indent=2))
    def row(b,event,**extra):
        r=dict(s.metrics(b),event=event,**extra)
        report["attempts"].append(r)
        if "best_exact_upper" not in report or b["bound"]<F(report["best_exact_upper"]):
            report["best_exact_upper"]=str(b["bound"])
            report["best_candidate"]={k:b[k] for k in ("degree","limit","c","coeff")}
        print("IRS20_TARGET10 "+json.dumps(r),flush=True);save()
    def exact(d,n,coeff):return t.record(w,d,n,8,coeff,check)
    def optimize(b,locked,iterations):
        d,n=b["degree"],b["limit"]
        coeff=b["coeff"]
        if locked:
            coeff=t.initial_jet(w,d,8,coeff,check)
            b=exact(d,n,coeff);row(b,"initial_jet")
        opt,diag=mm.refine(w,d,n,8,coeff,check,max_degree=14,
                           betas=(16,64,256,512),iterations=iterations,lock_first=locked)
        if locked:opt=t.initial_jet(w,d,8,opt,check)
        candidate=exact(d,n,opt)
        row(candidate,"exact_refinement",optimizer=diag,locked=locked)
        return min((b,candidate),key=lambda v:(v["bound"],v["actual"]))
    def attempt_barrier(b):
        before=len(report["attempts"])
        proof=t.barrier(task,b,report["attempts"],check)
        for r in report["attempts"][before:]:print("IRS20_BARRIER "+json.dumps(r),flush=True)
        if proof is not None:
            assert t.verify(task,proof),"independent exact replay rejected"
            report["certificate"]=proof
            report["verdict"]="REPLAYED_SCOPED_CERTIFICATE"
        save()
        return proof is not None
    locked=a.policy=="jet"
    try:
        # Keep the heat reference as a genuine independent control.
        heat=t.record(w,1,0,0,[],check);row(heat,"heat_control")
        if a.case and attempt_barrier(heat):return
        d,n=6,18
        coeff,diag=h.optimized_candidate(w,d,n,8,check)
        assert coeff is not None
        b=exact(d,n,coeff);row(b,"initial",optimizer=diag)
        b=optimize(b,locked,200)
        if attempt_barrier(b):return
        for n in (24,30):
            order,_=s.rank_missing(b["R"],b["D"],b["coeff"],check)
            added=order[:max(0,n-len(b["coeff"]))]
            if not added:break
            warm=exact(b["degree"],n,s.pad(b["coeff"],added,b["degree"]))
            assert all(warm[k]==b[k] for k in ("P","D","R","bound"))
            row(warm,"zero_extension")
            b=optimize(warm,locked,200)
            if attempt_barrier(b):return
        for d in (8,10,12):
            if d<=b["degree"]:continue
            coeff,rounding=t.elevate(b["coeff"],b["degree"],d)
            warm=exact(d,b["limit"],coeff)
            row(warm,"degree_elevation",coordinate_rounding_upper=str(rounding))
            # Retain this degree as a warm start even when it is not the global best.
            b=optimize(warm,locked,300)
            if attempt_barrier(b):return
        # Independently reconstruct the best exact bound from saved rational data.
    except (TimeoutError,ns.WorkLimit,ArithmeticError,ValueError) as exc:
        report["stop_reason"]=type(exc).__name__+": "+str(exc)
    finally:
        if "best_candidate" in report:
            x=report["best_candidate"]
            replay=t.record(w,x["degree"],x["limit"],x["c"],x["coeff"],lambda:None)
            assert replay["bound"]==F(report["best_exact_upper"])
            report["target_met"]=replay["bound"]<10
            report["exact_residual_replay"]=True
        report["elapsed_s"]=time.monotonic()-start
        save()
        print("IRS20_SUMMARY "+json.dumps({k:v for k,v in report.items() if k not in ("attempts","best_candidate","certificate")}),flush=True)
if __name__=="__main__":main()
