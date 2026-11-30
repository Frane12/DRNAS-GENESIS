#!/usr/bin/env python3
"""IRS-33: select a reference using the actual carried-error certificate.

The IRS-32 local residual optimizer provides directions, not the verdict.
For each candidate, reconstruct every Fourier residual mode, build rigorous
multiband envelopes and propagate the incoming H1 error. Rank by tail gate,
accepted fine steps, then the carried H1 bound including endpoint rounding.
Reconstruct and replay the selected witness before advancing. No error reset,
new proof route, or claim of universal regularity.
"""
import argparse,gzip,json,time
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
import irs32_integral_certificate as prev
from integration import ns62 as h, ns61, ns_fourier as ns
import irs29_taylor_harmonic_bridge as local
import irs28_multiband_spectral_tail as mb
import irs32_local_integral_correction as corr

ROOT=prev.ROOT
FINE=prev.FINE

PORTFOLIOS={
    "portfolio":("baseline","scalar","bands"),
    "damped":("baseline","bands","half-bands"),
}

def candidate(name,w,degree,limit,delta,extra,check,cache):
    if name in cache:
        return cache[name]
    if name in ("baseline","scalar","bands"):
        P,metrics=corr.build_reference(w,degree,limit,delta,name,extra,check)
    elif name=="half-bands":
        A,_=candidate("baseline",w,degree,limit,delta,extra,check,cache)
        B,bmeta=candidate("bands",w,degree,limit,delta,extra,check,cache)
        P=ns.combine((Q(1,2),A),(Q(1,2),B))
        metrics=dict(policy=name,mix="1/2",band_metrics=bmeta)
    else:
        raise ValueError(name)
    assert ns.initial(P)==ns.initial(w)
    assert all(r==0 and ns.dot(k,v)==0 and p==1 and
        P.get((tuple(-j for j in k),r,m,p))==tuple(-j for j in v)
        for (k,r,m,p),v in P.items())
    cache[name]=(P,metrics)
    return P,metrics

def endpoint_info(P,x,i,n,rows,limit,check):
    reached=i+len(rows)
    endpoint=local.evaluate(P,Q(len(rows),n))
    next_state,jump=prev.round_state(endpoint,limit,check)
    bound=Q(rows[-1]["endpoint"])
    carried=ns61.up(bound+jump)
    assert carried>=bound
    a=prev.tail_gate(endpoint,bound)
    b=prev.tail_gate(next_state,carried)
    return next_state,carried,dict(end=reached,endpoint_modes=len(endpoint),
        next_modes=len(next_state),next_state_sha256=prev.state_hash(next_state),
        handoff_H1_jump_upper=str(jump),carried_H1_error_upper=str(carried),
        critical_A_before_rounding_upper=str(a),critical_A_after_rounding_upper=str(b),
        tail_gate=min(a,b)<Q(1,3))

def ranking(info):
    # A proven small-data tail is more useful than any finite prefix.
    # Otherwise compare only equal-time carried bounds, never prefer a
    # shorter prefix simply because the error at the earlier time is small.
    return (not info["tail_gate"],-info["completed"],
        Q(info["carried_H1_error_upper"]),Q(info["critical_A_after_rounding_upper"]),
        info["candidate_index"])

def patch(state,x,i,n,degree,limit,M,cuts,check,policy,extra):
    delta=prev.delta_at(i,n)
    w=h.renewal_lift(state)
    cache={};tested=[];winner=None;seen={}
    for index,name in enumerate(PORTFOLIOS[policy]):
        check()
        print("IRS33_CANDIDATE "+json.dumps(dict(start=i,requested=n,candidate=name)),flush=True)
        try:
            P,metrics=candidate(name,w,degree,limit,delta,extra,check,cache)
            # Identical candidate fields need no duplicate envelope build.
            duplicate=next((old for old,A in seen.items() if A==P),None)
            if duplicate is not None:
                tested.append(dict(candidate=name,duplicate_of=duplicate));continue
            seen[name]=P
            R=local.defect(P,delta,check)
            seq,witness,envmetrics=local.make_local(P,R,M,cuts,check)
            rows,result=prev.scan(seq,i,n,M,cuts,x,check)
        except ns.WorkLimit as exc:
            tested.append(dict(candidate=name,status="WORK_LIMIT",reason=str(exc)));continue
        info=dict(start=i,requested=n,degree=degree,limit=limit,delta=str(delta),
            initial_state_sha256=prev.state_hash(state),candidate=name,candidate_index=index,
            reference_metrics=metrics,taylor_terms=len(P),full_residual_terms=len(R),
            first_nonzero_residual_order=min((k[2] for k in R),default=None),
            initial_residual_H1_upper=str(h.renewal_h1(local.evaluate(R,Q(0)))),
            envelopes=envmetrics,**result)
        short=dict(candidate=name,completed=len(rows),endpoint_H1_error_upper=result["endpoint_H1_error_upper"])
        if rows:
            _,_,end=endpoint_info(P,x,i,n,rows,limit,check)
            info.update(end);short.update(end)
            key=ranking(info)
            if winner is None or key<winner[0]:
                winner=(key,name,P,R,metrics,witness,rows,info)
        else:
            short["failure"]=result["failure"]
        tested.append(short)
        print("IRS33_CANDIDATE_RESULT "+json.dumps(short),flush=True)
        # Once the existing rigorous tail gate is satisfied, no other finite
        # prefix is needed for this particular datum.
        if rows and info["tail_gate"]:break
    if winner is None:
        failures=[row for row in tested if row.get("failure")]
        return None,dict(start=i,requested=n,completed=0,
            initial_H1_error_upper=str(x),endpoint_H1_error_upper=str(x),
            failure=failures[0]["failure"] if failures else {"reason":"all candidates unavailable"},
            candidates=tested),None
    _,name,P,R,metrics,witness,rows,info=winner
    # Fresh reconstruction, not a reuse of the candidate field or scan cache.
    P0,m0=candidate(name,w,degree,limit,delta,extra,check,{})
    R0=local.defect(P0,delta,check)
    assert P0==P and R0==R and m0==metrics
    seq0,_,_=local.make_local(P0,R0,M,cuts,check,witness)
    _,proof=prev.scan(seq0,i,n,M,cuts,x,check,rows)
    for k in ("completed","initial_H1_error_upper","endpoint_H1_error_upper","peak_H1_error_upper"):
        assert proof[k]==info[k]
    bad=deepcopy(rows[0]);bad["endpoint"]="999"
    a=next(local.local_bounds(seq0,n,check))
    assert local.error_step(x,a,i,FINE,M,cuts,check,bad)!=bad
    next_state,x_next,end=endpoint_info(P0,x,i,n,rows,limit,check)
    assert all(info[k]==v for k,v in end.items())
    info.update(replayed=True,candidates=tested,objective="tail gate, longest prefix, carried H1 including rounding")
    cert=dict(start=i,requested=n,degree=degree,limit=limit,policy=policy,extra=extra,
        candidate=name,initial_state_sha256=prev.state_hash(state),initial_H1_error_upper=str(x),
        matrix=witness,steps=rows,next_state=prev.state_data(next_state),summary=info)
    return (next_state,x_next,end["end"]),info,cert

def selftest():
    prev.selftest()
    corr.selftest()
    def row(gate,n,error,index=0):
        return dict(tail_gate=gate,completed=n,carried_H1_error_upper=error,
            critical_A_after_rounding_upper="1",candidate_index=index)
    assert ranking(row(True,1,"1/4"))<ranking(row(False,32,"1/100"))
    assert ranking(row(False,32,"1/2"))<ranking(row(False,31,"1/100"))
    assert ranking(row(False,32,"1/4"))<ranking(row(False,32,"1/2"))
    w={((1,0,0),1,0,1):(Q(0),Q(1),Q(0)),
       ((-1,0,0),1,0,1):(Q(0),Q(-1),Q(0))}
    d=Q(1,16);check=lambda:None
    P,_=candidate("half-bands",w,4,8,d,4,check,{})
    assert not local.defect(P,d,check)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int,choices=(0,1,2),required=True)
    p.add_argument("--matrix",type=int,choices=(1,2),required=True)
    p.add_argument("--window",type=int,choices=(4,8),required=True)
    p.add_argument("--degree",type=int,choices=(4,6),required=True)
    p.add_argument("--limit",type=int,choices=(24,48,64),required=True)
    p.add_argument("--policy",choices=tuple(PORTFOLIOS),required=True)
    p.add_argument("--extra",type=int,choices=(0,2,4,8),default=4)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=int,default=5400)
    args=p.parse_args()
    selftest();start=time.monotonic()
    def check():
        if time.monotonic()-start>args.seconds:raise TimeoutError("IRS33 deadline")
    args.out.mkdir(parents=True,exist_ok=True)
    tasks=json.loads((ROOT/"research/challenges/DRNAS_IRS_19_TEMPORAL.json").read_text())["task"]["tasks"]
    task=tasks[args.case]
    _,order,w=ns.parse(task);assert order==3
    state=ns.initial(w);x=Q(0);i=0
    M=args.matrix;cuts=mb.CUTS[M];preferred=args.window*local.REFINE
    report=dict(case=args.case,matrix=M,cuts=cuts,window=args.window,degree=args.degree,
        limit=args.limit,policy=args.policy,extra=args.extra,
        task_sha256=ns61.digest(task),initial_state_sha256=prev.state_hash(state),
        certified_fine_steps=0,equivalent_512_segments="0",carried_H1_error_upper="0",
        attempts=[],patches=[],verdict="UNKNOWN",registered_nhc_certificate=False,
        universal_regularity="UNKNOWN",
        scope="Same unforced periodic initial datum; certificate-selected finite references; research only.")
    def save():(args.out/"summary.json").write_text(json.dumps(report,indent=2))
    save()
    try:
        while i<FINE:
            check()
            n=min(preferred,1<<((FINE-i).bit_length()-1))
            result=None
            while n>=1:
                check()
                print("IRS33_ATTEMPT "+json.dumps(dict(start=i,window=n,degree=args.degree,
                    limit=args.limit,initial_H1_error_upper=str(x),state_modes=len(state))),flush=True)
                result,info,cert=patch(state,x,i,n,args.degree,args.limit,M,cuts,check,args.policy,args.extra)
                report["attempts"].append({k:info[k] for k in ("start","requested","completed",
                    "initial_H1_error_upper","endpoint_H1_error_upper","failure","candidates")})
                save()
                if result is None:
                    print("IRS33_REJECT "+json.dumps(info),flush=True)
                    if n==1:break
                    n//=2;continue
                with gzip.open(args.out/f"patch-{i:04d}.json.gz","wt") as f:json.dump(cert,f,separators=(",",":"))
                state,x,i=result
                report["patches"].append(info)
                report.update(certified_fine_steps=i,equivalent_512_segments=str(Q(i,local.REFINE)),
                    carried_H1_error_upper=str(x),critical_A_upper=info["critical_A_after_rounding_upper"],
                    endpoint_z=str(prev.z_at(i)))
                print("IRS33_PATCH "+json.dumps(dict(start=info["start"],end=i,candidate=info["candidate"],
                    carried_H1_error_upper=str(x),tail_gate=info["tail_gate"],replayed=True)),flush=True)
                save()
                if info["tail_gate"]:
                    report["verdict"]="REPLAYED_RESEARCH_BRIDGE"
                    report["tail_gate_reached_at_fine_step"]=i;save()
                preferred=min(args.window*local.REFINE,2*n) if info["completed"]==n else max(1,n//2)
                break
            if report["verdict"]!="UNKNOWN" or result is None:break
    except (TimeoutError,ns.WorkLimit) as exc:
        report["limit_reached"]=str(exc)
    report["elapsed_s"]=time.monotonic()-start;save()
    print("IRS33_SUMMARY "+json.dumps(report),flush=True)

if __name__=="__main__":main()
