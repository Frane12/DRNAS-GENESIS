#!/usr/bin/env python3
"""IRS-32: IRS-30 certified renewal with optional local integral correction.
Retain complete defect and exact replay; do not reset error.
Search a finite Taylor approximation to the heat integral, with scalar or
frequency-band coefficients. The score selects references only; it is not
a regularity certificate. No NHC registration or universal claim.
"""
import argparse,gzip,hashlib,json,sys,time
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration import ns62 as h,ns61,ns60,ns_fourier as ns
import irs25_signed_spectral_dissipation as spectral
import irs28_multiband_spectral_tail as mb
import irs29_taylor_harmonic_bridge as local
import irs32_local_integral_correction as corr

FINE=local.BASE*local.REFINE
ZT=local.ZT
ROUND_GRID=10**14

def z_at(i):
    if not 0<=i<=FINE:raise ValueError("outside global interval")
    return 1-(1-ZT)*Q(i,FINE)

def delta_at(i,n):
    if n<=0 or i+n>FINE:raise ValueError("bad patch length")
    return (z_at(i)-z_at(i+n))/z_at(i)

def round_state(state,limit,check=lambda:None):
    """Coherent endpoint sum first, conjugate support/rounding second."""
    for (k,p),v in state.items():
        check()
        assert p==1 and k!=ns.ZERO and ns.dot(k,v)==0
        assert state.get((tuple(-j for j in k),p))==tuple(-x for x in v)
    ranked=sorted((k for k,p in state if k>ns.ZERO),
                  key=lambda k:(-ns.dot(k,k)*ns.dot(state[k,1],state[k,1]),k))
    out={}
    for k in ranked[:limit]:
        check()
        v=list(state[k,1]);pivot=max(range(3),key=lambda j:abs(k[j]))
        for j in range(3):
            if j!=pivot:v[j]=Q(round(v[j]*ROUND_GRID),ROUND_GRID)
        v[pivot]=-sum(k[j]*v[j] for j in range(3) if j!=pivot)/k[pivot]
        if any(v):
            out[k,1]=tuple(v)
            out[tuple(-j for j in k),1]=tuple(-x for x in v)
    jump=h.renewal_h1(ns.combine((1,state),(-1,out)))
    return out,jump

def state_data(state):
    return [dict(k=list(k),phase=p,v=list(map(str,v))) for (k,p),v in sorted(state.items())]

def state_hash(state):
    return hashlib.sha256(json.dumps(state_data(state),separators=(",",":")).encode()).hexdigest()

def tail_A(state):
    # Same critical Fourier norm as IRS-22: sum |U_k|/|k|.
    groups={}
    for (k,p),v in state.items():
        groups[k]=groups.get(k,Q(0))+ns.dot(v,v)
    return sum((ns60.sqrt_upper(v/ns.dot(k,k)) for k,v in groups.items()),Q(0))

def tail_gate(state,x):
    return tail_A(state)+spectral.constants(0)[0]*x

def scan(seq,i,n,M,cuts,x,check,rows=None):
    """Global fine-grid index matters: local time is not reset to t=0."""
    start=x;peak=x;accepted=[];failure=None
    for j,a in enumerate(local.local_bounds(seq,n,check)):
        check()
        if rows is not None and j>=len(rows):break
        row=local.error_step(x,a,i+j,FINE,M,cuts,check,None if rows is None else rows[j])
        if row is None:
            rate,multi,legacy,_,_=mb.rate_bound(a,M,cuts,Q(1))
            failure=dict(index=i+j,force_H1=str(a["F"]),error_H1_upper=str(x),
                         multiband_rate_full_diffusion=str(multi),legacy_rate=str(legacy))
            break
        if rows is not None and row!=rows[j]:raise ArithmeticError("step replay mismatch")
        accepted.append(row);x=Q(row["endpoint"]);peak=max(peak,Q(row["peak"]))
    if rows is not None and len(accepted)!=len(rows):raise ArithmeticError("prefix replay rejected")
    return accepted,dict(completed=len(accepted),initial_H1_error_upper=str(start),
                         endpoint_H1_error_upper=str(x),peak_H1_error_upper=str(peak),failure=failure)

def patch(state,x,i,n,degree,limit,M,cuts,check,policy,extra):
    delta=delta_at(i,n)
    P,metrics=corr.build_reference(h.renewal_lift(state),degree,limit,delta,policy,extra,check)
    R=local.defect(P,delta,check)
    initial_force=h.renewal_h1(local.evaluate(R,Q(0)))
    seq,witness,envmetrics=local.make_local(P,R,M,cuts,check)
    rows,result=scan(seq,i,n,M,cuts,x,check)
    info=dict(start=i,requested=n,degree=degree,limit=limit,delta=str(delta),
              initial_state_sha256=state_hash(state),reference_metrics=metrics,
              taylor_terms=len(P),full_residual_terms=len(R),
              first_nonzero_residual_order=min((k[2] for k in R),default=None),
              initial_residual_H1_upper=str(initial_force),envelopes=envmetrics,
              **result)
    if not rows:return None,info,None
    # Fresh reconstruction, independent exact verification of accepted prefix.
    P0,m0=corr.build_reference(h.renewal_lift(state),degree,limit,delta,policy,extra,check)
    R0=local.defect(P0,delta,check)
    assert P0==P and R0==R and metrics==m0
    seq0,_,_=local.make_local(P0,R0,M,cuts,check,witness)
    _,proof=scan(seq0,i,n,M,cuts,x,check,rows)
    for k in ("completed","initial_H1_error_upper","endpoint_H1_error_upper","peak_H1_error_upper"):
        assert proof[k]==result[k]
    bad=deepcopy(rows[0]);bad["endpoint"]="999"
    a=next(local.local_bounds(seq0,n,check))
    assert local.error_step(x,a,i,FINE,M,cuts,check,bad)!=bad
    reached=i+len(rows)
    endpoint=local.evaluate(P0,Q(len(rows),n))
    next_state,jump=round_state(endpoint,limit,check)
    x_next=ns61.up(Q(proof["endpoint_H1_error_upper"])+jump)
    # Rounding may increase the carried bound but never reset it.
    assert x_next>=Q(proof["endpoint_H1_error_upper"])
    A_exact=tail_gate(endpoint,Q(proof["endpoint_H1_error_upper"]))
    A_rounded=tail_gate(next_state,x_next)
    info.update(replayed=True,end=reached,next_state_sha256=state_hash(next_state),
                endpoint_modes=len(endpoint),next_modes=len(next_state),
                handoff_H1_jump_upper=str(jump),carried_H1_error_upper=str(x_next),
                critical_A_before_rounding_upper=str(A_exact),
                critical_A_after_rounding_upper=str(A_rounded),
                tail_gate=min(A_exact,A_rounded)<Q(1,3))
    cert=dict(start=i,requested=n,degree=degree,limit=limit,policy=policy,extra=extra,initial_state_sha256=state_hash(state),
              initial_H1_error_upper=str(x),matrix=witness,steps=rows,
              next_state=state_data(next_state),summary=info)
    return (next_state,x_next,reached),info,cert

def selftest():
    local.selftest()
    w={((1,0,0),1):(Q(0),Q(1),Q(0)),((-1,0,0),1):(Q(0),Q(-1),Q(0))}
    i=32;n=16;delta=delta_at(i,n)
    assert delta>0 and delta<1
    assert (1-delta)==z_at(i+n)/z_at(i)
    p,_=local.taylor(h.renewal_lift(w),4,8,delta,lambda:None)
    assert not local.defect(p,delta,lambda:None)
    state=local.evaluate(p,Q(1))
    v,j=round_state(state,8)
    assert j==h.renewal_h1(ns.combine((1,state),(-1,v)))
    assert ns61.up(Q(1,10)+j)>=Q(1,10)
    p2,_=local.taylor(h.renewal_lift(state),4,8,delta_at(i+n,n),lambda:None)
    assert not local.defect(p2,delta_at(i+n,n),lambda:None)
    direct={k:tuple((z_at(i+2*n)/z_at(i))**2*a for a in v0) for k,v0 in w.items()}
    assert local.evaluate(p2,Q(1))==direct
    assert tail_A({})==0
    assert tail_gate(w,Q(0))>=2

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int,choices=(0,1,2),required=True)
    p.add_argument("--matrix",type=int,choices=(1,2),required=True)
    p.add_argument("--window",type=int,choices=(2,4,8,16),required=True)
    p.add_argument("--degree",type=int,choices=(4,6),required=True)
    p.add_argument("--limit",type=int,choices=(24,32,36,48,64),required=True)
    p.add_argument("--policy",choices=("baseline","scalar","bands"),required=True)
    p.add_argument("--extra",type=int,choices=(0,2,4,8),default=4)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=int,default=2100)
    args=p.parse_args()
    selftest();corr.selftest();start=time.monotonic()
    def check():
        if time.monotonic()-start>args.seconds:raise TimeoutError("IRS32 deadline")
    args.out.mkdir(parents=True,exist_ok=True)
    tasks=json.loads((ROOT/"research/challenges/DRNAS_IRS_19_TEMPORAL.json").read_text())["task"]["tasks"]
    task=tasks[args.case]
    _,order,w=ns.parse(task);assert order==3
    state=ns.initial(w);x=Q(0);i=0
    M=args.matrix;cuts=mb.CUTS[M];preferred=args.window*local.REFINE
    report=dict(case=args.case,matrix=M,cuts=cuts,window=args.window,degree=args.degree,limit=args.limit,policy=args.policy,extra=args.extra,
        task_sha256=ns61.digest(task),initial_state_sha256=state_hash(state),
        certified_fine_steps=0,equivalent_512_segments="0",carried_H1_error_upper="0",
        attempts=[],patches=[],verdict="UNKNOWN",registered_nhc_certificate=False,universal_regularity="UNKNOWN",
        scope="Same unforced periodic initial datum; integral-corrected renewed rational Taylor reference; research certificate only.")
    def save():(args.out/"summary.json").write_text(json.dumps(report,indent=2))
    save()
    try:
        while i<FINE:
            check()
            n=min(preferred,1<<((FINE-i).bit_length()-1))
            result=None
            while n>=1:
                check()
                print("IRS32_ATTEMPT "+json.dumps(dict(start=i,window=n,degree=args.degree,
                    limit=args.limit,initial_H1_error_upper=str(x),state_modes=len(state))),flush=True)
                try:
                    result,info,cert=patch(state,x,i,n,args.degree,args.limit,M,cuts,check,args.policy,args.extra)
                except ns.WorkLimit as exc:
                    report["attempts"].append(dict(start=i,requested=n,status="WORK_LIMIT",reason=str(exc)))
                    save();break
                report["attempts"].append({k:info[k] for k in ("start","requested","completed",
                    "initial_H1_error_upper","endpoint_H1_error_upper","failure")})
                save()
                if result is None:
                    print("IRS32_REJECT "+json.dumps(info),flush=True)
                    if n==1:break
                    n//=2;continue
                with gzip.open(args.out/f"patch-{i:04d}.json.gz","wt") as f:json.dump(cert,f,separators=(",",":"))
                state,x,i=result
                report["patches"].append(info)
                report.update(certified_fine_steps=i,equivalent_512_segments=str(Q(i,local.REFINE)),
                    carried_H1_error_upper=str(x),critical_A_upper=info["critical_A_after_rounding_upper"],
                    endpoint_z=str(z_at(i)))
                print("IRS32_PATCH "+json.dumps(info),flush=True);save()
                if info["tail_gate"]:
                    report["verdict"]="REPLAYED_RESEARCH_BRIDGE"
                    report["tail_gate_reached_at_fine_step"]=i
                    save()
                # Grow only after complete successful intervals, shrink after
                # partial ones. Never reinitialize the carried error.
                preferred=min(args.window*local.REFINE,2*n) if info["completed"]==n else max(1,n//2)
                break
            if report["verdict"]!="UNKNOWN" or result is None:break
    except (TimeoutError,ns.WorkLimit) as exc:
        report["limit_reached"]=str(exc)
    report["elapsed_s"]=time.monotonic()-start;save()
    print("IRS32_SUMMARY "+json.dumps(report),flush=True)

if __name__=="__main__":main()
