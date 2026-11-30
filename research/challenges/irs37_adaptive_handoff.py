#!/usr/bin/env python3
"""Adaptive endpoint retention. Every choice is charged to the carried H1
bound and independently replayed using the existing IRS34 certificate format.
No new PDE, no reduced infinite-tail obligation, no unproved error reset.
"""
from fractions import Fraction as Q
import irs33_certificate_objective as objective
import irs29_taylor_harmonic_bridge as local
from integration import ns62 as h

def select(P,x,i,n,rows,nominal,check,policy="fixed",cap=88):
    if policy not in ("fixed","adaptive","maximal") or cap<nominal:
        raise ValueError("invalid handoff configuration")
    if not rows:raise ValueError("empty accepted interval")
    bound=Q(rows[-1]["endpoint"])
    endpoint=local.evaluate(P,Q(len(rows),n))
    pairs=len(endpoint)//2
    limits=[nominal]
    if policy!="fixed":
        upper=min(cap,max(nominal,pairs))
        limits=sorted({nominal,upper,*[min(upper,nominal+d) for d in (8,16,24,32)]})
    choices=[]
    for limit in limits:
        check()
        state,carried,end=objective.endpoint_info(P,x,i,n,rows,limit,check)
        jump=Q(end["handoff_H1_jump_upper"])
        assert carried>=bound+jump
        choices.append((limit,state,carried,end,jump))
    baseline=choices[0]
    # The sufficient tail gate takes precedence. If none pass it, prefer
    # compact support when the transfer contributes at most 10% of the
    # pre-transfer error bound (subject to rounding floor). Otherwise use
    # the smallest proven carried bound, with support as a tie breaker.
    target=max(Q(1,10**12),bound/10)
    gates=[c for c in choices if c[3]["tail_gate"]]
    if gates:
        chosen=min(gates,key=lambda c:(c[2],len(c[1]),c[0]))
    elif policy=="adaptive":
        satisfactory=[c for c in choices if c[4]<=target and c[2]<=baseline[2]]
        chosen=min(satisfactory,key=lambda c:(len(c[1]),c[2],c[0])) if satisfactory else min(choices,key=lambda c:(c[2],len(c[1]),c[0]))
    else:
        chosen=min(choices,key=lambda c:(c[2],len(c[1]),c[0]))
    limit,state,carried,end,jump=chosen
    assert carried<=baseline[2] or end["tail_gate"]
    audit=dict(policy=policy,nominal_pairs=nominal,cap_pairs=cap,
        endpoint_pairs=pairs,selected_limit=limit,retained_pairs=len(state)//2,
        pre_handoff_H1=str(bound),target_jump_H1=str(target),
        baseline_jump_H1=str(baseline[4]),selected_jump_H1=str(jump),
        baseline_carried_H1=str(baseline[2]),selected_carried_H1=str(carried),
        tested=[dict(limit=c[0],retained_pairs=len(c[1])//2,
            jump_H1=str(c[4]),carried_H1=str(c[2]),tail_gate=c[3]["tail_gate"]) for c in choices])
    # Certificate endpoint must remain exactly the inherited deterministic
    # endpoint_info output; the audit is a separate diagnostic.
    return state,carried,end,limit,audit

def from_config(P,x,i,n,rows,a,check):
    return select(P,x,i,n,rows,a.limit,check,getattr(a,"handoff_policy","fixed"),
                  getattr(a,"handoff_max",max(88,a.limit)))

def selftest():
    from integration import ns_fourier as ns
    state={((1,0,0),1):(Q(0),Q(1),Q(0)),((-1,0,0),1):(Q(0),Q(-1),Q(0)),
           ((0,1,0),1):(Q(1,10),Q(0),Q(0)),((0,-1,0),1):(Q(-1,10),Q(0),Q(0))}
    P=h.renewal_lift(state)
    rows=[{"endpoint":"1/100"}]
    fixed=select(P,Q(0),0,1,rows,1,lambda:None,"fixed",2)
    adaptive=select(P,Q(0),0,1,rows,1,lambda:None,"adaptive",2)
    maximal=select(P,Q(0),0,1,rows,1,lambda:None,"maximal",2)
    assert len(fixed[0])==2 and len(adaptive[0])==len(maximal[0])==4
    assert adaptive[1]<fixed[1] and maximal[1]==adaptive[1]
    assert Q(adaptive[2]["handoff_H1_jump_upper"])==0
    assert objective.endpoint_info(P,Q(0),0,1,rows,adaptive[3],lambda:None)==adaptive[:3]
