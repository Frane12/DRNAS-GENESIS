#!/usr/bin/env python3
"""IRS-35: physics-guided residual corrections for the unchanged IRS datum.

Normalized nu=1, no forcing. The heat inverse proposes corrections, exact
coherent Fourier products rank them, and the original IRS-34 verifier decides.
Potential gravity is ONLY a pressure-projection control, not a new force.
All reported bounds concern the specified periodic datum, not arbitrary NS3D.
"""
import argparse,gzip,json,math,time
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict
import irs34_numeric_reference as base
import irs32_integral_certificate as prev
import irs33_certificate_objective as objective
import irs32_local_integral_correction as corr
import irs29_taylor_harmonic_bridge as local
import irs28_multiband_spectral_tail as mb
from integration import ns62 as h,ns60,ns61,ns_fourier as ns

ROOT=prev.ROOT
FINE=prev.FINE
GRID=tuple(map(Q,("-1/2","-1/4","0","1/8","1/4","1/2","3/4","1","5/4","3/2","2")))

def project(k,v):
    a=Q(ns.dot(k,v),ns.dot(k,k))
    return tuple(x-a*y for x,y in zip(v,k))

def gravity_pressure_control():
    """Exact Leray projection of a periodic potential gradient."""
    for k in ((1,0,0),(1,2,-1),(3,-2,5)):
        g=tuple(Q(7,3)*j for j in k)
        v=project(k,(Q(2,7),Q(-1,5),Q(4,9)))
        assert project(k,g)==(0,0,0)
        assert project(k,tuple(a+b for a,b in zip(v,g)))==v
        assert ns.dot(v,g)==0
    return True

def product(A,B,weight):
    """Coefficients of the real spatial inner product, all times."""
    aa,bb=corr.groups(A),corr.groups(B)
    out=defaultdict(Q)
    for (k,p),a in aa.items():
        w=ns.dot(k,k)**weight
        for j,u in a:
            for l,v in bb.get((k,p),()):
                out[j+l]+=w*ns.dot(u,v)
    return {j:x for j,x in out.items() if x}

def add_poly(*terms):
    out=defaultdict(Q)
    for factor,p in terms:
        for j,x in p.items():out[j]+=factor*x
    return {j:x for j,x in out.items() if x}

def evaluate(poly,s):
    return sum((x*s**j for j,x in poly.items()),Q(0))

def energy_audit(P,R,delta,check):
    # R=Delta P+B(P,P)-P_t. In the retained sine symmetry the real
    # Fourier inner product is a dot product of phase-matched coefficients.
    T=h.field_poly_mul(h.field_z_derivative(P),[1/(2*delta),Q(-1,2)],check)
    L=local.lap(P)
    B=ns.combine((1,R),(-1,L),(1,T))
    assert not product(P,B,0),"projected advection does not conserve energy"
    assert not add_poly((1,product(P,R,0)),(1,product(P,T,0)),
                        (-1,product(P,L,0))),"energy defect identity"
    assert not add_poly((1,product(P,R,1)),(1,product(P,T,1)),
                        (-1,product(P,L,1)),(-1,product(P,B,1))),"enstrophy defect identity"
    production=product(P,B,1)
    dissipation=product(P,L,1)
    return dict(energy_identity_exact=True,enstrophy_identity_exact=True,
        periodic_gravity_projected_out=gravity_pressure_control(),
        helicity_integral_zero_by_odd_velocity_symmetry=True,
        reference_enstrophy_production=[str(evaluate(production,s)) for s in (Q(0),Q(1,2),Q(1))],
        reference_enstrophy_dissipation=[str(-evaluate(dissipation,s)) for s in (Q(0),Q(1,2),Q(1))],
        note="Reference balances include residual work; not an exact solution claim.")

def integrated(A,B,weight,check):
    total=Q(0)
    for (k,p),a in A.items():
        check()
        w=ns.dot(k,k)**weight
        for j,u in a:
            for l,v in B.get((k,p),()):
                total+=w*ns.dot(u,v)*Q(1,j+l+1)
    return total

def corrections(P,R,degree,delta,extra,cut,check):
    if not R:return [],dict(reason="zero defect",screened=0)
    C,omissions=corr.correction(P,R,degree,delta,extra,check)
    if len(P.keys()|C.keys())**2>ns60.PAIR_LIMIT:
        C,omissions=corr.correction(P,R,degree,delta,0,check)
    if not C:return [],dict(reason="empty correction",screened=0)
    A={key:v for key,v in C.items() if ns.dot(key[0],key[0])<=cut}
    D={key:v for key,v in C.items() if key not in A}
    fields=[R,
        ns.combine((1,corr.linear(A,delta,check)),(1,corr.symmetric_nonlinear(P,A,check))),
        ns.combine((1,corr.linear(D,delta,check)),(1,corr.symmetric_nonlinear(P,D,check))),
        ns60.nonlinear(A,A,check),corr.symmetric_nonlinear(A,D,check),ns60.nonlinear(D,D,check)]
    groups=[corr.groups(F) for F in fields]
    matrices=[]
    for weight in (0,1):
        G=[[Q(0)]*6 for _ in range(6)]
        for i in range(6):
            for j in range(i,6):
                G[i][j]=G[j][i]=integrated(groups[i],groups[j],weight,check)
        matrices.append(G)
    def score(a,b,G):
        x=(Q(1),a,b,a*a,a*b,b*b)
        return sum((G[i][j]*x[i]*x[j] for i in range(6) for j in range(6)),Q(0))
    def scores(ab):
        v=tuple(score(*ab,G) for G in matrices)
        assert min(v)>=0
        return v
    initial=scores((Q(0),Q(0)))
    cache={}
    def evaluate_ab(ab):
        if ab not in cache:cache[ab]=scores(ab)
        return cache[ab]
    def objective_key(ab,kind):
        l2,h1=evaluate_ab(ab)
        if kind=="joint":
            return max(l2/initial[0],h1/initial[1]),h1,l2,abs(ab[0])+abs(ab[1]),ab
        return h1,l2,abs(ab[0])+abs(ab[1]),ab
    if not all(initial):return [],dict(reason="zero norm",screened=0)
    candidates={(a,b) for a in (GRID if A else (Q(0),)) for b in (GRID if D else (Q(0),))}
    winners={}
    for kind in ("joint","H1"):
        best=min(candidates,key=lambda ab:objective_key(ab,kind))
        for j in range(4,8):
            check();a,b=best;d=Q(1,2**j)
            nearby={(a+i*d,b+k*d) for i in (range(-2,3) if A else (0,))
                    for k in (range(-2,3) if D else (0,))}
            best=min(nearby|{best},key=lambda ab:objective_key(ab,kind))
        winners[kind]=best
    out=[]
    for kind,ab in winners.items():
        a,b=ab
        if not (a or b):continue
        W=ns.combine((1,P),(a,A),(b,D))
        if any(W==row[1] for row in out):continue
        if ns.initial(W)!=ns.initial(P):raise ArithmeticError("initial reference changed")
        full=local.defect(W,delta,check)
        predicted=ns.combine(*zip((Q(1),a,b,a*a,a*b,b*b),fields))
        assert full==predicted
        l2,h1=evaluate_ab(ab)
        actual=corr.groups(full)
        assert (integrated(actual,actual,0,check),integrated(actual,actual,1,check))==(l2,h1)
        out.append((kind,W,full,dict(alpha_low=str(a),alpha_high=str(b),
            integrated_L2_sq_ratio=str(l2/initial[0]),integrated_H1_sq_ratio=str(h1/initial[1]))))
    return out,dict(screened=len(cache),band_cut_k_squared=cut,omissions=omissions,
                    baseline_integrated_L2_sq=str(initial[0]),baseline_integrated_H1_sq=str(initial[1]))

def patch(state,x,i,n,a,check):
    delta=prev.delta_at(i,n);M=a.matrix;cuts=mb.CUTS[M]
    if a.policy=="numeric":
        P,meta=base.numeric(state,a.degree,a.limit,delta,a.grid,check)
    else:
        P,meta=local.taylor(h.renewal_lift(state),a.degree,a.limit,delta,check)
    R=local.defect(P,delta,check)
    proposals=[("uncorrected",P,R,{})]
    try:
        extra,screen=corrections(P,R,a.degree,delta,a.extra,a.cut,check)
        proposals+=extra
    except ns.WorkLimit as exc:
        screen=dict(screened=0,work_limit=str(exc))
    tested=[];winner=None
    for index,(name,W,F,detail) in enumerate(proposals):
        check()
        print("IRS35_CANDIDATE "+json.dumps(dict(start=i,requested=n,name=name,
            screened=screen["screened"],detail=detail)),flush=True)
        try:
            audit=energy_audit(W,F,delta,check)
            seq,witness,env=local.make_local(W,F,M,cuts,check)
            rows,proof=prev.scan(seq,i,n,M,cuts,x,check)
        except ns.WorkLimit as exc:
            tested.append(dict(name=name,status="WORK_LIMIT",reason=str(exc)));continue
        info=dict(start=i,requested=n,policy=a.policy,candidate=name,candidate_index=index,
            reference_metrics=meta,correction=detail,screen=screen,physics_audit=audit,
            reference_terms=len(W),full_residual_terms=len(F),envelopes=env,**proof)
        if rows:
            from irs37_adaptive_handoff import from_config
            next_state,carried,end,selected_limit,handoff=from_config(W,x,i,n,rows,a,check)
            info.update(end,handoff_selection=handoff)
            key=objective.ranking(info)
            if winner is None or key<winner[0]:
                winner=(key,W,witness,rows,proof,end,next_state,carried,info)
        short={k:info[k] for k in ("candidate","completed","endpoint_H1_error_upper","failure")}
        if rows:short.update(end,handoff_selection=handoff)
        tested.append(short)
        print("IRS35_CANDIDATE_RESULT "+json.dumps(short),flush=True)
        if rows and info["tail_gate"]:break
    if winner is None:
        return None,dict(start=i,requested=n,screen=screen,candidates=tested),None
    _,W,witness,rows,proof,end,next_state,carried,info=winner
    cert=dict(start=i,requested=n,degree=a.degree,limit=info["handoff_selection"]["selected_limit"],matrix=M,
              policy=a.policy,state_sha256=prev.state_hash(state),incoming_H1=str(x),
              reference=base.encode(W),witness=witness,steps=rows,proof=proof,
              endpoint=end,next_state=prev.state_data(next_state))
    result=base.replay(cert,state,x,i,check)
    assert result==(next_state,carried,end["end"])
    info.update(replayed=True,candidates=tested)
    return result,info,cert

def selftest():
    local.selftest();assert gravity_pressure_control()
    state={((1,0,0),1):(Q(0),Q(1),Q(0)),((-1,0,0),1):(Q(0),Q(-1),Q(0))}
    d=Q(1,16);check=lambda:None
    P,_=local.taylor(h.renewal_lift(state),4,8,d,check)
    assert not local.defect(P,d,check)
    assert energy_audit(P,{},d,check)["energy_identity_exact"]
    bad={k:v for k,v in P.items() if k[2]!=2}
    R=local.defect(bad,d,check)
    proposals,screen=corrections(bad,R,4,d,4,16,check)
    assert screen["screened"]>=11
    assert any(not F and W==P for _,W,F,_ in proposals)
    assert energy_audit(bad,R,d,check)["energy_identity_exact"]

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int,choices=(0,1,2),required=True)
    p.add_argument("--policy",choices=("numeric","baseline"),required=True)
    p.add_argument("--matrix",type=int,choices=(1,2),default=2)
    p.add_argument("--window",type=int,choices=(2,4,8),default=4)
    p.add_argument("--degree",type=int,choices=(4,6),default=4)
    p.add_argument("--limit",type=int,choices=(24,36,48,64),default=24)
    p.add_argument("--grid",type=int,choices=(24,32,48),default=24)
    p.add_argument("--cut",type=int,choices=(4,9,16,25),default=16)
    p.add_argument("--extra",type=int,choices=(0,2,4,8),default=4)
    p.add_argument("--goal",type=int,default=336)
    p.add_argument("--seconds",type=int,default=4500)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    task=json.loads((ROOT/"research/challenges/DRNAS_IRS_19_TEMPORAL.json").read_text())["task"]["tasks"][a.case]
    _,order,w=ns.parse(task);assert order==3 and 0<a.goal<=FINE
    state=ns.initial(w);x=Q(0);i=0
    selftest();start=time.monotonic()
    def check():
        if time.monotonic()-start>a.seconds:raise TimeoutError("IRS35 deadline")
    a.out.mkdir(parents=True,exist_ok=True)
    if list(a.out.glob("patch-*.json.gz")):raise ValueError("use fresh output directory")
    report=dict(case=a.case,policy=a.policy,matrix=a.matrix,degree=a.degree,
        limit=a.limit,cut=a.cut,extra=a.extra,goal=a.goal,task_sha256=ns61.digest(task),
        certified_fine_steps=0,carried_H1_error_upper="0",endpoint_z="1",
        attempts=[],patches=[],verdict="UNKNOWN",universal_regularity="UNKNOWN",
        registered_nhc_certificate=False,scope="specified periodic unforced datum; research replay")
    def save():(a.out/"summary.json").write_text(json.dumps(report,indent=2))
    save();preferred=a.window*local.REFINE
    try:
        while i<a.goal:
            check();n=min(preferred,1<<((a.goal-i).bit_length()-1));result=None
            while n>=1:
                check()
                try:result,info,cert=patch(state,x,i,n,a,check)
                except ns.WorkLimit as exc:
                    info=dict(start=i,requested=n,status="WORK_LIMIT",reason=str(exc));result=None
                report["attempts"].append(info);save()
                if result is None:
                    print("IRS35_REJECT "+json.dumps(info),flush=True)
                    n//=2;continue
                with gzip.open(a.out/f"patch-{i:04d}.json.gz","wt") as f:json.dump(cert,f,separators=(",",":"))
                state,x,i=result;report["patches"].append(info)
                z=prev.z_at(i)
                report.update(certified_fine_steps=i,carried_H1_error_upper=str(x),
                    endpoint_z=str(z),endpoint_time_approx=-2*math.log(float(z)),
                    critical_A_upper=str(min(Q(info["critical_A_before_rounding_upper"]),Q(info["critical_A_after_rounding_upper"]))))
                if info["tail_gate"]:report["verdict"]="REPLAYED_RESEARCH_BRIDGE"
                elif i>=a.goal:report["verdict"]="REPLAYED_FINITE_PREFIX"
                save()
                print("IRS35_PATCH "+json.dumps(dict(end=i,time_approx=report["endpoint_time_approx"],
                    candidate=info["candidate"],screened=info["screen"]["screened"],
                    carried_H1=str(x),tail_gate=info["tail_gate"],replayed=True)),flush=True)
                preferred=min(a.window*local.REFINE,2*n) if info["completed"]==n else max(1,n//2)
                break
            if result is None or report["verdict"]!="UNKNOWN":break
    except (TimeoutError,ns.WorkLimit) as exc:report["limit_reached"]=str(exc)
    report["elapsed_s"]=time.monotonic()-start;save()
    print("IRS35_SUMMARY "+json.dumps({k:v for k,v in report.items() if k not in ("attempts","patches")}),flush=True)
if __name__=="__main__":main()
