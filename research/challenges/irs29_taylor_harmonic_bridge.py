#!/usr/bin/env python3
"""IRS-29: local PDE Taylor jet + coherent Fourier summation + IRS-28 bridge.

Same normalized periodic Navier-Stokes datum. Let s=(1-z)/delta, z=e^(-t/2).
(1-delta*s) U_s = 2 delta (Delta U + B(U,U)).
Construct rational Taylor coefficients, summing every convolution into its
output harmonic before optional symmetric support selection. The finite
Taylor polynomial is a reference, NOT assumed to be the exact solution.
Recompute its full residual, including every omitted harmonic. Local
Bernstein bounds, four-band comparison and signed PSD core certify the
continuous initial patch. At its endpoint pay the exact H1 reference jump
to the archived IRS-20 rational trajectory and continue with IRS-28.
An accepted partial prefix is not a global regularity result.
"""
import argparse,gzip,hashlib,json,sys,time
from copy import deepcopy
from fractions import Fraction as Q
from math import comb
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration import ns66 as temporal,ns62 as h,ns61,ns60,ns_fourier as ns
import irs24_adaptive_dissipation_bridge as adaptive
import irs25_signed_spectral_dissipation as spectral
import irs26_temporal_triad_ledger as triad
import irs27_exact_signed_low_block as signed
import irs28_multiband_spectral_tail as mb

BASE=512
REFINE=4
ZT=Q(1,16)

def lap(A):
    return {key:tuple(-ns.dot(key[0],key[0])*x for x in v) for key,v in A.items()}

def retain(A,limit):
    """Select conjugate pairs only AFTER exact coherent summation."""
    candidates=[]
    for (k,r,j,p),v in A.items():
        assert r==j==0 and p==1 and ns.dot(k,v)==0
        assert A.get((tuple(-x for x in k),0,0,p))==tuple(-x for x in v)
        if k>ns.ZERO:
            candidates.append((ns.dot(k,k)*ns.dot(v,v),k,p))
    ranked=sorted(candidates,key=lambda x:(-x[0],x[1],x[2]))
    keep={k for _,k,_ in ranked[:limit]}
    chosen={key:v for key,v in A.items() if key[0] in keep or tuple(-x for x in key[0]) in keep}
    omitted={key:v for key,v in A.items() if key not in chosen}
    return chosen,dict(full_modes=len(A),retained_modes=len(chosen),
                       omitted_H1_upper=str(h.renewal_h1(ns.initial(omitted))))

def taylor(w,degree,limit,delta,check):
    state=ns.initial(w)
    assert all(p==1 for k,p in state)
    a=[h.renewal_lift(state)];metrics=[]
    for m in range(degree):
        check()
        # Each ordered pair contributes. No absolute values or per-triad
        # estimates are taken in constructing the Taylor coefficient.
        nonlinear=ns.combine(*((1,ns60.nonlinear(a[j],a[m-j],check)) for j in range(m+1)))
        full=ns.combine((delta*Q(m,m+1),a[m]),
                        (2*delta/(m+1),lap(a[m])),(2*delta/(m+1),nonlinear))
        chosen,row=retain(full,limit)
        a.append(chosen)
        row["order"]=m+1
        metrics.append(row)
    P=ns.clean({(k,r,m,p):v for m,A in enumerate(a) for (k,r,j,p),v in A.items()})
    assert ns.initial(P)==state
    return P,metrics

def defect(P,delta,check):
    # Full residual in the normalized physical PDE: B+Delta-U_t.
    dt=h.field_poly_mul(h.field_z_derivative(P),[1/(2*delta),Q(-1,2)],check)
    R=ns.combine((1,ns60.nonlinear(P,P,check)),(1,lap(P)),(-1,dt))
    assert all(not r and ns.dot(k,v)==0 for (k,r,j,p),v in R.items())
    return R

def evaluate(P,z):
    row=ns.vector_map()
    for (k,r,j,p),v in P.items():
        assert r==0
        ns.accumulate(row,(k,p),v,z**j)
    return ns.clean(row)

def vector_bern(P,check):
    n=max((j for k,r,j,p in P),default=0)
    out=[]
    for i in range(n+1):
        check();row=ns.vector_map()
        for (k,r,j,p),v in P.items():
            assert r==0
            if j<=i:ns.accumulate(row,(k,p),v,Q(comb(i,j),comb(n,j)))
        out.append(ns.clean(row))
    return out

def power_bern(p):
    return h.bernstein(p,len(p)-1)

def make_local(P,R,M,cuts,check,witness=None):
    """Use the IRS-28 four-band bounds on the local Taylor polynomial."""
    states=vector_bern(P,check);seq={};witnesses=[];edge_count=0
    if witness is not None and len(witness)!=len(states):raise ValueError("witness count")
    for j,state in enumerate(states):
        check()
        row,edges=mb.shell_vertex(state,cuts,check);edge_count+=edges
        coeff=h.energy_matrix_coefficients(h.renewal_lift(state),{},M,check)
        low,cr,high,_,_=h.energy_matrix_interval(coeff,Q(1),M)
        ll,lh,hl,_,_,_=coeff
        modes=h.matrix_low_modes(M)
        for k2 in sorted({ns.dot(k,k) for k in modes}):
            row[str(k2)]=max((low.get(k,Q(0)) for k in modes if ns.dot(k,k)==k2),default=Q(0))
        row["lh"]=max(lh.get(0,{}).values(),default=Q(0))
        row["hl"]=max(hl.get(0,{}).values(),default=Q(0))
        row["high"]=high
        strain=sum(((ns60.sqrt_upper(ns.dot(k,k))+ns.dot(k,k))*ns60.sqrt_upper(ns.dot(v,v))
                    for (k,p),v in state.items()),Q(0))
        mu=h.energy_matrix_rate((low,cr,high,Q(0),Q(0)),M,Q(0))[3]
        row["scalar"]=min(strain,max(Q(0),mu))
        S,H,K=signed.signed_matrix(state,M,check)
        rr=[]
        for i,d in enumerate(signed.DAMPINGS):
            cert=signed.propose(S,H,K,d,check) if witness is None else witness[j][i]
            margin=signed.exact_psd(S,H,K,d,cert)
            if margin is None or margin!=cert["margin"]:raise ArithmeticError("local PSD replay rejected")
            row["signed"+str(i)]=Q(cert["lambda"]);rr.append(cert)
        witnesses.append(rr)
        if not seq:seq={k:[] for k in row}
        assert set(seq)==set(row)
        for k,v in row.items():seq[k].append(v)
        print("IRS29_TAYLOR_VERTEX "+json.dumps(dict(index=j,total=len(states),edges=edges)),flush=True)
    seq["force"]=[h.renewal_h1(a) for a in vector_bern(R,check)]
    # Gram polynomial is formed only after summing each output harmonic.
    seq["gram"]=power_bern(spectral.gram(R,check))
    seq["l2gram"]=power_bern(triad.l2_gram(R,check))
    return seq,witnesses,dict(vertices=len(states),edges=edge_count,full_residual_terms=len(R))

def local_partition(coeff,n):
    if n<1 or n&(n-1):raise ValueError("dyadic partition required")
    rows=[coeff]
    while len(rows)<n:rows=[c for r in rows for c in adaptive.split(r,Q(1,2))]
    return rows

def local_bounds(seq,n,check):
    vals={}
    for k,b in seq.items():
        check()
        vals[k]=[ns61.up(max(row) if k.startswith("signed") else max(Q(0),max(row)))
                 for row in local_partition(b,n)]
    for i in range(n):
        a={k:v[i] for k,v in vals.items()}
        a["force_gram"]=ns60.sqrt_upper(a.pop("gram"))
        a["F"]=min(a["force"],a["force_gram"])
        yield a

def error_step(x,a,i,n,M,cuts,check,row=None):
    if row is None:return mb.choose(x,a,i,n,M,cuts,check)
    if type(row["split"]) is not int:return None
    return mb.step(x,a,i,n,M,cuts,row["split"],Q(row["cap"]),Q(row["theta"]),row["weights"])

def prefix(seq,n,M,cuts,check,rows=None):
    """Local reference s runs 0->1; physical duration comes from global z."""
    x=Q(0);peak=Q(0);accepted=[];failure=None
    for i,a in enumerate(local_bounds(seq,n,check)):
        check()
        if rows is not None and i>=len(rows):break
        row=error_step(x,a,i,BASE*REFINE,M,cuts,check,None if rows is None else rows[i])
        if row is None:
            rate,multi,legacy,_,_=mb.rate_bound(a,M,cuts,Q(1))
            failure=dict(index=i,H1_force=str(a["F"]),H1_error_upper=str(x),
                         multiband_rate_full_diffusion=str(multi),legacy_rate=str(legacy))
            break
        if rows is not None and row!=rows[i]:raise ArithmeticError("local step replay mismatch")
        accepted.append(row);x=Q(row["endpoint"]);peak=max(peak,Q(row["peak"]))
    if rows is not None and len(accepted)!=len(rows):raise ArithmeticError("local prefix replay rejected")
    return accepted,dict(completed=len(accepted),segments=n,complete=len(accepted)==n,
        equivalent_512_segments=str(Q(len(accepted),REFINE)),endpoint_H1_error_upper=str(x),
        peak_error_upper=str(peak),failure=failure)

def reference_jump(P,A,D,delta):
    left=evaluate(P,Q(1));z=1-delta
    den=h.poly_eval(D,z)
    if den<=0:raise ArithmeticError("bad handoff denominator")
    right={k:tuple(x/den for x in v) for k,v in evaluate(A,z).items()}
    jump=h.renewal_h1(ns.combine((1,left),(-1,right)))
    return jump

def continuation(env,offsets,M,cuts,j,x,Au,check,rows=None):
    accepted=[];failure=None
    for i,a in enumerate(signed.bounds(env,offsets,BASE,check)):
        if i<j:continue
        check()
        if rows is not None and len(accepted)>=len(rows):break
        row=error_step(x,a,i,BASE,M,cuts,check,None if rows is None else rows[len(accepted)])
        if row is None:
            rate,multi,legacy,_,_=mb.rate_bound(a,M,cuts,Q(1))
            failure=dict(index=i,H1_force=str(a["F"]),H1_error_upper=str(x),
                         multiband_rate_full_diffusion=str(multi),legacy_rate=str(legacy))
            break
        if rows is not None and row!=rows[len(accepted)]:raise ArithmeticError("continuation replay mismatch")
        accepted.append(row);x=Q(row["endpoint"])
    if rows is not None and len(accepted)!=len(rows):raise ArithmeticError("continuation prefix rejected")
    reached=j+len(accepted);tail=Au+spectral.constants(0)[0]*x
    ok=reached==BASE and tail<Q(1,3)
    return accepted,dict(completed=reached,segments=BASE,endpoint_H1_error_upper=str(x),
        endpoint_A_upper=str(tail) if reached==BASE else None,
        tail_gate=ok,failure=failure)

def selftest():
    # A single transverse sine shear has no nonlinear term. Its Taylor
    # recurrence must agree with the exact heat solution (1-delta*s)^2.
    w={((1,0,0),1,0,1):(Q(0),Q(1),Q(0)),
       ((-1,0,0),1,0,1):(Q(0),Q(-1),Q(0))}
    d=Q(1,16)
    P,metrics=taylor(w,4,8,d,lambda:None)
    assert not defect(P,d,lambda:None)
    assert evaluate(P,Q(1))=={k:tuple((1-d)**2*x for x in v) for k,v in ns.initial(w).items()}
    assert all(Q(r["omitted_H1_upper"])==0 for r in metrics)
    assert local_partition([Q(0),Q(1)],2)==[[Q(0),Q(1,2)],[Q(1,2),Q(1)]]
    # A deliberately missing Taylor coefficient must be visible in the
    # untruncated residual.
    bad={k:v for k,v in P.items() if k[2]!=2}
    assert defect(bad,d,lambda:None)
    assert reference_jump(P,P,[Q(1)],Q(0))==0

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int,choices=(0,1,2),required=True)
    p.add_argument("--policy",choices=("free","jet"),required=True)
    p.add_argument("--matrix",type=int,choices=(1,2),required=True)
    p.add_argument("--window",type=int,choices=(8,16),required=True)
    p.add_argument("--degree",type=int,choices=(4,6),required=True)
    p.add_argument("--limit",type=int,choices=(24,36),required=True)
    p.add_argument("--artifact",type=Path,required=True)
    p.add_argument("--bridge-source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=int,default=2100)
    args=p.parse_args()
    sys.path.insert(0,str(args.bridge_source.resolve()/"research/challenges"))
    import irs22_continuous_bridge as bridge
    selftest();start=time.monotonic()
    def check():
        if time.monotonic()-start>args.seconds:raise TimeoutError("IRS29 deadline")
    args.out.mkdir(parents=True,exist_ok=True)
    raw=args.artifact.read_bytes();data=json.loads(raw)
    tasks=json.loads((ROOT/"research/challenges/DRNAS_IRS_19_TEMPORAL.json").read_text())["task"]["tasks"]
    task=tasks[args.case]
    assert data["case"]==args.case and data["policy"]==args.policy
    assert data["exact_residual_replay"] is True
    assert data["verdict"] in ("UNKNOWN","REPLAYED_SCOPED_CERTIFICATE")
    _,order,w=ns.parse(task);assert order==3
    d,n,c,coeff=(data["best_candidate"][k] for k in ("degree","limit","c","coeff"))
    M=args.matrix;cuts=mb.CUTS[M];j=args.window
    delta=(1-ZT)*Q(j,BASE);local_n=j*REFINE
    report=dict(case=args.case,policy=args.policy,matrix=M,cuts=cuts,window=j,
        taylor_degree=args.degree,limit=args.limit,delta=str(delta),
        artifact_sha256=hashlib.sha256(raw).hexdigest(),task_sha256=ns61.digest(task),
        verdict="UNKNOWN",registered_nhc_certificate=False,universal_regularity="UNKNOWN",
        scope="Same unforced periodic initial datum; local Taylor reference and archived continuation only.")
    def save():(args.out/"summary.json").write_text(json.dumps(report,indent=2))
    def archive(name,content):
        with gzip.open(args.out/name,"wt") as f:json.dump(content,f,separators=(",",":"))
    save()
    try:
        P,coeff_metrics=taylor(w,args.degree,args.limit,delta,check)
        R=defect(P,delta,check)
        report.update(taylor_orders=coeff_metrics,taylor_terms=len(P),full_residual_terms=len(R),
                      first_nonzero_residual_order=min((k[2] for k in R),default=None),
                      residual_at_initial_H1_upper=str(h.renewal_h1(evaluate(R,Q(0)))))
        print("IRS29_TAYLOR "+json.dumps(report),flush=True);save()
        seq,local_witness,metrics=make_local(P,R,M,cuts,check)
        report["local_envelopes"]=metrics
        rows,local=prefix(seq,local_n,M,cuts,check)
        report["local"]=local;save()
        print("IRS29_LOCAL "+json.dumps(local),flush=True)
        archive("local_witness.json.gz",dict(matrix=local_witness,steps=rows))
        if rows:
            # Fresh reconstruction, exact replay of all accepted prefix steps.
            P0,m0=taylor(w,args.degree,args.limit,delta,check);R0=defect(P0,delta,check)
            assert P0==P and R0==R and m0==coeff_metrics
            seq0,_,_=make_local(P0,R0,M,cuts,check,local_witness)
            _,proof=prefix(seq0,local_n,M,cuts,check,rows)
            assert proof["completed"]==local["completed"]
            assert proof["endpoint_H1_error_upper"]==local["endpoint_H1_error_upper"]
            bad=deepcopy(rows[0]);bad["endpoint"]="999"
            a=next(local_bounds(seq0,local_n,check))
            assert error_step(Q(0),a,0,BASE*REFINE,M,cuts,check,bad)!=bad
            report["local_replay"]=True;save()
        if local["complete"]:
            candidate=temporal.record(w,d,n,c,coeff,check)
            assert candidate["bound"]==Q(data["best_exact_upper"]),"archived bound mismatch"
            A,D,RA=(candidate[k] for k in ("P","D","R"))
            jump=reference_jump(P,A,D,delta)
            x=ns61.up(Q(local["endpoint_H1_error_upper"])+jump)
            Au=bridge.endpoint_A(A,D)
            report["handoff"]=dict(jump_H1_upper=str(jump),total_H1_error_upper=str(x))
            print("IRS29_HANDOFF "+json.dumps(report["handoff"]),flush=True);save()
            env,offsets,witness,metrics=mb.build(A,D,RA,M,cuts,check)
            more,tail=continuation(env,offsets,M,cuts,j,x,Au,check)
            report["continuation"]=tail;save()
            print("IRS29_CONTINUATION "+json.dumps(tail),flush=True)
            archive("continuation_witness.json.gz",dict(matrix=witness,steps=more))
            if tail["tail_gate"]:
                A0,D0,RA0=temporal.recipe(w,d,n,c,coeff)
                assert reference_jump(P0,A0,D0,delta)==jump
                au0=bridge.endpoint_A(A0,D0);assert au0==Au
                replay,off0,_,_=mb.build(A0,D0,RA0,M,cuts,check,witness)
                assert off0==offsets
                _,tail0=continuation(replay,off0,M,cuts,j,x,au0,check,more)
                assert tail0==tail
                report["verdict"]="REPLAYED_RESEARCH_BRIDGE"
    except (TimeoutError,ns.WorkLimit) as exc:
        report["limit_reached"]=str(exc)
    report["elapsed_s"]=time.monotonic()-start;save()
    print("IRS29_SUMMARY "+json.dumps(report),flush=True)
if __name__=="__main__":main()
