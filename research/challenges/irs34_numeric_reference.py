#!/usr/bin/env python3
"""IRS-34: Galerkin trajectory proposes rational polynomial references.
The existing IRS-29/32/33 exact residual, multiband and carried-H1 checks
alone decide acceptance. No assumed accuracy of the numerical trajectory.
Archive each rational reference for a float-independent replay.
"""
import argparse,gzip,json,math,time
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from scipy.fft import fftn,ifftn
import irs32_integral_certificate as prev
import irs33_certificate_objective as objective
import irs29_taylor_harmonic_bridge as local
import irs28_multiband_spectral_tail as mb
from integration import ns62 as h,ns61,ns_fourier as ns

ROOT=prev.ROOT
FINE=prev.FINE
GRID=10**13

def mul(a,b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return out

def interpolate(samples):
    """Exact Lagrange interpolation in s, including the exact s=0 state."""
    d=len(samples)-1; out=ns.vector_map()
    for i,state in enumerate(samples):
        x=Q(i,d); p=[Q(1)]
        for j in range(d+1):
            if i!=j:
                y=Q(j,d); p=mul(p,[-y/(x-y),1/(x-y)])
        for power,c in enumerate(p):
            if c:
                for (k,phase),v in state.items():
                    ns.accumulate(out,(k,0,power,phase),v,c)
    P=ns.clean(out)
    assert all(local.evaluate(P,Q(i,d))==s for i,s in enumerate(samples))
    return P

def numeric(state,degree,limit,delta,grid,check):
    """Odd solenoidal Fourier Galerkin RK4, only a candidate generator."""
    assert all(p==1 for k,p in state)
    kmax=max((max(map(abs,k)) for k,p in state),default=1)
    N=max(grid,8*((3*kmax+8)//8))
    if N>64:raise ns.WorkLimit("numerical proposal grid limit")
    k=np.rint(np.fft.fftfreq(N)*N).astype(int)
    K=np.array(np.meshgrid(k,k,k,indexing="ij"))
    q=np.sum(K*K,axis=0); mask=np.max(abs(K),axis=0)<=(N-1)//3
    inv=np.divide(1.,q,out=np.zeros_like(q,dtype=float),where=q>0)
    ax=(1,2,3)
    cross=lambda a,b:np.cross(a,b,axisa=0,axisb=0,axisc=0)
    proj=lambda a:(a-K*np.sum(K*a,axis=0)*inv)*mask
    def rhs(a):
        u=ifftn(a,axes=ax,norm="forward").real
        w=ifftn(1j*cross(K,a),axes=ax,norm="forward").real
        return proj(fftn(cross(u,w),axes=ax,norm="forward"))-q*a
    v=np.zeros((3,N,N,N),complex)
    for (wave,p),a in state.items():
        v[(slice(None),)+tuple(j%N for j in wave)]=1j*np.array([float(x) for x in a])
    v=proj(v); snapshots=[]; t=0.
    for i in range(1,degree+1):
        target=-2*math.log1p(-float(delta)*i/degree)
        while t<target-1e-14:
            check();dt=min(.00025,.5/max(1.,float(q[mask].max())),target-t)
            a=rhs(v);b=rhs(v+dt*a/2);c=rhs(v+dt*b/2);d=rhs(v+dt*c)
            v=proj(v+dt*(a+2*b+2*c+d)/6);t+=dt
            if not np.all(np.isfinite(v)):raise ns.WorkLimit("nonfinite numerical proposal")
        snapshots.append(v.copy())
    score=np.maximum.reduce([q*np.sum(abs(a)**2,axis=0) for a in snapshots])
    keep={k for k,p in state if k>ns.ZERO}
    # Keep every incoming mode, add a limited number of important new harmonics.
    target=max(limit,len(keep))+max(2,limit//8)
    for flat in np.argsort(score.ravel())[::-1]:
        if len(keep)>=target or score.ravel()[flat]<1e-26:break
        j=np.unravel_index(flat,q.shape)
        wave=tuple(int(x) for x in K[(slice(None),)+j])
        if wave>ns.ZERO:keep.add(wave)
    samples=[state]
    for v in snapshots:
        check();sample={}
        for wave in sorted(keep):
            j=tuple(x%N for x in wave)
            z=v[(slice(None),)+j]
            # enforce exact reality, odd symmetry and solenoidality
            zz=(z.imag-v[(slice(None),)+tuple((-x)%N for x in wave)].imag)/2
            pivot=max(range(3),key=lambda j:abs(wave[j]))
            a=[Q(int(round(float(x)*GRID)),GRID) for x in zz]
            a[pivot]=-sum(wave[j]*a[j] for j in range(3) if j!=pivot)/wave[pivot]
            if any(a):
                sample[wave,1]=tuple(a)
                sample[tuple(-x for x in wave),1]=tuple(-x for x in a)
        samples.append(sample)
    P=interpolate(samples)
    return P,dict(numeric_grid=N,degree=degree,reference_pairs=len(keep),
                  rounding_grid=GRID,proposal_only=True)

def encode(P):
    return [dict(k=list(k),power=j,phase=p,v=list(map(str,v)))
            for (k,r,j,p),v in sorted(P.items())]

def decode(rows,state,degree):
    P={}
    for row in rows:
        k=tuple(row["k"]);j=row["power"];p=row["phase"];v=tuple(map(Q,row["v"]))
        if len(k)!=3 or len(v)!=3 or any(type(x) is not int for x in k) or k==ns.ZERO or type(j) is not int or not 0<=j<=degree or p!=1 or ns.dot(k,v) or not any(v):
            raise ArithmeticError("invalid rational reference")
        key=(k,0,j,p)
        if key in P:raise ArithmeticError("duplicate reference coefficient")
        P[key]=v
    if ns.initial(P)!=state:raise ArithmeticError("reference initial mismatch")
    if any(P.get((tuple(-x for x in k),r,j,p))!=tuple(-x for x in v) for (k,r,j,p),v in P.items()):
        raise ArithmeticError("reference conjugacy mismatch")
    return P

def replay(cert,state,x,i,check):
    """No numerical trajectory reconstruction: only archived rationals."""
    if cert["start"]!=i or Q(cert["incoming_H1"])!=x or cert["state_sha256"]!=prev.state_hash(state):
        raise ArithmeticError("broken certificate chain")
    n=cert["requested"];M=cert["matrix"];cuts=mb.CUTS[M]
    delta=prev.delta_at(i,n)
    P=decode(cert["reference"],state,cert["degree"])
    R=local.defect(P,delta,check)
    seq,_,_=local.make_local(P,R,M,cuts,check,cert["witness"])
    rows,proof=prev.scan(seq,i,n,M,cuts,x,check,cert["steps"])
    if not rows:raise ArithmeticError("empty certified interval")
    next_state,carried,end=objective.endpoint_info(P,x,i,n,rows,cert["limit"],check)
    fields=("completed","initial_H1_error_upper","endpoint_H1_error_upper","peak_H1_error_upper")
    if any(proof[k]!=cert["proof"][k] for k in fields) or end!=cert["endpoint"] or prev.state_data(next_state)!=cert["next_state"]:
        raise ArithmeticError("replay endpoint mismatch")
    return next_state,carried,end["end"]

def patch(state,x,i,n,a,check):
    delta=prev.delta_at(i,n);M=a.matrix;cuts=mb.CUTS[M]
    if a.policy=="numeric":
        P,meta=numeric(state,a.degree,a.limit,delta,a.grid,check)
    else:
        P,meta=local.taylor(h.renewal_lift(state),a.degree,a.limit,delta,check)
    serialized=encode(P)
    assert decode(serialized,state,a.degree)==P
    R=local.defect(P,delta,check)
    seq,witness,env=local.make_local(P,R,M,cuts,check)
    rows,proof=prev.scan(seq,i,n,M,cuts,x,check)
    info=dict(start=i,requested=n,policy=a.policy,reference_metrics=meta,
              reference_terms=len(P),full_residual_terms=len(R),envelopes=env,**proof)
    if not rows:return None,info,None
    from irs37_adaptive_handoff import from_config
    state1,carried,end,selected_limit,handoff=from_config(P,x,i,n,rows,a,check)
    cert=dict(start=i,requested=n,degree=a.degree,limit=selected_limit,matrix=M,
              policy=a.policy,state_sha256=prev.state_hash(state),incoming_H1=str(x),
              reference=serialized,witness=witness,steps=rows,proof=proof,
              endpoint=end,next_state=prev.state_data(state1))
    result=replay(cert,state,x,i,check)
    assert result==(state1,carried,end["end"])
    info.update(end,replayed=True,handoff_selection=handoff)
    return result,info,cert

def selftest():
    local.selftest()
    w={((1,0,0),1):(Q(0),Q(1),Q(0)),((-1,0,0),1):(Q(0),Q(-1),Q(0))}
    d=Q(1,16);P,_=numeric(w,4,8,d,16,lambda:None)
    assert decode(encode(P),w,4)==P
    # Analytic heat shear at the endpoint, numerical proposal only.
    expected={k:tuple((1-d)**2*x for x in v) for k,v in w.items()}
    assert h.renewal_h1(ns.combine((1,local.evaluate(P,Q(1))),(-1,expected)))<Q(1,10**8)
    bad=encode(P);bad[0]["v"]=["1","0","0"]
    try:decode(bad,w,4)
    except ArithmeticError:pass
    else:raise ArithmeticError("invalid coefficient accepted")

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int,choices=(0,1,2),required=True)
    p.add_argument("--policy",choices=("numeric","baseline"),default="numeric")
    p.add_argument("--matrix",type=int,choices=(1,2),default=2)
    p.add_argument("--window",type=int,choices=(2,4,8),default=4)
    p.add_argument("--degree",type=int,choices=(4,6),default=4)
    p.add_argument("--limit",type=int,choices=(24,36,48,64),default=24)
    p.add_argument("--grid",type=int,choices=(24,32,48),default=24)
    p.add_argument("--goal",type=int,default=336)
    p.add_argument("--seconds",type=int,default=4800)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--replay",action="store_true")
    a=p.parse_args()
    task=json.loads((ROOT/"research/challenges/DRNAS_IRS_19_TEMPORAL.json").read_text())["task"]["tasks"][a.case]
    _,order,w=ns.parse(task);assert order==3
    state=ns.initial(w);x=Q(0);i=0
    start=time.monotonic()
    def check():
        if time.monotonic()-start>a.seconds:raise TimeoutError("IRS34 deadline")
    if a.replay:
        report=json.loads((a.out/"summary.json").read_text())
        assert report["task_sha256"]==ns61.digest(task)
        for file in sorted(a.out.glob("patch-*.json.gz")):
            with gzip.open(file,"rt") as f:cert=json.load(f)
            state,x,i=replay(cert,state,x,i,check)
        assert i==report["certified_fine_steps"] and x==Q(report["carried_H1_error_upper"])
        print("IRS34_ARCHIVE_REPLAY "+json.dumps(dict(steps=i,carried_H1=str(x))),flush=True)
        return
    selftest();a.out.mkdir(parents=True,exist_ok=True)
    assert 0<a.goal<=FINE
    if list(a.out.glob("patch-*.json.gz")):raise ValueError("use fresh output directory")
    report=dict(case=a.case,policy=a.policy,matrix=a.matrix,degree=a.degree,
                limit=a.limit,grid=a.grid,goal=a.goal,task_sha256=ns61.digest(task),
                certified_fine_steps=0,carried_H1_error_upper="0",endpoint_z="1",
                attempts=[],patches=[],verdict="UNKNOWN",universal_regularity="UNKNOWN",
                registered_nhc_certificate=False,scope="specified periodic datum only; research replay")
    def save():(a.out/"summary.json").write_text(json.dumps(report,indent=2))
    save();preferred=a.window*local.REFINE
    try:
        while i<a.goal:
            check()
            n=min(preferred,1<<((a.goal-i).bit_length()-1)); result=None
            while n>=1:
                check()
                print("IRS34_ATTEMPT "+json.dumps(dict(start=i,window=n,policy=a.policy,carried_H1=str(x))),flush=True)
                try:result,info,cert=patch(state,x,i,n,a,check)
                except ns.WorkLimit as exc:
                    info=dict(start=i,requested=n,status="WORK_LIMIT",reason=str(exc));result=None
                report["attempts"].append(info);save()
                if result is None:
                    print("IRS34_REJECT "+json.dumps(info),flush=True)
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
                print("IRS34_PATCH "+json.dumps(dict(end=i,time_approx=report["endpoint_time_approx"],
                    carried_H1=str(x),tail_gate=info["tail_gate"],replayed=True)),flush=True)
                preferred=min(a.window*local.REFINE,2*n) if info["completed"]==n else max(1,n//2)
                break
            if result is None or report["verdict"]!="UNKNOWN":break
    except (TimeoutError,ns.WorkLimit) as exc:report["limit_reached"]=str(exc)
    report["elapsed_s"]=time.monotonic()-start;save()
    print("IRS34_SUMMARY "+json.dumps({k:v for k,v in report.items() if k not in ("attempts","patches")}),flush=True)
if __name__=="__main__":main()
