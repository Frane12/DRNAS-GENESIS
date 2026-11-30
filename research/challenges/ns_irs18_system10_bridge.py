#!/usr/bin/env python3
"""IRS-18 rational reference -> SYSTEM-10 exact cubic proof.
Only the candidate generator is transferred. The integer full-residual
and matrix-cubic verifier remains unchanged; no new certificate claim.
"""
import argparse,json,sys,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import ns_global_system_03 as base
import ns_global_system_09 as hybrid

def build(scale,K,core):
    sys.path.insert(0,str(core.resolve()/ "runtime/core"))
    from integration import ns65, ns_fourier as ns, ns62
    modes=[dict(k=list(k),wave="sin",amplitude=[str(v) for v in a])
           for k,a in base.source(scale)]
    task=dict(kind="navier_stokes",viscosity=1,modes=modes,max_order=3,
              method="adaptive_minimax_bootstrap")
    _,_,w=ns.parse(task)
    init=ns.initial(w)
    assert all(p==1 for k,p in init)
    ks=base.modes(K)
    expected=base.initial(K,scale)
    for i,k in enumerate(ks):
        assert tuple(F(int(v),base.Q) for v in expected[i])==init.get((k,1),ns.ZERO)
    assert all(k in set(ks) for k,p in init)
    check=lambda:None
    if scale=="shear":
        best=ns65.record_candidate(w,1,0,0,[],check)
        history=[ns65.metrics(best)]
    else:
        d,limit,c=6,18,8
        coeff,_=ns62.optimized_candidate(w,d,limit,c,check)
        assert coeff is not None
        best=ns65.record_candidate(w,d,limit,c,coeff,check)
        best,_=ns65.refine(w,best,check)
        history=[ns65.metrics(best)]
        for lim in (24,30):
            order,_=ns65.rank_missing(best["R"],best["D"],best["coeff"],check)
            added=order[:max(0,lim-len(best["coeff"]))]
            if not added:break
            embedded=ns65.record_candidate(w,d,lim,c,ns65.pad(best["coeff"],added,d),check)
            assert all(embedded[a]==best[a] for a in ("P","D","R","bound"))
            candidate,_=ns65.refine(w,embedded,check)
            if (candidate["bound"],candidate["actual"])<(best["bound"],best["actual"]):
                best=candidate
            history.append(dict(ns65.metrics(candidate),accepted=best is candidate))
    P,D=best["P"],best["D"]
    index={k:i for i,k in enumerate(ks)}
    assert all(r==0 and p==1 and not ns.dot(k,v) for (k,r,h,p),v in P.items())
    # Use rational reconstruction at t=0, not numerical cancellation.
    assert ns62.compact_at_one(P)==init
    deg=max(h for k,r,h,p in P)
    A=np.zeros((deg+1,len(ks),3),float)
    omitted=set()
    for (k,r,h,p),v in P.items():
        if k not in index:
            omitted.add(k)
            continue
        A[h,index[k]]=[float(x) for x in v]
    B=np.asarray([float(x) for x in D])
    assert np.isfinite(A).all() and np.isfinite(B).all()
    return A,B,ks,dict(history=history,best=ns65.metrics(best),omitted_reference_modes=[list(k) for k in sorted(omitted)],
              scope="Projected rational candidate only; all discarded/generated modes remain in full residual.")

def proposals(A,D,ks,K,H,scale,steps):
    pos=[(i,np.array(k,dtype=np.int64),sum(x*x for x in k))
         for i,k in enumerate(ks) if k<tuple(-x for x in k)]
    def quant(raw):
        assert np.isfinite(raw).all() and np.max(np.abs(raw))<1e4
        result=np.zeros((len(ks),3),np.int64)
        for i,k,k2 in pos:
            z=np.rint(raw[i]*base.Q/k2).astype(np.int64)
            result[i]=k2*z-k*np.dot(k,z)
            result[len(ks)-1-i]=-result[i]
        return result
    def evaluate(t):
        z=math.exp(-t/2)
        p=np.polynomial.polynomial.polyval(z,A)
        dp=np.polynomial.polynomial.polyval(z,np.arange(1,len(A))[:,None,None]*A[1:])
        den=np.polynomial.polynomial.polyval(z,D)
        dd=np.polynomial.polynomial.polyval(z,np.arange(1,len(D))*D[1:]) if len(D)>1 else 0
        assert den>0
        return quant(p/den),quant((-z/(2*H))*(dp*den-p*dd)/(den*den))
    B=base.initial(K,scale)
    _,d0=evaluate(0)
    for i in range(steps):
        B1,d1=evaluate((i+1)/H)
        delta=B1-B
        c=np.array([B,d0,3*delta-2*d0-d1,-2*delta+d0+d1],dtype=np.int64)
        assert np.array_equal(c.sum(axis=0),B1)
        yield c
        B,d0=B1,d1

def main():
    p=argparse.ArgumentParser()
    for n in ("K","H","steps","lam","N","stride"):p.add_argument("--"+n,type=int,required=True)
    p.add_argument("--scale",required=True);p.add_argument("--helper",required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--core",type=Path,required=True)
    p.add_argument("--reference",choices=("irs18","baseline"),required=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    proposal=None
    if a.reference=="irs18":
        A,D,ks,meta=build(a.scale,a.K,a.core)
        (a.out/"reference.json").write_text(json.dumps(meta,indent=2))
        print("IRS18_SYSTEM10_REFERENCE "+json.dumps(meta),flush=True)
        proposal=proposals(A,D,ks,a.K,a.H,a.scale,a.steps)
    hybrid.run(a.K,a.H,a.scale,a.steps,a.lam,a.N,a.stride,a.helper,a.out,False,proposal=proposal)
    r=json.loads((a.out/"proof.json").read_text())
    print("IRS18_SYSTEM10_SUMMARY "+json.dumps(dict(reference=a.reference,
          reached=r["reached"],closed_steps=r["closed_steps"],H1_error=r["H1_error"],
          failure=r["failure"],tail_gate=r["tail_gate"],datum_regularity=r["datum_regularity"],
          universal_regularity="UNKNOWN",registered_nhc_certificate=False)),flush=True)

if __name__=="__main__":main()
