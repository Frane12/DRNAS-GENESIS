#!/usr/bin/env python3
"""IRS-31 research: exact substitution audit and integrated residual discovery.

On the normalized unforced periodic 3D equation, compare projected advection,
the rotational (Lamb) form and stress divergence on every finite Fourier
reference. Search rational multiples of an exact heat-semigroup residual
correction. The objective is the exact integrated squared H1 norm of the
FULL residual, not an error bound for the PDE solution. No production NHC
registration, assumed convergence, or general regularity claim.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration import ns_fourier as ns

def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])

def curl(V):
    out=ns.vector_map()
    for (k,r,n,a),v in V.items():
        phase=(a+1)%4
        ns.accumulate(out,(k,r,n,phase%2),cross(k,v),-1 if phase>=2 else 1)
    return ns.clean(out)

def projected(raw):
    out=ns.vector_map()
    for (k,r,n,a),v in raw.items():
        if k==ns.ZERO:
            assert not any(v), "nonzero mean forcing"
            continue
        longitudinal=Q(ns.dot(k,v),ns.dot(k,k))
        ns.accumulate(out,(k,r,n,a),tuple(x-longitudinal*y for x,y in zip(v,k)),1)
    return ns.clean(out)

def alternative(V,form,check):
    """Sum coherent signed contributions before projecting, never truncate."""
    if len(V)**2>ns.MAX_PAIR_PRODUCTS:
        raise ns.WorkLimit("alternative Fourier pair budget")
    out=ns.vector_map()
    for (p,r,m,a),u in V.items():
        check()
        assert ns.dot(p,u)==0
        for (q,s,n,b),v in V.items():
            k=tuple(x+y for x,y in zip(p,q))
            if form=="lamb":
                vec=cross(u,cross(q,v))
                phase=(a+b+1)%4
            elif form=="stress":
                vec=tuple(ns.dot(k,u)*x for x in v)
                phase=(a+b-1)%4
            else:
                raise ValueError(form)
            if any(vec):
                ns.accumulate(out,(k,r+s,m+n,phase%2),vec,-1 if phase>=2 else 1)
    raw=ns.clean(out)
    return projected(raw),raw

def group(V):
    out=defaultdict(list)
    for (k,r,m,a),v in V.items():
        out[k,a].append((r,m,v))
    return out

def inner_integral(A,B,check):
    """Exact integral over t >= 0 of normalized real Fourier H1 inner product."""
    a,b=group(A),group(B)
    result=Q(0)
    for (k,phase),rows in a.items():
        check()
        weight=1+ns.dot(k,k)
        for r,m,u in rows:
            for s,n,v in b.get((k,phase),()):
                assert r+s>0
                result+=weight*ns.dot(u,v)*ns.moment(r+s,m+n)
    return result

def initial_h1_sq(V):
    return sum(((1+ns.dot(k,k))*ns.dot(v,v) for (k,_),v in ns.initial(V).items()),Q(0))

def energy_identity(V,B,check):
    """All-time polynomial-exponential coefficients of <V,B(V,V)> vanish."""
    a,b=group(V),group(B)
    out=defaultdict(Q)
    for key,rows in a.items():
        check()
        for r,m,u in rows:
            for s,n,v in b.get(key,()):
                out[r+s,m+n]+=ns.dot(u,v)
    assert all(x==0 for x in out.values()),"nonlinear energy identity violated"

def beltrami_factor(V):
    if not V:return None
    W=curl(V)
    for key,u in V.items():
        for i,x in enumerate(u):
            if x:
                a=Q(W.get(key,ns.ZERO)[i],x)
                return str(a) if W==ns.combine((a,V)) else None

def audit(V,check):
    B=ns.nonlinear(V,V,check)
    L,raw=alternative(V,"lamb",check)
    S,_=alternative(V,"stress",check)
    assert B==L==S,"projected substitution mismatch"
    energy_identity(V,B,check)
    return B,dict(identities_exact=True,energy_exchange_exact_zero=True,
        beltrami_factor=beltrami_factor(V),projected_terms=len(B),raw_lamb_terms=len(raw),
        raw_lamb_integrated_H1_sq=str(inner_integral(raw,raw,check)),
        projected_integrated_H1_sq=str(inner_integral(B,B,check)))

def defect(V,check):
    return ns.combine((1,ns.heat(V)),(-1,ns.nonlinear(V,V,check)))

def correction_search(V,R,check):
    # Solve (d_t-Delta) C = -R with C(0)=0 exactly, including resonances.
    C=ns.duhamel(ns.combine((-1,R)))
    assert not ns.initial(C)
    assert ns.heat(C)==ns.combine((-1,R))
    # R(V+a C) = R + a L + a^2 T, including all new output harmonics.
    L=ns.combine((1,ns.heat(C)),(-1,ns.nonlinear(V,C,check)),(-1,ns.nonlinear(C,V,check)))
    T=ns.combine((-1,ns.nonlinear(C,C,check)))
    fields=[R,L,T]
    gram=[[Q(0)]*3 for _ in range(3)]
    for i in range(3):
        for j in range(i,3):
            gram[i][j]=gram[j][i]=inner_integral(fields[i],fields[j],check)
    def score(a):
        return sum((gram[i][j]*a**(i+j) for i in range(3) for j in range(3)),Q(0))
    grid={Q(0),Q(1),Q(2),Q(-1,16),Q(-1,256)}
    grid.update(Q(1,2**j) for j in range(1,13))
    grid.update(Q(j,32) for j in range(1,33))
    best=min(grid,key=lambda a:(score(a),abs(a),a))
    for j in range(7,15):
        step=Q(1,2**j)
        grid.update(best+n*step for n in range(-4,5))
        best=min(grid,key=lambda a:(score(a),abs(a),a))
    value=score(best)
    assert 0<=value<=score(Q(0))
    W=ns.combine((1,V),(best,C))
    assert ns.initial(W)==ns.initial(V)
    actual=defect(W,check)
    assert actual==ns.combine((1,R),(best,L),(best**2,T))
    assert inner_integral(actual,actual,check)==value
    B,identity=audit(W,check)
    return W,actual,dict(alpha=str(best),candidates=len(grid),reference_terms=len(W),
        residual_terms=len(actual),residual_initial_H1_sq=str(initial_h1_sq(actual)),
        residual_integrated_H1_sq=str(value),baseline_integrated_H1_sq=str(score(Q(0))),
        score_ratio=None if not score(Q(0)) else str(value/score(Q(0))),
        full_residual_replayed=True,**identity)

def mode(k,w,v):
    return dict(k=list(k),wave=w,amplitude=list(v))
def datum(case):
    if case in (0,1,2):
        scale=(1,256,4096)[case]
        raw=[((0,1,0),"sin",(16,0,0)),((1,0,0),"sin",(0,0,16)),
             ((1,1,0),"sin",(0,0,-16)),((0,0,1),"sin",(1,0,0))]
        # Same normalized initial data as IRS-19/29/30, with no change in domain.
        return dict(kind="navier_stokes",viscosity=1,modes=[
            mode(k,w,[str(Q(x,scale)) for x in v]) for k,w,v in raw])
    if case==3: # exact heat shear
        return dict(kind="navier_stokes",viscosity=1,modes=[mode((0,1,0),"sin",(1,0,0))])
    if case==4: # curl u = u: ABC Beltrami flow
        return dict(kind="navier_stokes",viscosity=1,modes=[
            mode((0,0,1),"sin",(1,0,0)),mode((0,1,0),"cos",(1,0,0)),
            mode((1,0,0),"sin",(0,1,0)),mode((0,0,1),"cos",(0,1,0)),
            mode((0,1,0),"sin",(0,0,1)),mode((1,0,0),"cos",(0,0,1))])
    raise ValueError(case)

def selftest(check):
    for case in (3,4):
        _,_,V=ns.parse(datum(case))
        B,a=audit(V,check)
        assert not B and not defect(V,check)
        if case==4:assert a["beltrami_factor"]=="1"
    _,_,V=ns.parse(datum(0))
    B,a=audit(V,check)
    assert B and not ns.heat(V)
    # Opposite sign must be rejected for the nonzero hard datum.
    assert ns.combine((-1,B))!=B
    C=ns.duhamel(B)
    assert not ns.initial(C) and ns.heat(C)==B

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--case",type=int,choices=range(5),required=True)
    parser.add_argument("--rounds",type=int,choices=(0,1,2),default=1)
    parser.add_argument("--seconds",type=int,default=300)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    start=time.monotonic()
    def check():
        if time.monotonic()-start>args.seconds:raise TimeoutError("IRS31 deadline")
    args.out.mkdir(parents=True,exist_ok=True)
    report=dict(case=args.case,datum=datum(args.case),verdict="UNKNOWN",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN",
        scope="Exact algebra on finite Fourier references, no finite-mode approximation of the residual.",
        objective="Integral from zero to infinity of squared full H1 residual; not a PDE error certificate.",
        corrections=[])
    def save():
        (args.out/"summary.json").write_text(json.dumps(report,indent=2))
    save()
    try:
        selftest(check)
        _,_,V=ns.parse(report["datum"])
        B,identity=audit(V,check)
        R=defect(V,check)
        report["baseline"]=dict(**identity,residual_terms=len(R),
            residual_initial_H1_sq=str(initial_h1_sq(R)),
            residual_integrated_H1_sq=str(inner_integral(R,R,check)))
        if not R:
            report["verdict"]="EXACT_FINITE_REFERENCE_ZERO_RESIDUAL"
        save()
        for _ in range(args.rounds):
            if not R:break
            W,new,metrics=correction_search(V,R,check)
            report["corrections"].append(metrics);save()
            if metrics["alpha"]=="0":break
            V,R=W,new
            if not R:report["verdict"]="EXACT_FINITE_REFERENCE_ZERO_RESIDUAL"
    except (TimeoutError,ns.WorkLimit) as e:
        report["limit_reached"]=str(e)
    report["elapsed_s"]=time.monotonic()-start
    save()
    print("IRS31_SUMMARY "+json.dumps(report),flush=True)

if __name__=="__main__":main()
