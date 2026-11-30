#!/usr/bin/env python3
"""Rational local heat-integral correction for the IRS-30 Taylor certificate.

R = Delta P + B(P,P) - d_t P. The correction solves the local heat equation
(d_t-Delta) C=R formally in s, where dt/ds=2*delta/(1-delta*s).
Finite degree/support are deliberate approximation choices; the full defect
of the corrected reference is subsequently recomputed and certified by IRS-30.
No inference from the residual score to actual PDE error is made here.
"""
from collections import defaultdict
from fractions import Fraction as Q
import irs29_taylor_harmonic_bridge as local
from integration import ns62 as h, ns60, ns_fourier as ns

def linear(P,delta,check):
    dt=h.field_poly_mul(h.field_z_derivative(P),[1/(2*delta),Q(-1,2)],check)
    return ns.combine((1,local.lap(P)),(-1,dt))

def order_part(A,m):
    return {(k,0,0,p):v for (k,r,j,p),v in A.items() if j==m and r==0}

def correction(P,R,degree,delta,extra,check):
    """Truncated heat-integral Taylor recurrence, preserving real solenoidal pairs."""
    coeff=[{}]
    omissions=[]
    for m in range(degree):
        check()
        full=ns.combine((delta*Q(m,m+1),coeff[m]),
            (2*delta/(m+1),local.lap(coeff[m])),(2*delta/(m+1),order_part(R,m)))
        # Retain existing reference support, and add at most extra new pairs
        # at each order. Full residual is NOT restricted to these pairs.
        support={k for k,r,j,p in P if j==m+1}
        outside=sorted(((ns.dot(k,k)*ns.dot(v,v),k)
            for (k,r,j,p),v in full.items() if k>ns.ZERO and k not in support),
            key=lambda row:(-row[0],row[1]))
        for _,k in outside[:extra]:
            support.add(k);support.add(tuple(-x for x in k))
        chosen={key:v for key,v in full.items() if key[0] in support}
        omitted={key:v for key,v in full.items() if key not in chosen}
        assert all(ns.dot(k,v)==0 and p==1 and
            chosen.get((tuple(-x for x in k),r,j,p))==tuple(-x for x in v)
            for (k,r,j,p),v in chosen.items())
        omissions.append(dict(order=m+1,full=len(full),kept=len(chosen),
            omitted_H1_upper=str(h.renewal_h1(ns.initial(omitted)))))
        coeff.append(chosen)
    C={(k,r,m,p):v for m,A in enumerate(coeff) for (k,r,j,p),v in A.items()}
    assert not ns.initial(C)
    return C,omissions

def groups(A):
    result=defaultdict(list)
    for (k,r,j,p),v in A.items():
        assert r==0
        result[k,p].append((j,v))
    return result

def gram_entry(A,B,check):
    """Integral on s in [0,1] of homogeneous H1 inner product."""
    result=Q(0)
    for (k,p),a in A.items():
        check()
        k2=ns.dot(k,k)
        for j,u in a:
            for l,v in B.get((k,p),()):
                result+=k2*ns.dot(u,v)*Q(1,j+l+1)
    return result

def symmetric_nonlinear(A,B,check):
    return ns.combine((1,ns60.nonlinear(A,B,check)),(1,ns60.nonlinear(B,A,check)))

def build_reference(w,degree,limit,delta,policy,extra,check):
    P,metrics=local.taylor(w,degree,limit,delta,check)
    report=dict(taylor_orders=metrics,policy=policy)
    if policy=="baseline":return P,report
    R=local.defect(P,delta,check)
    if not R:return P,dict(**report,correction="zero residual")
    C,omissions=correction(P,R,degree,delta,extra,check)
    # The IRS-30 full convolution budget remains in force. If necessary
    # deterministically fall back to no new support, never truncate R.
    if len(P.keys()|C.keys())**2>ns60.PAIR_LIMIT:
        C,omissions=correction(P,R,degree,delta,0,check)
    if not C:return P,dict(**report,correction="empty direction")
    if policy=="scalar":
        A,C2=C,{}
    else:
        A={key:v for key,v in C.items() if ns.dot(key[0],key[0])<=16}
        C2={key:v for key,v in C.items() if key not in A}
    fields=[R,
        ns.combine((1,linear(A,delta,check)),(1,symmetric_nonlinear(P,A,check))),
        ns.combine((1,linear(C2,delta,check)),(1,symmetric_nonlinear(P,C2,check))),
        ns60.nonlinear(A,A,check),symmetric_nonlinear(A,C2,check),
        ns60.nonlinear(C2,C2,check)]
    gg=[groups(F) for F in fields]
    G=[[Q(0)]*6 for _ in range(6)]
    for i in range(6):
        for j in range(i,6):
            G[i][j]=G[j][i]=gram_entry(gg[i],gg[j],check)
    def score(a,b):
        x=(Q(1),a,b,a*a,a*b,b*b)
        return sum((G[i][j]*x[i]*x[j] for i in range(6) for j in range(6)),Q(0))
    grid=tuple(map(Q,("-1/2","-1/4","0","1/8","1/4","1/2","3/4","1","5/4","3/2","2")))
    candidates={(a,b) for a in grid for b in (grid if C2 else (Q(0),))}
    def rank(ab):
        a,b=ab;return score(a,b),abs(a)+abs(b),a,b
    best=min(candidates,key=rank)
    for j in range(4,11):
        check()
        d=Q(1,2**j);a,b=best
        candidates.update((a+i*d,b+k*d) for i in range(-2,3)
            for k in (range(-2,3) if C2 else (0,)))
        best=min(candidates,key=rank)
    a,b=best;old,new=G[0][0],score(a,b)
    assert 0<=new<=old
    W=ns.combine((1,P),(a,A),(b,C2))
    assert ns.initial(W)==ns.initial(P)
    assert all(ns.dot(k,v)==0 for (k,r,j,p),v in W.items())
    actual=local.defect(W,delta,check)
    predicted=ns.combine(*zip((Q(1),a,b,a*a,a*b,b*b),fields))
    assert actual==predicted
    grp=groups(actual)
    assert gram_entry(grp,grp,check)==new
    report.update(correction="replayed full residual",alpha_low=str(a),alpha_high=str(b),
        candidates=len(candidates),baseline_integrated_H1_sq=str(old),
        corrected_integrated_H1_sq=str(new),ratio=str(new/old) if old else None,
        correction_terms=len(C),reference_terms=len(W),residual_terms=len(actual),
        initial_residual_H1_upper=str(h.renewal_h1(local.evaluate(actual,Q(0)))),
        support_omissions=omissions)
    return W,report

def selftest():
    local.selftest()
    w={((1,0,0),1,0,1):(Q(0),Q(1),Q(0)),
       ((-1,0,0),1,0,1):(Q(0),Q(-1),Q(0))}
    d=Q(1,16)
    P,m=build_reference(w,4,8,d,"bands",4,lambda:None)
    assert not local.defect(P,d,lambda:None)
    # Explicit nonzero defect with missing heat Taylor coefficient.
    bad={key:v for key,v in P.items() if key[2]!=2}
    R=local.defect(bad,d,lambda:None)
    C,_=correction(bad,R,4,d,4,lambda:None)
    assert C and not ns.initial(C)
    repaired=ns.combine((1,bad),(1,C))
    assert repaired==P and not local.defect(repaired,d,lambda:None)
