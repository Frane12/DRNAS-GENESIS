#!/usr/bin/env python3
"""IRS-19 research-only: free all-time rational supersolution, exact replay.
No time marching, no finite-mode approximation of the PDE. Reuses IRS-18
reference and existing analytic infinite-complement inequality; LP is only a
candidate generator. This experiment is not registered as a CORE proof route.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
import sys
import time
from copy import deepcopy

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration import ns62 as h, ns64 as mm, ns65 as a, ns61, ns_fourier as ns

def verify_margin(g,f,D,K,E,N):
    """Check all inequalities on z in [0,1] with exact rational arithmetic."""
    B,C=h.triad_constants(N)
    if min(h.bernstein(D,len(D)-1))<=0 or min(h.bernstein(E,len(E)-1))<=0:
        return None
    if min(h.bernstein(K,len(K)-1))<0:
        return None
    peak=h.positive_ratio_upper([Q(0)]+K,E,32)
    if B*peak>=1:return None
    margin=h.rational_margin(h.bernstein_power(g),h.bernstein_power(f),D,K,E,B,C)
    n=max(64,len(margin)-1)
    lower=min(h.bernstein(margin,n))
    if lower<0:return None
    return {"margin_lower":str(lower),"degree":n,"peak_upper":str(peak),
            "reserve":str(1-B*peak)}

def propose(g,f,D,check):
    """LP on free Bernstein coefficients of K/E.
    Sufficient linearization K/E <= cap implies
    z*K^2 <= z*cap*K*E. Exact replay uses the original quadratic instead.
    """
    import numpy as np
    from scipy.optimize import linprog
    gp,fp=h.bernstein_power(g),h.bernstein_power(f)
    D2=h.poly_mul(D,D)
    attempts=0
    for degree,c,r in ((3,0,1),(4,2,2),(6,8,2),(6,8,4)):
        E=h.poly_pow([Q(1+c),Q(-c)],r)
        eb=h.bernstein(E,degree)
        basis=[]
        for j in range(degree+1):
            v=[Q(0)]*(degree+1);v[j]=eb[j]
            basis.append(h.bernstein_power(v))
        rhs=[Q(0)]+h.poly_mul(fp,h.poly_mul(E,E))
        n=max(64,len(rhs)-1,2*(len(D)-1)+degree+r+2,len(gp)+degree+len(D)+r+1)
        rb=h.bernstein(rhs,n)
        linear=[h.rational_margin(gp,[Q(0)],D,k,E,Q(0),Q(0)) for k in basis]
        quad=[ [Q(0)]+h.poly_mul(h.poly_mul(k,E),D2) for k in basis]
        L=[h.bernstein(v,n) for v in linear]; H=[h.bernstein(v,n) for v in quad]
        for N in (0,1,2,4):
            B,C=h.triad_constants(N)
            for ratio in (Q(1,2),Q(9,10)):
                check();attempts+=1;cap=ratio/B
                rows=[];bounds=[]
                for i in range(n+1):
                    coeff=[cap*L[j][i]-(B+C)*cap*cap*H[j][i] for j in range(degree+1)]
                    norm=max([abs(v) for v in coeff]+[abs(rb[i]),Q(1,10**20)])
                    rows.append([-float(v/norm) for v in coeff]+[1.])
                    bounds.append(-float(rb[i]/norm))
                result=linprog([0.]*(degree+1)+[-1.],A_ub=np.asarray(rows),b_ub=np.asarray(bounds),
                               bounds=[(0.,1.)]*(degree+1)+[(None,None)],method="highs")
                if not result.success:continue
                k=h.bernstein_power([cap*eb[j]*Q(round(float(x)*10**9),10**9)
                                     for j,x in enumerate(result.x[:-1])])
                proof=verify_margin(g,f,D,k,E,N)
                if proof is not None:
                    return {"K":list(map(str,k)),"E":list(map(str,E)),"split":N,"proof":proof},attempts
    return None,attempts

def replay(task,cert):
    """Rebuild the task-bound reference, full residual and exact barrier."""
    try:
        if cert["task_sha256"]!=ns61.digest(task):return False
        _,order,w=ns.parse(task)
        if order!=3:return False
        P,D,R=a.recipe(w,cert["degree"],cert["limit"],cert["c"],cert["coeff"])
        g,f=mm.envelopes(P,R,cert["mode"],mm.ELEVATION)
        b=cert["barrier"];K=list(map(Q,b["K"]));E=list(map(Q,b["E"]))
        if not K or not E or len(K)>7 or len(E)>5:return False
        exact=verify_margin(g,f,D,K,E,b["split"])
        return exact is not None and exact==b["proof"]
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError,ns.WorkLimit):
        return False

def run(task,seconds):
    start=time.monotonic();end=start+seconds
    def check():
        if time.monotonic()>end:raise TimeoutError()
    _,_,w=ns.parse(task)
    attempts=[];best=None
    def examine(candidate):
        nonlocal best
        if best is None or candidate["bound"]<best["bound"]:best=candidate
        for mode in ("strain","signed"):
            check()
            g,f=mm.envelopes(candidate["P"],candidate["R"],mode,mm.ELEVATION,check)
            barrier,n=propose(g,f,candidate["D"],check)
            attempts.append({"mode":mode,"bound":float(candidate["bound"]),"limit":candidate["limit"],
                             "LP_candidates":n,"status":"PASS" if barrier else "NO_BARRIER"})
            if barrier:
                cert={"task_sha256":ns61.digest(task),"degree":candidate["degree"],"limit":candidate["limit"],
                      "c":candidate["c"],"coeff":candidate["coeff"],"mode":mode,"barrier":barrier}
                if not replay(task,cert):raise ArithmeticError("exact replay failed")
                bad=deepcopy(cert);bad["barrier"]["proof"]["margin_lower"]="999999"
                if replay(task,bad):raise ArithmeticError("tampered margin accepted")
                return cert
        return None
    cert=None
    try:
        for d,limit,c in ((1,0,0),(6,18,8)):
            check()
            coeff,info=h.optimized_candidate(w,d,limit,c,check)
            if coeff is None:continue
            candidate=a.record_candidate(w,d,limit,c,coeff,check)
            cert=examine(candidate)
            if cert:break
            if limit:
                candidate,info=a.refine(w,candidate,check)
                cert=examine(candidate)
                if cert:break
                ranked,_=a.rank_missing(candidate["R"],candidate["D"],candidate["coeff"],check)
                extra=ranked[:max(0,24-len(candidate["coeff"]))]
                if extra:
                    embedded=a.record_candidate(w,d,24,c,a.pad(candidate["coeff"],extra,d),check)
                    if embedded["R"]!=candidate["R"] or embedded["P"]!=candidate["P"] or embedded["D"]!=candidate["D"]:
                        raise ArithmeticError("zero embedding changed reference")
                    candidate,info=a.refine(w,embedded,check)
                    cert=examine(candidate)
                    if cert:break
    except TimeoutError:
        attempts.append({"status":"DEADLINE"})
    except ns.WorkLimit as exc:
        attempts.append({"status":"WORK_LIMIT","reason":str(exc)})
    return {"verdict":"REPLAYED_SCOPED_CERTIFICATE" if cert else "UNKNOWN",
            "best_exact_F_over_z2_upper":str(best["bound"]) if best else None,
            "elapsed_s":time.monotonic()-start,"attempts":attempts,"certificate":cert}

def selftest():
    g=f=[Q(0)];D=E=[Q(1)]
    assert verify_margin(g,f,D,[Q(1,100)],E,0) is not None
    assert verify_margin(g,f,D,[Q(-1,100)],E,0) is None
    assert verify_margin(g,f,D,[Q(100)],E,0) is None
    assert verify_margin(g,[Q(100)],D,[Q(1,100)],E,0) is None
    cert,_=propose(g,[Q(1,10000)],D,lambda:None)
    assert cert is not None
    assert verify_margin(g,[Q(1,10000)],D,list(map(Q,cert["K"])),list(map(Q,cert["E"])),cert["split"])==cert["proof"]

if __name__=="__main__":
    selftest()
    source=ROOT/"research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json"
    tasks=json.loads(source.read_text())["task"]["tasks"]
    for i,task in enumerate(tasks):
        row=run(task,150 if i==0 else 35)
        print("DRNAS_IRS_19 "+json.dumps({"index":i,**row}),flush=True)
