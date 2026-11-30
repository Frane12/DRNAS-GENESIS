#!/usr/bin/env python3
"""IRS-22: finite continuous bridge to a small Wiener-norm tail.
Research-only. Same unforced periodic normalized 3D PDE as IRS-18.
The finite reference is not a truncation of the exact solution. The proof
uses the existing IRS-18 analytic H1 error inequality, with full convolution
residual and its infinite-mode complement. No time-stepping in the verifier.
"""
from fractions import Fraction as Q
from pathlib import Path
from copy import deepcopy
from math import comb
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration import ns62 as h, ns64 as mm, ns65 as a, ns61, ns60, ns_fourier as ns

# z=exp(-t/2); x=(1-z)/(1-ZT); T=2 log(16).
ZT=Q(1,16)
Z=[Q(1),ZT-1]
DXDT=h.poly_scale(Z,Q(1,2)/(1-ZT))
Z2=h.poly_mul(Z,Z)

def compose(p):
    out=[Q(0)]
    for v in reversed(p):out=h.poly_add(h.poly_mul(out,Z),[v])
    return out

def endpoint_A(P,D):
    # Complex coefficient norm, both conjugate modes retained.
    groups={}
    for (k,r,j,p),v in P.items():
        key=(k,p);row=groups.setdefault(key,[Q(0)]*3)
        for i in range(3):row[i]+=v[i]*ZT**j
    squared={}
    for (k,p),v in groups.items():
        squared[k]=squared.get(k,Q(0))+ns.dot(v,v)
    den=h.poly_eval(D,ZT)
    if den<=0:raise ArithmeticError("endpoint denominator")
    return sum((ns60.sqrt_upper(v/ns.dot(k,k)) for k,v in squared.items()),Q(0))/den

def setup(g,f,D):
    d=compose(D);d2=h.poly_mul(d,d)
    gg=h.poly_mul(h.poly_mul(Z2,compose(h.bernstein_power(g))),d)
    ff=h.poly_mul(Z2,compose(h.bernstein_power(f)))
    return d,d2,gg,ff

def margin(terms,b,B,C):
    d,d2,gg,ff=terms
    linear=h.poly_add(b,h.poly_mul(DXDT,h.poly_derivative(b)))
    return h.poly_add(h.poly_mul(d2,h.poly_add(linear,h.poly_scale(h.poly_mul(b,b),-(B+C)))),
                      h.poly_scale(h.poly_mul(gg,b),-1),h.poly_scale(ff,-1))

def verify(terms,Au,coeff,N):
    # coeff are Bernstein coefficients in x, not values sampled at times.
    if not 2<=len(coeff)<=15 or min(coeff)<0 or coeff[0]!=0:return None
    d,d2,gg,ff=terms
    if min(h.bernstein(d,len(d)-1))<=0:return None
    B,C=h.triad_constants(N)
    if B*max(coeff)>=1:return None
    lattice,_=h.triad_constants(0)
    tail=Au+lattice*coeff[-1]
    if tail>=Q(1,3):return None
    b=h.bernstein_power(coeff);m=margin(terms,b,B,C)
    n=max(64,len(m)-1);lower=min(h.bernstein(m,n))
    if lower<0:return None
    return {"margin_lower":str(lower),"degree":n,"peak_error_upper":str(max(coeff)),
            "endpoint_H1_error_upper":str(coeff[-1]),"reference_A_upper":str(Au),
            "endpoint_A_upper":str(tail),"tail_reserve":str(Q(1,3)-tail),
            "viscosity_reserve":str(1-B*max(coeff))}

def search_barrier(terms,Au,check):
    import numpy as np
    from scipy.optimize import linprog
    d,d2,gg,ff=terms
    lattice,_=h.triad_constants(0)
    endpoint=(Q(1,3)-Au)/lattice
    if endpoint<=0:return None,0
    tries=0
    for degree in (4,6,8,10,12,14):
        basis=[]
        for j in range(1,degree+1):
            v=[Q(0)]*(degree+1);v[j]=Q(1);basis.append(h.bernstein_power(v))
        # M(b)=L(b)-(B+C)D²b²-ff. For 0<=b<=cap,
        # L(b)-(B+C)D² cap b-ff>=0 suffices. Replay checks M directly.
        lin=[h.poly_add(h.poly_mul(d2,h.poly_add(b,h.poly_mul(DXDT,h.poly_derivative(b)))),
                        h.poly_scale(h.poly_mul(gg,b),-1)) for b in basis]
        quad=[h.poly_mul(d2,b) for b in basis]
        n=max(64,len(ff)-1,max(map(len,lin))-1,len(d2)-1+2*degree)
        L=[h.bernstein(v,n) for v in lin];H=[h.bernstein(v,n) for v in quad];rhs=h.bernstein(ff,n)
        for N in (0,1,2,4,8):
            B,C=h.triad_constants(N)
            for ratio in (Q(1,8),Q(1,4),Q(3,8),Q(1,2),Q(3,4),Q(9,10)):
                check();tries+=1;cap=ratio/B
                rows=[];bb=[]
                for i in range(n+1):
                    v=[cap*L[j][i]-(B+C)*cap*cap*H[j][i] for j in range(degree)]
                    scale=max([abs(y) for y in v]+[abs(rhs[i]),Q(1,10**18)])
                    rows.append([-float(y/scale) for y in v]+[1.])
                    bb.append(-float(rhs[i]/scale))
                hi=min(Q(1),Q(99,100)*endpoint/cap)
                res=linprog([0.]*degree+[-1.],A_ub=np.asarray(rows),b_ub=np.asarray(bb),
                            bounds=[(0.,1.)]*(degree-1)+[(0.,float(hi)),(None,None)],method="highs")
                if not res.success:continue
                coeff=[Q(0)]+[cap*Q(round(float(v)*10**10),10**10) for v in res.x[:-1]]
                proof=verify(terms,Au,coeff,N)
                if proof is not None:
                    return {"coeff":list(map(str,coeff)),"split":N,"proof":proof},tries
    return None,tries

def replay(task,cert):
    try:
        if cert["task_sha256"]!=ns61.digest(task):return False
        _,order,w=ns.parse(task)
        if order!=3:return False
        P,D,R=a.recipe(w,cert["degree"],cert["limit"],cert["c"],cert["reference"])
        g,f=mm.envelopes(P,R,cert["mode"],mm.ELEVATION)
        b=cert["bridge"]
        exact=verify(setup(g,f,D),endpoint_A(P,D),list(map(Q,b["coeff"])),b["split"])
        return exact is not None and exact==b["proof"]
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError,ns.WorkLimit):return False

def run(task,seconds):
    start=time.monotonic();attempts=[];best=None
    def check():
        if time.monotonic()>start+seconds:raise TimeoutError()
    _,_,w=ns.parse(task)
    def examine(candidate):
        nonlocal best
        if best is None or candidate["bound"]<best:best=candidate["bound"]
        P,D,R=candidate["P"],candidate["D"],candidate["R"]
        Au=endpoint_A(P,D)
        for mode in ("strain","signed"):
            g,f=mm.envelopes(P,R,mode,mm.ELEVATION,check)
            bridge,tries=search_barrier(setup(g,f,D),Au,check)
            attempts.append({"mode":mode,"reference_limit":candidate["limit"],
                "F_over_z2_upper":float(candidate["bound"]),"A_reference_upper":float(Au),
                "LP_tries":tries,"status":"PASS" if bridge else "NO_BRIDGE"})
            if bridge:
                cert={"task_sha256":ns61.digest(task),"degree":candidate["degree"],
                    "limit":candidate["limit"],"c":candidate["c"],"reference":candidate["coeff"],
                    "mode":mode,"bridge":bridge}
                if not replay(task,cert):raise ArithmeticError("replay failed")
                bad=deepcopy(cert);bad["bridge"]["proof"]["margin_lower"]="99999"
                if replay(task,bad):raise ArithmeticError("tamper accepted")
                return cert
        return None
    cert=None
    try:
        for d,limit,c in ((1,0,0),(6,18,8)):
            check()
            coeff,_=h.optimized_candidate(w,d,limit,c,check)
            if coeff is None:continue
            candidate=a.record_candidate(w,d,limit,c,coeff,check)
            cert=examine(candidate)
            if cert:break
            if limit:
                candidate,_=a.refine(w,candidate,check)
                cert=examine(candidate)
                if cert:break
                for target in (24,30):
                    check()
                    ranked,_=a.rank_missing(candidate["R"],candidate["D"],candidate["coeff"],check)
                    extra=ranked[:max(0,target-len(candidate["coeff"]))]
                    if not extra:break
                    embedded=a.record_candidate(w,d,target,c,a.pad(candidate["coeff"],extra,d),check)
                    if any(embedded[key]!=candidate[key] for key in ("P","D","R","bound")):
                        raise ArithmeticError("zero embedding changed reference")
                    candidate,_=a.refine(w,embedded,check)
                    cert=examine(candidate)
                    if cert:break
                if cert:break
    except TimeoutError:attempts.append({"status":"DEADLINE"})
    except ns.WorkLimit as exc:attempts.append({"status":"WORK_LIMIT","reason":str(exc)})
    return {"verdict":"REPLAYED_RESEARCH_BRIDGE" if cert else "UNKNOWN",
            "best_F_over_z2_upper":str(best) if best is not None else None,
            "elapsed_s":time.monotonic()-start,"attempts":attempts,"certificate":cert}

def selftest():
    terms=setup([Q(0)],[Q(0)],[Q(1)])
    assert verify(terms,Q(0),[Q(0),Q(1,100)],0) is not None
    assert verify(terms,Q(1),[Q(0),Q(1,100)],0) is None
    assert verify(terms,Q(0),[Q(1,100),Q(1,100)],0) is None
    assert verify(terms,Q(0),[Q(0),Q(1)],0) is None
    bad=setup([Q(0)],[Q(100)],[Q(1)])
    assert verify(bad,Q(0),[Q(0),Q(1,100)],0) is None
    bridge,_=search_barrier(setup([Q(0)],[Q(1,10000)],[Q(1)]),Q(0),lambda:None)
    assert bridge is not None

if __name__=="__main__":
    selftest()
    tasks=json.loads((ROOT/"research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json").read_text())["task"]["tasks"]
    for i,task in enumerate(tasks):
        print("DRNAS_IRS_22 "+json.dumps({"index":i,**run(task,1800 if i==0 else 60)}),flush=True)
