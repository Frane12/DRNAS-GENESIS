#!/usr/bin/env python3
"""HANDOFF46: exact initial overlap, non-resetting forward ledger, late budget."""
import argparse, json, math
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import ns_clock_certificate43 as cert
import ns_residual44 as residual
import ns_stability45 as stability
from ns_clock_exposure41 import pi_bounds
NU=cert.NU
DEN=2**80
R=12
L=Q(16)
MODES=((0,(0,1,0),"sin",Q(-1)),(0,(1,0,-1),"cos",Q(1,4)),
       (1,(1,1,0),"cos",Q(-1)),(1,(0,1,1),"sin",Q(1,5)),
       (2,(1,0,0),"sin",Q(-1)),(2,(1,0,1),"cos",Q(3,10)))
SCOPE="HANDOFF46_CONDITIONAL_CHAIN_WITH_NONZERO_INITIAL_ERROR"
def req(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,d):p.write_text(json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+"\n")
def floorq(x):return Q((x*DEN).numerator//(x*DEN).denominator,DEN)
def ceilq(x):return -floorq(-x)
def exp_bounds(x):
    req(x>=0,"exponent magnitude")
    n=0
    while x>1:x/=2;n+=1
    s=sum(((-x)**i/math.factorial(i) for i in range(25)),Q(0))
    lo=max(Q(0),floorq(s-x**25/math.factorial(25)))
    hi=min(Q(1),ceilq(s))
    for _ in range(n):
        lo=floorq(lo*lo);hi=min(Q(1),ceilq(hi*hi))
    return lo,hi
def ftable(radius):
    ql=2*cert.PI_LO/L;qh=2*cert.PI_HI/L
    table={};maxwidth=0
    for k in (-1,0,1):
        a=[]
        for m in range(-radius,radius+1):
            x,y=sorted((ql*m+k,qh*m+k))
            zlo=Q(0) if x<=0<=y else min(x*x,y*y)
            zhi=max(x*x,y*y)
            lo=exp_bounds(cert.SIG**2*zhi/2)[0]
            hi=exp_bounds(cert.SIG**2*zlo/2)[1]
            req(0<=lo<=hi<=1,"Gaussian transform enclosure")
            a.append(int(lo*DEN));maxwidth=max(maxwidth,int((hi-lo)*DEN))
        table[k]=np.array(a,dtype=object)
    return table,Q(maxwidth,DEN)
def gauss_factor():
    lo=2*cert.PI_LO;hi=2*cert.PI_HI
    return lo*max(Q(0),cert.sqrt_up(lo,DEN)-Q(1,DEN))*cert.SIG**3,hi*cert.sqrt_up(hi,DEN)*cert.SIG**3
def tail_bound():
    a=L/2
    # union of the six half-spaces; 1D Gaussian tail <= sigma^2/a exp(-a^2/(2 sigma^2)).
    return 6*cert.SIG**2/a*exp_bounds(a*a/(2*cert.SIG**2))[1]*2*cert.PI_HI*cert.SIG**2
def initial_candidate(path,gauge):
    # Candidate selection only: float periodization, then exact dyadic definition.
    m=np.array(np.meshgrid(*([np.arange(-R,R+1,dtype=float)]*3),indexing="ij"))
    q=2*np.pi/float(L);sigma=float(cert.SIG)
    A=np.zeros((3,2*R+1,2*R+1,2*R+1),complex)
    factor=(2*np.pi)**1.5*sigma**3/float(L)**3
    for i,k,kind,c in MODES:
        for s in (-1,1):
            v=float(c)/2 if kind=="cos" else s*float(c)/(2j)
            A[i]+=factor*v*np.exp(-sigma**2/2*np.sum((q*m-s*np.array(k)[:,None,None,None])**2,axis=0))
    A*=cert.AMP*q
    if gauge=="coulomb":
        m2=np.sum(m*m,axis=0)
        A=A-m*np.divide(np.sum(m*A,axis=0),m2,out=np.zeros_like(m2,dtype=complex),where=m2>0)
        A[:,R,R,R]=0
    else:req(gauge=="gaussian","candidate gauge")
    A=(A+np.conj(A[:,::-1,::-1,::-1]))/2
    req(np.max(np.abs(A))*cert.SCALE<2**60,"dyadic range")
    ar=np.rint(A.real*cert.SCALE).astype(np.int64)
    ai=np.rint(A.imag*cert.SCALE).astype(np.int64)
    req(cert.symmetric(ar,ai),"candidate reality")
    np.savez_compressed(path,ar=ar,ai=ai,r=R,p=4,q=3,scale=cert.SCALE,L=float(L),t=0.,
                        source_sha256="ANALYTIC_PROFILE_CANDIDATE_"+gauge)
def overlap(ar,ai,d):
    # Exact inner products on R3 with the true non-periodic u0.
    # Integrate derivatives by parts onto compact U; use full-space Gaussian
    # Fourier transform of its periodic polynomial and subtract a tail bound.
    n=ar.shape[1];r=(n-1)//2
    cr,ci=cert.curl(ar,ai,r)
    m2=sum(x*x for x in cert.mesh(r))
    table,err=ftable(r);glo,ghi=gauss_factor()
    qlo,qhi=2*cert.PI_LO/L,2*cert.PI_HI/L
    tail=tail_bound();ans=[]
    for j in (0,1):
        w=m2**j;value=0;absolute=0
        for i,k,kind,c in MODES:
            for s in (-1,1):
                # Re(v_k C_m), common denominator 40. sin coefficients
                # are -i*s*c/2, so the real product uses +s*c/2*Im(C_m).
                a=cert.scale_exact(cr[i] if kind=="cos" else ci[i],
                                   int(40*c/2*(1 if kind=="cos" else s)))*w
                kx,ky,kz=(s*v for v in k)
                g=table[kx][:,None,None]*table[ky][None,:,None]*table[kz][None,None,:]
                value+=int(np.sum(a*g));absolute+=int(np.sum(np.abs(a)))
        T=Q(value,40*d*DEN**3)
        E=3*err*Q(absolute,40*d)
        # interval multiplication also covers signed T.
        faclo=cert.AMP*glo*qlo**(2*j+1);fachi=cert.AMP*ghi*qhi**(2*j+1)
        lo=min(faclo*(T-E),faclo*(T+E),fachi*(T-E),fachi*(T+E))
        hi=max(faclo*(T-E),faclo*(T+E),fachi*(T-E),fachi*(T+E))
        loss=cert.AMP*Q(15,4)*tail*qhi**(2*j+1)*Q(int(np.sum((np.abs(cr)+np.abs(ci))*w)),d)
        ans.append((lo-loss,hi+loss))
    return ans
def initial_error(path):
    a,ar,ai,d=residual.load_candidate(path,R)
    req(a["t"]==0 and a["L"]==L,"initial reference")
    ip=overlap(ar,ai,d);init=cert.initial_bounds()
    norms=[L**3*a["s0"],L**3*(2*cert.PI_HI/L)**2*a["s1"]]
    e0=init["u"]**2+norms[0]-2*ip[0][0]
    e1=init["w"]**2+norms[1]-2*ip[1][0]
    req(e0>=0 and e1>=0,"initial squared error enclosure")
    return dict(scope="WHOLE_SPACE_INITIAL_ERROR_UPPER",source=cert.sha(path),
                l2_error_squared_upper=str(ceilq(e0)),curl_error_squared_upper=str(ceilq(e1)),
                l2_error_upper=float(cert.sqrt_up(e0)),curl_error_upper=float(cert.sqrt_up(e1)),
                cross_L2_lower=float(ip[0][0]),cross_curl_lower=float(ip[1][0]),
                candidate_gate_approx=float(a["gate"]))
def comparison(A,B,C,y0,Y=None,parts=16):
    # Rigorous lower/upper integral of 1/f from y0 to Y. For infinity,
    # use a finite terminal cut plus analytic upper tail 1/(2C Y^2).
    req(A>=0 and B>0 and C>0 and y0>=0,"comparison coefficients")
    inf=Y is None;Y=Q(2**16) if inf else Q(Y)
    if Y<=y0:
        req(not inf,"initial outside comparison domain")
        return Q(0),Q(0)
    cuts=[y0]+[Q(2)**i for i in range(-24,17) if y0<Q(2)**i<Y]+[Y]
    lo=hi=Q(0)
    def f(x):return A*x+B+C*x**3
    for l,r in zip(cuts,cuts[1:]):
        h=(r-l)/parts
        for i in range(parts):
            lo+=floorq(h/f(l+(i+1)*h));hi+=ceilq(h/f(l+i*h))
    if inf:hi+=ceilq(1/(2*C*Y*Y))
    return lo,hi
def rates(bounds,R,k):
    for eta in map(Q,(1,4,16,64,256,1024)):
        for route in ("hessian","1/4","1","4"):
            yield eta,route,stability.rates(bounds["mu"],bounds["G"],bounds["H"],R,k,eta,route)
def bounds_for_pair(p0,p1,g):
    a,ar,ai,d=residual.load_candidate(p0,R)
    b,br,bi,e=residual.load_candidate(p1,R)
    req(d==e and b["t"]-a["t"]==Q(1,10),"consecutive references")
    x=stability.field_bounds(ar,ai,d,L,g);y=stability.field_bounds(br,bi,e,L,g)
    return {k:max(x[k],y[k]) for k in ("mu","G","H")},a,b
def receipt_bounds(p0,p1,resfile,stabfile):
    r=json.loads(resfile.read_text());s=json.loads(stabfile.read_text())
    hashes=[cert.sha(p0),cert.sha(p1)]
    req(r["scope"]==residual.SCOPE and r["sources"]==hashes and r["r"]==R,"residual source")
    req(s["scope"]==stability.SCOPE and s["source_hashes"]==hashes+[cert.sha(resfile)],"stability source")
    req(r["t0"]==s["t0"] and r["t1"]==s["t1"] and Q(r["t1"])-Q(r["t0"])==Q(1,10),"receipt interval")
    return {k:max(Q(x[k]) for x in s["endpoint_bounds"]) for k in ("mu","G","H")},Q(r["exact_chosen_R"])
def try_step(bounds,Rval,k,y0,h):
    best=None;maxlife=Q(0);zero_life=Q(0);attempts=0
    for eta,route,(A,B,C) in rates(bounds,Rval,k):
        _,upper=comparison(A,B,C,Q(0))
        zero_life=max(zero_life,upper)
        if upper<=h:continue
        if y0>=2**16:continue
        _,life=comparison(A,B,C,y0)
        maxlife=max(maxlife,life)
        if life<=h:continue
        attempts+=1
        Y=max(Q(1,64),2*y0)
        while Y<=2**16:
            lo,_=comparison(A,B,C,y0,Y)
            if lo>h:
                l=y0;r=Y
                for _ in range(12):
                    mid=(l+r)/2
                    if comparison(A,B,C,y0,mid)[0]>h:r=mid
                    else:l=mid
                Y=ceilq(r);proof=comparison(A,B,C,y0,Y)[0]
                req(proof>h and Y>=y0,"accepted propagation")
                row=dict(y_upper=str(Y),time_lower=str(proof),eta=str(eta),route=route,A=str(A),B=str(B),C=str(C))
                if best is None or Y<Q(best["y_upper"]):best=row
                break
            Y*=2
    return dict(accepted=best is not None,success=best,initial_y_upper=str(y0),
                zero_start_max_comparison_lifetime_upper=float(zero_life),
                zero_start_all_tested_comparisons_too_short=zero_life<h,
                eligible_nonzero_start_parameter_sets=attempts)
def forward(args):
    out=args.out;out.mkdir(parents=True,exist_ok=False)
    candidates=[]
    for gauge in ("gaussian","coulomb"):
        p=out/("initial_"+gauge+".npz");initial_candidate(p,gauge)
        a=initial_error(p);a["gauge"]=gauge;candidates.append((p,a))
        print("NS_HANDOFF46_INITIAL",json.dumps(a),flush=True)
    p0,initial=min(candidates,key=lambda x:Q(x[1]["l2_error_squared_upper"])+Q(x[1]["curl_error_squared_upper"]))
    p1,p2=args.trajectory/"potential_000.npz",args.trajectory/"potential_001.npz"
    # Same representation and exact t=0 candidate; now the first slab can
    # use the same signed Fourier residual machinery as later slabs.
    first=out/"first_residual";first.mkdir()
    residual.audit_slab(p0,p1,R,first)
    rec=json.loads((first/"summary.json").read_text())
    req(rec["sources"]==[cert.sha(p0),cert.sha(p1)] and rec["t0"]=="0" and rec["t1"]=="1/10","first receipt")
    b0,_,_=bounds_for_pair(p0,p1,args.grid)
    R0=Q(rec["exact_chosen_R"])
    b1,R1=receipt_bounds(p1,p2,args.residual,args.stability)
    inputs=[(b0,R0),(b1,R1)]
    ledger=[]
    for k in (1,2,4,8,16):
        y=Q(k*k)*Q(initial["l2_error_squared_upper"])+Q(initial["curl_error_squared_upper"])
        reached=Q(0);records=[]
        for i,(b,r) in enumerate(inputs):
            row=dict(t0=str(Q(i,10)),t1=str(Q(i+1,10)))
            if reached!=Q(i,10):
                row.update(status="BLOCKED_BY_PREVIOUS_SLAB");records.append(row);continue
            trial=try_step(b,r,k,y,Q(1,10));row.update(trial)
            if trial["accepted"]:
                y=Q(trial["success"]["y_upper"]);reached=Q(i+1,10);row["status"]="CONDITIONAL_BOUND"
            else:row["status"]="UNKNOWN_COMPARISON_INSUFFICIENT"
            records.append(row)
        ledger.append(dict(k=k,initial_y_upper=str(Q(k*k)*Q(initial["l2_error_squared_upper"])+Q(initial["curl_error_squared_upper"])),
                           reached=str(reached),rows=records))
    result=dict(scope=SCOPE,initial_candidates=[a for _,a in candidates],selected_gauge=initial["gauge"],
        first_R=float(R0),first_bounds={k:str(v) for k,v in b0.items()},chains=ledger,
        max_reached=str(max(Q(a["reached"]) for a in ledger)),further_slabs_after_02="NOT_AUDITED_IN_THIS_PILOT",
        actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",result);print("NS_HANDOFF46_FORWARD",json.dumps(result),flush=True)
def backward(args):
    out=args.out;out.mkdir(parents=True,exist_ok=False)
    a,b=args.trajectory/"potential_028.npz",args.trajectory/"potential_029.npz"
    bounds,Rval=receipt_bounds(a,b,args.residual,args.stability)
    endpoint,*_=residual.load_candidate(b,R)
    best=[]
    for k in (1,2,4,8,16):
        cap=stability.endpoint_cap(endpoint,k);winner=None
        if cap is None:continue
        for eta,route,(A,B,C) in rates(bounds,Rval,k):
            if comparison(A,B,C,Q(0),cap)[0]<=Q(1,10):continue
            l=Q(0);r=cap
            for _ in range(16):
                mid=(l+r)/2
                if comparison(A,B,C,mid,cap)[0]>Q(1,10):l=mid
                else:r=mid
            if l==0:continue
            time=comparison(A,B,C,l,cap)[0]
            req(time>Q(1,10),"nonzero admissible budget")
            row=dict(k=k,y_start_max_verified=str(l),sqrt_y_start_approx=math.sqrt(float(l)),
                     l2_error_allowance_if_curl_zero_approx=math.sqrt(float(l))/k,
                     cap=str(cap),time_lower=str(time),eta=str(eta),route=route)
            if winner is None or l>Q(winner["y_start_max_verified"]):winner=row
        if winner:best.append(winner)
    result=dict(scope="LATE_CONDITIONAL_ADMISSIBLE_NONZERO_ERROR_BUDGET",t0="29/10",t1="3",budgets=best,
                actual_start_error="UNKNOWN",actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN")
    dump(out/"summary.json",result);print("NS_HANDOFF46_BACKWARD",json.dumps(result),flush=True)
def selftest():
    cert.verify_pi()
    for x in map(Q,(0,1,10,100)):
        l,h=exp_bounds(x);req(0<=l<=h<=1,"exp enclosure")
        if x==0:req(l==h==1,"exp zero")
    a,b=comparison(Q(0),Q(1),Q(1),Q(0),Q(1))
    req(Q(1,2)<=a<=b<=1,"integral bounds")
    _,life=comparison(Q(0),Q(1),Q(1),Q(0))
    req(life>Q(1,2),"infinite upper")
    ar=np.zeros((3,3,3,3),dtype=object);ai=ar.copy()
    req(overlap(ar,ai,1)==[(Q(0),Q(0)),(Q(0),Q(0))],"zero overlap control")
    print("NS_HANDOFF46_SELFTEST",json.dumps(dict(status="PASS",zero_overlap=True,comparison=True)),flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--trajectory",type=Path,required=True)
    p.add_argument("--residual",type=Path,required=True);p.add_argument("--stability",type=Path,required=True)
    p.add_argument("--mode",choices=("forward","backward"),required=True);p.add_argument("--grid",type=int,default=32)
    a=p.parse_args();selftest()
    (forward if a.mode=="forward" else backward)(a)
if __name__=="__main__":main()
