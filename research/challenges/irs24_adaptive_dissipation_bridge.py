#!/usr/bin/env python3
"""IRS-24: exact piecewise H1 barrier with adaptive dissipation reserve.

The IRS-20 archived reference and its full residual are unchanged.
IRS-22 comparison: b_t+b >= G b + F + (B+C)b^2, B b<1.
Local rational Bernstein ratio bounds enclose G,F on closed intervals.
A continuous piecewise affine b uses an independently chosen Fourier split
and error cap on each segment. Rational replay checks every segment and the
strict Wiener endpoint gate; no measured oscillator coefficient is assumed.
Research only; a failed search is UNKNOWN, not a blow-up result.
"""
import argparse, hashlib, json, sys, time
from functools import lru_cache
from fractions import Fraction as Q
from pathlib import Path
from copy import deepcopy

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration import ns66 as temporal, ns64 as mm, ns62 as h, ns61, ns_fourier as ns

ZT=Q(1,16)
SPLITS=(0,1,2,4,8)
GRIDS=(16,32,64,128,256,512)
SCALE=10**12

@lru_cache(None)
def constants(N):
    return h.triad_constants(N)

def split(coeff,t):
    """de Casteljau: both subintervals, exactly in Bernstein form."""
    a=list(coeff);left=[a[0]];right=[a[-1]]
    while len(a)>1:
        a=[(1-t)*u+t*v for u,v in zip(a,a[1:])]
        left.append(a[0]);right.append(a[-1])
    return left,right[::-1]

def partition(coeff,n,check):
    assert n in GRIDS or n==1
    _,b=split(coeff,ZT)
    rows=[b]
    while len(rows)<n:
        check()
        rows=[child for row in rows for child in split(row,Q(1,2))]
    return rows[::-1]  # z decreasing as time increases

def ratio_polys(g,f,D):
    # G <= z²*g(z)/D(z), F <= z²*f(z)/D(z)².
    gp=[Q(0),Q(0)]+h.bernstein_power(g)
    fp=[Q(0),Q(0)]+h.bernstein_power(f)
    D2=h.poly_mul(D,D)
    def pair(p,d):
        k=max(len(p),len(d))-1
        return h.bernstein(p,k),h.bernstein(d,k)
    return pair(gp,D),pair(fp,D2)

def interval_bounds(polys,n,check=lambda:None):
    def pairs(num,den):
        a,b=partition(num,n,check),partition(den,n,check)
        out=[]
        for u,v in zip(a,b):
            check()
            if min(v)<=0:raise ArithmeticError("nonpositive local denominator")
            out.append(max(Q(0),max(x/y for x,y in zip(u,v))))
        return out
    return list(zip(pairs(*polys[0]),pairs(*polys[1])))

def rates(i,n):
    # local s in [0,1], x=(1-z)/(1-ZT)=(i+s)/n.
    a=1-(1-ZT)*Q(i,n)
    b=1-(1-ZT)*Q(i+1,n)
    return a*n/(2*(1-ZT)),b*n/(2*(1-ZT))

def segment_margin(b0,b1,G,F,i,n,N):
    B,C=constants(N)
    q=B+C
    v0,v1=rates(i,n)
    d=b1-b0
    # Degree-2 Bernstein coefficients of exact margin with local G,F upper bounds.
    return min(v0*d+(1-G)*b0-q*b0*b0-F,
               (v0+v1)*d/2+(1-G)*(b0+b1)/2-q*b0*b1-F,
               v1*d+(1-G)*b1-q*b1*b1-F)

def round_up(x):
    return Q(-((-x.numerator*SCALE)//x.denominator),SCALE)

def choose(b0,G,F,i,n):
    # Untrusted proposer: local state-aware caps and frequency splits.
    v0,v1=rates(i,n);best=None
    for N in SPLITS:
        B,C=constants(N)
        if B*b0>=1:continue
        reserve_cap=Q(999,1000)/B
        seed=max(b0,F/v1,Q(1,SCALE))
        caps={min(reserve_cap,seed*m) for m in (Q(1),Q(5,4),Q(3,2),Q(2),Q(3),Q(5),Q(10))}
        caps.update(Q(k,20)/B for k in (1,2,4,6,8,10,12,14,16,18,19))
        for cap in sorted(caps):
            if cap<b0 or B*cap>=1:continue
            alpha=1-G-(B+C)*cap
            if v1+alpha<=0:continue
            b1=round_up(max(Q(0),b0+(F-alpha*b0)/v0,(F+v1*b0)/(v1+alpha)))
            if b1>cap or B*max(b0,b1)>=1:continue
            m=segment_margin(b0,b1,G,F,i,n,N)
            if m<0:continue
            key=(b1,-m,N)
            if best is None or key<best[0]:best=(key,b1,N)
    return None if best is None else best[1:]

def verify(polys,Au,values,splits,check=lambda:None):
    # No proposer, no samples, no floating point.
    n=len(splits)
    if n not in GRIDS or len(values)!=n+1:return None
    if values[0]!=0 or min(values)<0 or any(type(N) is not int or N not in SPLITS for N in splits):return None
    bounds=interval_bounds(polys,n,check)
    minimum=None;reserve=None
    for i,((G,F),N) in enumerate(zip(bounds,splits)):
        check()
        a,b=values[i:i+2]
        B,_=constants(N)
        r=1-B*max(a,b)
        m=segment_margin(a,b,G,F,i,n,N)
        if r<=0 or m<0:return None
        minimum=m if minimum is None else min(minimum,m)
        reserve=r if reserve is None else min(reserve,r)
    lattice,_=constants(0)
    tail=Au+lattice*values[-1]
    if tail>=Q(1,3):return None
    return dict(segments=n,margin_lower=str(minimum),viscosity_reserve=str(reserve),
                peak_error_upper=str(max(values)),endpoint_H1_error_upper=str(values[-1]),
                reference_A_upper=str(Au),endpoint_A_upper=str(tail),tail_reserve=str(Q(1,3)-tail))

def search(polys,Au,n,check):
    bounds=interval_bounds(polys,n,check)
    values=[Q(0)];splits=[]
    for i,(G,F) in enumerate(bounds):
        check()
        step=choose(values[-1],G,F,i,n)
        if step is None:
            return None,dict(segments=n,status="NO_LOCAL_STEP",completed=i,first_failed_x=str(Q(i,n)),
                             local_G_upper=str(G),local_F_upper=str(F),peak_error_upper=str(max(values)))
        b,N=step;values.append(b);splits.append(N)
    proof=verify(polys,Au,values,splits,check)
    if proof is None:
        return None,dict(segments=n,status="ENDPOINT_OR_REPLAY_REJECTED",completed=n,
                         peak_error_upper=str(max(values)),endpoint_H1_error_upper=str(values[-1]))
    cert=dict(values=list(map(str,values)),splits=splits,proof=proof)
    return cert,dict(segments=n,status="PASS",completed=n,proof=proof)

def selftest():
    p=ratio_polys([Q(0)],[Q(1,10000)],[Q(1)])
    c,r=search(p,Q(0),16,lambda:None)
    assert c is not None,r
    v=list(map(Q,c["values"]))
    assert verify(p,Q(0),v,c["splits"])==c["proof"]
    assert verify(p,Q(1),v,c["splits"]) is None
    bad=v.copy();bad[0]=Q(1,100)
    assert verify(p,Q(0),bad,c["splits"]) is None
    assert segment_margin(Q(0),Q(0),Q(0),Q(1),0,16,0)<0
    assert split([Q(1),Q(3)],Q(1,2))==([Q(1),Q(2)],[Q(2),Q(3)])
    # Positive denominators are required, not sampled.
    try:
        interval_bounds(ratio_polys([Q(0)],[Q(0)],[Q(-1)]),16)
    except ArithmeticError:pass
    else:raise AssertionError("bad denominator accepted")

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int,choices=(0,1,2),required=True)
    p.add_argument("--policy",choices=("free","jet"),required=True)
    p.add_argument("--artifact",type=Path,required=True)
    p.add_argument("--bridge-source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=int,default=1200)
    args=p.parse_args()
    sys.path.insert(0,str(args.bridge_source.resolve()/"research/challenges"))
    import irs22_continuous_bridge as bridge
    selftest()
    start=time.monotonic()
    def check():
        if time.monotonic()-start>args.seconds:raise TimeoutError("IRS24 deadline")
    args.out.mkdir(parents=True,exist_ok=True)
    raw=args.artifact.read_bytes();data=json.loads(raw)
    tasks=json.loads((ROOT/"research/challenges/DRNAS_IRS_19_TEMPORAL.json").read_text())["task"]["tasks"]
    task=tasks[args.case]
    assert data["case"]==args.case and data["policy"]==args.policy
    assert data["exact_residual_replay"] is True
    assert data["verdict"] in ("UNKNOWN","REPLAYED_SCOPED_CERTIFICATE")
    _,order,w=ns.parse(task);assert order==3
    x=data["best_candidate"]
    d,n,c,coeff=(x[k] for k in ("degree","limit","c","coeff"))
    report=dict(case=args.case,policy=args.policy,degree=d,limit=n,c=c,
                artifact_sha256=hashlib.sha256(raw).hexdigest(),task_sha256=ns61.digest(task),
                attempts=[],verdict="UNKNOWN",registered_nhc_certificate=False,universal_regularity="UNKNOWN",
                scope="Same unforced periodic initial datum and full PDE residual; research bridge only.")
    def save():
        (args.out/"summary.json").write_text(json.dumps(report,indent=2))
    save()
    try:
        candidate=temporal.record(w,d,n,c,coeff,check)
        assert candidate["bound"]==Q(data["best_exact_upper"]),"archived bound mismatch"
        P,D,R=(candidate[k] for k in ("P","D","R"))
        Au=bridge.endpoint_A(P,D)
        report.update(exact_F_over_z2_upper=str(candidate["bound"]),reference_A_upper=str(Au),
                      endpoint_H1_allowance_strict=str((Q(1,3)-Au)/constants(0)[0]))
        save()
        print("IRS24_REFERENCE "+json.dumps(report),flush=True)
        for mode in ("strain","signed"):
            g,f=mm.envelopes(P,R,mode,mm.ELEVATION,check)
            polys=ratio_polys(g,f,D)
            for grid in GRIDS:
                cert,row=search(polys,Au,grid,check)
                row["mode"]=mode
                report["attempts"].append(row)
                print("IRS24_BARRIER "+json.dumps(row),flush=True);save()
                if cert:
                    # Rebuild from datum and recipe, not from search internals.
                    p0,d0,r0=temporal.recipe(w,d,n,c,coeff)
                    g0,f0=mm.envelopes(p0,r0,mode,mm.ELEVATION,check)
                    pp=ratio_polys(g0,f0,d0)
                    au0=bridge.endpoint_A(p0,d0)
                    assert au0==Au
                    values=list(map(Q,cert["values"]))
                    assert verify(pp,au0,values,cert["splits"],check)==cert["proof"]
                    bad=deepcopy(cert);bad["values"][0]="1/100"
                    assert verify(pp,au0,list(map(Q,bad["values"])),bad["splits"],check) is None
                    report["certificate"]=dict(task_sha256=ns61.digest(task),degree=d,limit=n,c=c,
                                               reference=coeff,mode=mode,bridge=cert)
                    report["verdict"]="REPLAYED_RESEARCH_BRIDGE"
                    break
            if report["verdict"]!="UNKNOWN":break
    except (TimeoutError,ns.WorkLimit) as exc:
        report["attempts"].append(dict(status="LIMIT",reason=str(exc)))
    report["elapsed_s"]=time.monotonic()-start
    save()
    print("IRS24_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="certificate"}),flush=True)

if __name__=="__main__":
    main()
