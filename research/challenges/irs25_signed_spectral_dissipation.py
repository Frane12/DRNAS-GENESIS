#!/usr/bin/env python3
"""IRS-25: signed spectral H1 comparison with exact residual Gram polynomial.

Reuses the original IRS-20 reference and full infinite-complement residual.
The finite/infinite block estimate is the existing ns62 symmetrized H1
operator bound, with low-mode and high-mode diffusion paid before taking
its logarithmic norm. Rational Bernstein envelopes bound the coefficients
over complete intervals. Exact Gram expansion improves the residual
without assuming cancellation of unknown error modes. Triad ledger is
diagnostic only. A failed cap search is UNKNOWN, not a singularity.
"""
import argparse,hashlib,json,sys,time
from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration import ns66 as temporal, ns64 as mm, ns62 as h, ns61, ns60, ns_fourier as ns
import irs24_adaptive_dissipation_bridge as old

GRIDS=(16,32,64,128,256,512)
SPLITS=(0,1,2,4,8,12,16,24,32)
ZT=Q(1,16)

def pair(p,d):
    k=max(len(p),len(d))-1
    return h.bernstein(p,k),h.bernstein(d,k)

def with_z2(b):
    return [Q(0),Q(0)]+h.bernstein_power(b)

def gram(R,check=lambda:None):
    """Polynomial ||R(z)||_H1², all modes and both real/imaginary phases."""
    fields=defaultdict(list)
    for (k,r,j,p),v in R.items():
        check()
        if r or j<0:raise ValueError("nonpolynomial residual")
        fields[k,p].append((j,v))
    out=[Q(0)]*(2*max((j for a in fields.values() for j,v in a),default=0)+1)
    for (k,p),a in fields.items():
        check()
        k2=ns.dot(k,k)
        for i,(j,v) in enumerate(a):
            for l,w in a[i:]:
                out[j+l]+=k2*ns.dot(v,w)*(1 if j==l else 2)
    return out

def make_envelopes(P,D,R,M,check):
    """Convex Bernstein bounds for the symmetrized operator blocks.

    Each velocity coefficient is itself divergence-free. Nonnegative
    scalar weights combine the coefficients, so convex row norms and the
    high-frequency analytic bound remain valid throughout the interval.
    """
    states=h.compact_bern_fields(P,check)
    modes=h.matrix_low_modes(M)
    shells=sorted({ns.dot(k,k) for k in modes})
    seq={str(k):[] for k in shells}
    seq.update({"lh":[],"hl":[],"high":[]})
    for j,state in enumerate(states):
        check()
        ll,lh,hl,high,_,_=h.energy_matrix_coefficients(h.renewal_lift(state),{},M,check)
        low=ll.get(0,{})
        for k in shells:
            seq[str(k)].append(max((low.get(p,Q(0)) for p in modes if ns.dot(p,p)==k),default=Q(0)))
        seq["lh"].append(max(lh.get(0,{}).values(),default=Q(0)))
        seq["hl"].append(max(hl.get(0,{}).values(),default=Q(0)))
        seq["high"].append(high.get(0,Q(0)))
        print("IRS25_MATRIX_VERTEX "+json.dumps(dict(index=j,total=len(states),split=M)),flush=True)
    env={k:pair(with_z2(v),D) for k,v in seq.items()}
    g,f=mm.envelopes(P,R,"signed",mm.ELEVATION,check)
    D2=h.poly_mul(D,D)
    env["scalar"]=pair(with_z2(g),D)
    env["force"]=pair(with_z2(f),D2)
    env["gram"]=pair(gram(R,check),h.poly_mul(D2,D2))
    return env

def local_bounds(env,n,check):
    rows={}
    for k,(num,den) in env.items():
        u,v=old.partition(num,n,check),old.partition(den,n,check)
        vals=[]
        for a,b in zip(u,v):
            check()
            if min(b)<=0:raise ArithmeticError("nonpositive local denominator")
            vals.append(ns61.up(max(Q(0),max(x/y for x,y in zip(a,b)))))
        rows[k]=vals
    for i in range(n):
        a={k:v[i] for k,v in rows.items()}
        a["force_gram"]=ns60.sqrt_upper(a.pop("gram"))
        a["F"]=min(a["force"],a["force_gram"])
        yield a

@lru_cache(None)
def constants(N):return h.triad_constants(N)

def dt_bounds(i,n):
    # z=exp(-t/2). Integrating 2/z over this closed z interval gives
    # rigorous duration bounds; no floating logarithm enters the verifier.
    za=1-(1-ZT)*Q(i,n)
    zb=1-(1-ZT)*Q(i+1,n)
    return 2*(za-zb)/za,2*(za-zb)/zb

def step(x,a,i,n,M,N,q):
    if q<=x or N not in SPLITS:return None
    B,C=constants(N)
    d=1-B*q
    if d<=0:return None
    low=max(a[str(ns.dot(k,k))]-d*ns.dot(k,k) for k in h.matrix_low_modes(M))
    high=a["high"]-d*(M+1)**2
    cross=ns60.sqrt_upper(a["lh"]*a["hl"])
    mu=ns61.up((low+high+ns60.sqrt_upper((low-high)**2+4*cross*cross))/2)
    # Both estimates hold for the same bootstrap cap. The scalar estimate
    # retains the Poincare gap; the block estimate retains shell diffusion.
    scalar=ns61.up(a["scalar"]-d+C*q)
    spectral=ns61.up(mu+C*q)
    rate=min(scalar,spectral)
    lo,hi=dt_bounds(i,n)
    mass=ns61.up(a["F"]*hi)
    e=h.exp_upper(ns61.up(max(Q(0),rate)*hi))
    if e is None:return None
    peak=ns61.up((x+mass)*e)
    if peak>=q:return None
    decay=ns61.expneg(max(Q(0),-rate)*lo)[1]
    endpoint=ns61.up((x*decay+mass)*e)
    if endpoint>peak:return None
    return dict(cap=str(q),split=N,peak=str(peak),endpoint=str(endpoint),
                reserve=str(d),spectral_rate=str(spectral),scalar_rate=str(scalar),
                rate=str(rate),force=str(a["F"]),force_legacy=str(a["force"]),
                force_gram=str(a["force_gram"]),mass=str(mass),
                low=str(low),high=str(high),cross=str(cross))

def choose(x,a,i,n,M,check):
    best=None
    _,dt=dt_bounds(i,n)
    seed=max(x+a["F"]*dt,Q(1,10**10))
    for N in SPLITS:
        check()
        B,_=constants(N)
        cap=Q(999,1000)/B
        if cap<=x:continue
        qs={min(cap,ns61.up(seed*m)) for m in (Q(101,100),Q(5,4),Q(3,2),Q(2),Q(3),Q(5),Q(10))}
        qs.update(Q(k,20)/B for k in (1,2,4,6,8,10,12,14,16,18,19))
        for q in sorted(qs):
            row=step(x,a,i,n,M,N,q)
            if row:
                key=(Q(row["endpoint"]),Q(row["peak"]),N,q)
                if best is None or key<best[0]:best=(key,row)
    return None if best is None else best[1]

def verify(env,Au,M,n,rows,check):
    if n not in GRIDS or len(rows)!=n:return None
    x=Q(0);peak=Q(0);reserve=Q(1);wins=0
    for i,a in enumerate(local_bounds(env,n,check)):
        check()
        r=rows[i]
        if type(r["split"]) is not int:return None
        actual=step(x,a,i,n,M,r["split"],Q(r["cap"]))
        if actual is None or actual!=r:return None
        x=Q(r["endpoint"]);peak=max(peak,Q(r["peak"]));reserve=min(reserve,Q(r["reserve"]))
        wins+=Q(r["spectral_rate"])<Q(r["scalar_rate"])
    A=Au+constants(0)[0]*x
    if A>=Q(1,3):return None
    return dict(segments=n,peak_error_upper=str(peak),endpoint_H1_error_upper=str(x),
                reference_A_upper=str(Au),endpoint_A_upper=str(A),tail_reserve=str(Q(1,3)-A),
                viscosity_reserve=str(reserve),spectral_rate_wins=wins)

def search(env,Au,M,n,check):
    rows=[];x=Q(0)
    for i,a in enumerate(local_bounds(env,n,check)):
        check()
        r=choose(x,a,i,n,M,check)
        if r is None:
            return None,dict(segments=n,completed=i,status="NO_LOCAL_STEP",first_failed_x=str(Q(i,n)),
                error_upper=str(x),force_legacy=str(a["force"]),force_gram=str(a["force_gram"]),
                local_scalar_growth=str(a["scalar"]),local_high_growth=str(a["high"]),
                spectral_rate_wins=sum(Q(r["spectral_rate"])<Q(r["scalar_rate"]) for r in rows))
        rows.append(r);x=Q(r["endpoint"])
    proof=verify(env,Au,M,n,rows,check)
    if proof is None:
        return None,dict(segments=n,completed=n,status="ENDPOINT_OR_REPLAY_REJECTED",error_upper=str(x))
    return dict(rows=rows,proof=proof),dict(segments=n,completed=n,status="PASS",proof=proof)

def selftest():
    R={((1,0,0),0,1,0):(Q(0),Q(2),Q(0)),
       ((1,0,0),0,2,0):(Q(0),Q(-2),Q(0))}
    assert gram(R)==[Q(0),Q(0),Q(4),Q(-8),Q(4)]
    env={k:pair([Q(0)],[Q(1)]) for k in ("1","2","3","lh","hl","high","scalar","force","gram")}
    env["force"]=pair([Q(1,10000)],[Q(1)])
    env["gram"]=pair([Q(1,10**8)],[Q(1)])
    cert,report=search(env,Q(0),1,16,lambda:None)
    assert cert is not None,report
    assert verify(env,Q(0),1,16,cert["rows"],lambda:None)==cert["proof"]
    bad=deepcopy(cert["rows"]);bad[0]["endpoint"]="999"
    assert verify(env,Q(0),1,16,bad,lambda:None) is None
    assert verify(env,Q(1),1,16,cert["rows"],lambda:None) is None

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int,choices=(0,1,2),required=True)
    p.add_argument("--policy",choices=("free","jet"),required=True)
    p.add_argument("--matrix",type=int,choices=(1,2),required=True)
    p.add_argument("--artifact",type=Path,required=True)
    p.add_argument("--bridge-source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=int,default=1500)
    args=p.parse_args()
    sys.path.insert(0,str(args.bridge_source.resolve()/"research/challenges"))
    import irs22_continuous_bridge as bridge
    selftest()
    start=time.monotonic()
    def check():
        if time.monotonic()-start>args.seconds:raise TimeoutError("IRS25 deadline")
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
    M=args.matrix
    report=dict(case=args.case,policy=args.policy,matrix=M,degree=d,limit=n,c=c,
                artifact_sha256=hashlib.sha256(raw).hexdigest(),task_sha256=ns61.digest(task),
                attempts=[],verdict="UNKNOWN",registered_nhc_certificate=False,universal_regularity="UNKNOWN",
                scope="Same unforced periodic initial datum; research certificate only.")
    def save():
        (args.out/"summary.json").write_text(json.dumps(report,indent=2))
    save()
    try:
        candidate=temporal.record(w,d,n,c,coeff,check)
        assert candidate["bound"]==Q(data["best_exact_upper"]),"archived bound mismatch"
        P,D,R=(candidate[k] for k in ("P","D","R"))
        Au=bridge.endpoint_A(P,D)
        ledger=h.triad_ledger(ns.initial(w),M,check)
        (args.out/"initial_triad_ledger.json").write_text(json.dumps(ledger,indent=2))
        prod=[Q(r["h1_production"]) for r in ledger]
        report.update(exact_F_over_z2_upper=str(candidate["bound"]),reference_A_upper=str(Au),
                      triads=len(ledger),initial_h1_positive=str(sum(x for x in prod if x>0)),
                      initial_h1_negative=str(sum(x for x in prod if x<0)))
        print("IRS25_REFERENCE "+json.dumps(report),flush=True);save()
        env=make_envelopes(P,D,R,M,check)
        for grid in GRIDS:
            cert,row=search(env,Au,M,grid,check)
            report["attempts"].append(row)
            print("IRS25_BARRIER "+json.dumps(row),flush=True);save()
            if cert:
                p0,d0,r0=temporal.recipe(w,d,n,c,coeff)
                au0=bridge.endpoint_A(p0,d0)
                assert au0==Au
                replay=make_envelopes(p0,d0,r0,M,check)
                assert verify(replay,au0,M,grid,cert["rows"],check)==cert["proof"]
                bad=deepcopy(cert["rows"]);bad[0]["endpoint"]="999"
                assert verify(replay,au0,M,grid,bad,check) is None
                report["certificate"]=dict(task_sha256=ns61.digest(task),degree=d,limit=n,c=c,
                                           reference=coeff,matrix=M,segments=grid,bridge=cert)
                report["verdict"]="REPLAYED_RESEARCH_BRIDGE"
                break
    except (TimeoutError,ns.WorkLimit) as exc:
        report["attempts"].append(dict(status="LIMIT",reason=str(exc)))
    report["elapsed_s"]=time.monotonic()-start
    save()
    print("IRS25_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="certificate"}),flush=True)

if __name__=="__main__":
    main()
