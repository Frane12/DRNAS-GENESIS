#!/usr/bin/env python3
"""IRS-26: exact temporal signed triads and a dissipative L2-residual bridge.

Triads belong to the archived rational REFERENCE, not the unknown solution.
All temporal coefficients, triad kinetic closures, initial ledger comparison,
and kinetic/H1 balance identities are checked with rational arithmetic.
An independent error route spends a fraction of viscosity on the full L2
residual via Young's inequality. No diagnostic cancellation is assumed in
the error estimate. Continuous interval sign tests are exact; plots/samples
are diagnostic only. UNKNOWN is a valid outcome.
"""
import argparse,hashlib,json,math,sys,time
from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
from math import comb,lcm

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration import ns66 as temporal, ns62 as h, ns61, ns60, ns_fourier as ns
import irs25_signed_spectral_dissipation as spectral
import irs24_adaptive_dissipation_bridge as adaptive

SIGN_GRID=32
THETAS=(Q(1,8),Q(1,4),Q(1,2),Q(3,4))
ZT=Q(1,16)

def trim(a):
    while len(a)>1 and not a[-1]:a.pop()
    return a or [0]

def add(a,b):
    v=[0]*max(len(a),len(b))
    for i,x in enumerate(a):v[i]+=x
    for i,x in enumerate(b):v[i]+=x
    return trim(v)

def mul(a,b):
    v=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:v[i+j]+=x*y
    return trim(v)

def scale(a,s):return trim([x*s for x in a])

def integer_fields(P,check=lambda:None):
    L=1
    for v in P.values():
        for x in v:L=lcm(L,Q(x).denominator)
    fields={}
    for (k,r,j,p),v in P.items():
        check()
        if r or j<0:raise ValueError("nonpolynomial field")
        a=fields.setdefault((k,p),[[0],[0],[0]])
        for i,x in enumerate(v):
            if len(a[i])<=j:a[i].extend([0]*(j+1-len(a[i])))
            a[i][j]+=int(Q(x)*L)
    return {k:[trim(v) for v in a] for k,a in fields.items()},L

def dot_poly(a,b):
    out=[0]
    for x,y in zip(a,b):out=add(out,mul(x,y))
    return out

def cross_poly(a,b,power):
    out=[0]
    for key,u in a.items():
        if key in b:out=add(out,scale(dot_poly(u,b[key]),ns.dot(key[0],key[0])**power))
    return out

def triad_polynomials(a,check):
    """Same negative-advection phase convention as ns62.triad_ledger."""
    groups=defaultdict(dict)
    for (p,ph),u in a.items():
        check()
        for (q,ps),v in a.items():
            k=tuple(x+y for x,y in zip(p,q))
            if k==ns.ZERO:continue
            phase=(ph+ps-1)%4
            target=a.get((k,phase%2))
            if target is None:continue
            fac=[0]
            for x,y in zip(u,q):fac=add(fac,scale(x,y))
            if not any(fac):continue
            val=scale(mul(fac,dot_poly(v,target)),-1 if phase>=2 else 1)
            if not any(val):continue
            tri=tuple(sorted((p,q,tuple(-i for i in k))))
            rev=tuple(sorted(tuple(-i for i in r) for r in tri))
            key=min(tri,rev);wave=max(k,tuple(-i for i in k))
            row=groups[key];row[wave]=add(row.get(wave,[0]),val)
    result=[]
    for key,row in sorted(groups.items()):
        check()
        total=[0];weighted=[0]
        for k,v in sorted(row.items()):
            total=add(total,v)
            weighted=add(weighted,scale(v,ns.dot(k,k)))
        assert not any(total),"polynomial triad energy does not close"
        if not any(any(v) for v in row.values()):continue
        result.append((key,row,weighted))
    return result

def bern_integer(p):
    n=len(p)-1
    ds=[comb(n,j) for j in range(n+1)]
    L=lcm(*ds)
    return [sum(comb(i,j)*p[j]*(L//ds[j]) for j in range(i+1)) for i in range(n+1)]

def split_integer(b,a,d):
    """Bernstein restriction; both children share a positive scale."""
    n=len(b)-1
    left=[b[0]*d**n];right=[b[-1]*d**n]
    for j in range(1,n+1):
        b=[(d-a)*u+a*v for u,v in zip(b,b[1:])]
        left.append(b[0]*d**(n-j));right.append(b[-1]*d**(n-j))
    return left,right[::-1]

def sign_partition(p,n):
    _,b=split_integer(bern_integer(p),1,16)
    rows=[b]
    while len(rows)<n:rows=[c for r in rows for c in split_integer(r,1,2)]
    def sign(r):
        if all(x==0 for x in r):return 0
        if min(r)>=0:return 1
        if max(r)<=0:return -1
        return None
    return [sign(r) for r in rows[::-1]]

def frac_poly(a,L):return [Q(x,L) for x in a]

def balance(H,J,T,X,D):
    # U=P/D, R=(B(P,P)+linear numerator)/D² = B(U,U)+Delta U-U_t.
    # (1/2)d||U||²/dt = -||grad U||² + nonlinear - <U,R>.
    lhs=[Q(0)]+h.poly_scale(h.poly_add(h.poly_mul(h.poly_derivative(H),D),
                        h.poly_scale(h.poly_mul(H,h.poly_derivative(D)),-2)),Q(-1,4))
    rhs=h.poly_add(T,h.poly_scale(h.poly_mul(J,D),-1),h.poly_scale(X,-1))
    return not any(h.poly_add(lhs,h.poly_scale(rhs,-1)))

def temporal_ledger(w,P,D,R,out,check):
    a,L=integer_fields(P,check);r,K=integer_fields(R,check)
    triads=triad_polynomials(a,check)
    expected=h.triad_ledger(ns.initial(w),1,check)
    initial={key:{k:Q(sum(v),L**3) for k,v in row.items() if sum(v)}
             for key,row,p in triads}
    initial={k:v for k,v in initial.items() if v}
    old={tuple(map(tuple,t["waves"])):{tuple(v["k"]):Q(v["energy_rate"])
                    for v in t["transfers"] if Q(v["energy_rate"])} for t in expected}
    assert initial==old,"initial triad ledger mismatch"
    E=[frac_poly(cross_poly(a,a,j),L**2) for j in range(3)]
    X=[frac_poly(cross_poly(a,r,j),L*K) for j in (0,1)]
    total=[0]
    for _,_,p in triads:total=add(total,p)
    assert balance(E[0],E[1],[Q(0)],X[0],D),"kinetic balance mismatch"
    assert balance(E[1],E[2],frac_poly(total,L**3),X[1],D),"H1 balance mismatch"
    D3=h.poly_pow(D,3)
    assert min(h.bernstein(D,len(D)-1))>0
    intervals=[dict(index=i,positive=0,negative=0,zero=0,undecided=0) for i in range(SIGN_GRID)]
    records=[]
    for key,row,p in triads:
        check()
        signs=sign_partition(p,SIGN_GRID)
        for i,s in enumerate(signs):intervals[i][{1:"positive",-1:"negative",0:"zero",None:"undecided"}[s]]+=1
        records.append(dict(waves=key,transfers=[dict(k=k,numerator=list(map(str,v))) for k,v in sorted(row.items())],
                            h1_numerator=list(map(str,p)),sign_intervals=signs))
    total_sign=sign_partition(total,SIGN_GRID)
    for i,s in enumerate(total_sign):
        intervals[i]["total_sign"]=s
        intervals[i]["x_start"]=str(Q(i,SIGN_GRID));intervals[i]["x_end"]=str(Q(i+1,SIGN_GRID))
    samples=[]
    for i in range(65):
        check()
        z=1-(1-ZT)*Q(i,64);den=L**3*h.poly_eval(D3,z)
        val=[Q(h.poly_eval(p,z),den) for _,_,p in triads]
        pos=sum((v for v in val if v>0),Q(0));neg=sum((v for v in val if v<0),Q(0))
        samples.append(dict(index=i,z=str(z),t=-2*math.log(float(z)),positive=float(pos),negative=float(neg),
                            net=float(pos+neg),negative_triads=sum(v<0 for v in val)))
    (out/"temporal_triad_ledger.json").write_text(json.dumps(dict(integer_scale=str(L**3),
        denominator_poly=list(map(str,D3)),sign_grid=SIGN_GRID,triads=records,intervals=intervals,
        total_h1_numerator=list(map(str,total)),samples=samples,
        kinetic_balance_exact=True,h1_balance_exact=True,initial_ledger_exact=True),indent=2))
    first=next((v for v in samples if v["negative_triads"]),None)
    neg_intervals=[i for i,v in enumerate(intervals) if v["negative"]]
    return dict(triads=len(triads),kinetic_balance_exact=True,h1_balance_exact=True,initial_ledger_exact=True,
                initial_sample=samples[0],first_negative_sample=first,
                max_negative_sample=min(samples,key=lambda v:v["negative"]),
                net_negative_intervals=[i for i,v in enumerate(total_sign) if v==-1],
                certified_negative_triad_intervals=neg_intervals,
                max_negative_triads=max((v["negative_triads"] for v in samples),default=0),
                intervals_with_undecided_sign=sum(v["undecided"]>0 for v in intervals),
                scope="Exact rational reference only; samples are not a proof of solution cancellation.")

def l2_gram(R,check):
    a,L=integer_fields(R,check)
    return frac_poly(cross_poly(a,a,0),L**2)

def build_env(P,D,R,M,check):
    env=spectral.make_envelopes(P,D,R,M,check)
    env["l2gram"]=spectral.pair(l2_gram(R,check),h.poly_pow(D,4))
    return env

def young_step(x,a,i,n,M,N,q,theta):
    # Let X=||error||_H1, Y=||error||_H2. With X<q,
    # (1/2)(X²)' <= (linear spectral+Cq)X² - d Y² + ||R||_2 Y.
    # Allocate theta*d to Young; remaining diffusion stays in the operator.
    if q<=x or N not in spectral.SPLITS or theta not in THETAS:return None
    B,C=spectral.constants(N);d=1-B*q
    if d<=0:return None
    spend=theta*d;diff=d-spend
    low=max(a[str(ns.dot(k,k))]-diff*ns.dot(k,k) for k in h.matrix_low_modes(M))
    high=a["high"]-diff*(M+1)**2
    cross=ns60.sqrt_upper(a["lh"]*a["hl"])
    mu=ns61.up((low+high+ns60.sqrt_upper((low-high)**2+4*cross*cross))/2)
    rate=ns61.up(min(mu,a["scalar"]-diff)+C*q)
    lo,hi=spectral.dt_bounds(i,n)
    mass=ns61.up(a["l2gram"]*hi/(2*spend))
    e=h.exp_upper(ns61.up(2*max(Q(0),rate)*hi))
    if e is None:return None
    peak=ns60.sqrt_upper((x*x+mass)*e)
    if peak>=q:return None
    decay=ns61.expneg(2*max(Q(0),-rate)*lo)[1]
    endpoint=ns60.sqrt_upper((x*x*decay+mass)*e)
    if endpoint>peak:return None
    return dict(route="young_l2",cap=str(q),split=N,theta=str(theta),peak=str(peak),endpoint=str(endpoint),
                reserve=str(d),diffusion_after_young=str(diff),rate=str(rate),force_l2_squared=str(a["l2gram"]),
                mass_squared=str(mass))

def replay_step(x,a,i,n,M,row):
    q=Q(row["cap"]);N=row["split"]
    if type(N) is not int:return None
    if row["route"]=="young_l2":return young_step(x,a,i,n,M,N,q,Q(row["theta"]))
    if row["route"]=="old_h1":
        v=spectral.step(x,a,i,n,M,N,q)
        return dict(route="old_h1",**v) if v else None
    return None

def choose(x,a,i,n,M,check):
    v=spectral.choose(x,a,i,n,M,check)
    best=dict(route="old_h1",**v) if v else None
    _,dt=spectral.dt_bounds(i,n)
    seed=max(x+a["F"]*dt,ns60.sqrt_upper(x*x+a["l2gram"]*dt),Q(1,10**10))
    for N in spectral.SPLITS:
        check()
        B,_=spectral.constants(N);cap=Q(999,1000)/B
        if cap<=x:continue
        qs={min(cap,ns61.up(seed*m)) for m in (Q(101,100),Q(5,4),Q(3,2),Q(2),Q(3),Q(5))}
        qs.update(Q(k,20)/B for k in (1,2,4,6,8,10,12,14,16,18,19))
        for q in sorted(qs):
            if q<=x:continue
            for theta in THETAS:
                row=young_step(x,a,i,n,M,N,q,theta)
                if row and (best is None or (Q(row["endpoint"]),Q(row["peak"]))<(Q(best["endpoint"]),Q(best["peak"]))):
                    best=row
    return best

def verify(env,Au,M,n,rows,check):
    if n not in spectral.GRIDS or len(rows)!=n:return None
    x=Q(0);peak=Q(0);reserve=Q(1);young=0
    for i,a in enumerate(spectral.local_bounds(env,n,check)):
        check()
        row=rows[i]
        if replay_step(x,a,i,n,M,row)!=row:return None
        x=Q(row["endpoint"]);peak=max(peak,Q(row["peak"]));reserve=min(reserve,Q(row["reserve"]))
        young+=row["route"]=="young_l2"
    tail=Au+spectral.constants(0)[0]*x
    if tail>=Q(1,3):return None
    return dict(segments=n,peak_error_upper=str(peak),endpoint_H1_error_upper=str(x),
                endpoint_A_upper=str(tail),tail_reserve=str(Q(1,3)-tail),
                viscosity_reserve=str(reserve),young_steps=young)

def search(env,Au,M,n,check):
    x=Q(0);rows=[]
    for i,a in enumerate(spectral.local_bounds(env,n,check)):
        check()
        row=choose(x,a,i,n,M,check)
        if row is None:return None,dict(segments=n,completed=i,status="NO_LOCAL_STEP",
            first_failed_x=str(Q(i,n)),error_upper=str(x),force_h1=str(a["F"]),
            force_l2_squared=str(a["l2gram"]),young_steps=sum(r["route"]=="young_l2" for r in rows))
        x=Q(row["endpoint"]);rows.append(row)
    proof=verify(env,Au,M,n,rows,check)
    if proof is None:return None,dict(segments=n,completed=n,status="ENDPOINT_OR_REPLAY_REJECTED",error_upper=str(x))
    return dict(rows=rows,proof=proof),dict(segments=n,completed=n,status="PASS",proof=proof)

def selftest():
    assert sign_partition([0,1],32)==[1]*32
    assert sign_partition([0,-1],32)==[-1]*32
    assert sign_partition([0],32)==[0]*32
    assert sign_partition([-1,2],32).count(-1)>0
    assert sign_partition([-1,2],32).count(1)>0
    assert l2_gram({((2,0,0),0,1,0):(Q(0),Q(2),Q(0)),
                    ((2,0,0),0,2,0):(Q(0),Q(-2),Q(0))},lambda:None)==[0,0,4,-8,4]
    env={k:spectral.pair([Q(0)],[Q(1)]) for k in ("1","2","3","lh","hl","high","scalar","force","gram","l2gram")}
    env["force"]=spectral.pair([Q(1,10000)],[Q(1)])
    env["gram"]=spectral.pair([Q(1,10**8)],[Q(1)])
    env["l2gram"]=spectral.pair([Q(1,10**8)],[Q(1)])
    a=next(spectral.local_bounds(env,16,lambda:None))
    assert young_step(Q(0),a,0,16,1,0,Q(1,100),Q(1,4)) is not None
    assert young_step(Q(0),a,0,16,1,0,Q(100),Q(1,4)) is None
    cert,report=search(env,Q(0),1,16,lambda:None)
    assert cert is not None,report
    assert verify(env,Q(0),1,16,cert["rows"],lambda:None)==cert["proof"]
    bad=deepcopy(cert["rows"]);bad[0]["endpoint"]="999"
    assert verify(env,Q(0),1,16,bad,lambda:None) is None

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
        if time.monotonic()-start>args.seconds:raise TimeoutError("IRS26 deadline")
    args.out.mkdir(parents=True,exist_ok=True)
    raw=args.artifact.read_bytes();data=json.loads(raw)
    tasks=json.loads((ROOT/"research/challenges/DRNAS_IRS_19_TEMPORAL.json").read_text())["task"]["tasks"]
    task=tasks[args.case]
    assert data["case"]==args.case and data["policy"]==args.policy
    assert data["exact_residual_replay"] is True
    assert data["verdict"] in ("UNKNOWN","REPLAYED_SCOPED_CERTIFICATE")
    _,order,w=ns.parse(task);assert order==3
    d,n,c,coeff=(data["best_candidate"][k] for k in ("degree","limit","c","coeff"))
    M=args.matrix
    report=dict(case=args.case,policy=args.policy,matrix=M,degree=d,limit=n,c=c,
                artifact_sha256=hashlib.sha256(raw).hexdigest(),task_sha256=ns61.digest(task),
                attempts=[],verdict="UNKNOWN",registered_nhc_certificate=False,universal_regularity="UNKNOWN",
                scope="Same unforced periodic initial datum; reference diagnostics and research bridge only.")
    def save():(args.out/"summary.json").write_text(json.dumps(report,indent=2))
    save()
    try:
        candidate=temporal.record(w,d,n,c,coeff,check)
        assert candidate["bound"]==Q(data["best_exact_upper"]),"archived bound mismatch"
        P,D,R=(candidate[k] for k in ("P","D","R"))
        Au=bridge.endpoint_A(P,D)
        report["ledger"]=temporal_ledger(w,P,D,R,args.out,check)
        print("IRS26_LEDGER "+json.dumps(report["ledger"]),flush=True);save()
        env=build_env(P,D,R,M,check)
        for grid in spectral.GRIDS:
            cert,row=search(env,Au,M,grid,check)
            report["attempts"].append(row)
            print("IRS26_BARRIER "+json.dumps(row),flush=True);save()
            if cert:
                p0,d0,r0=temporal.recipe(w,d,n,c,coeff)
                au0=bridge.endpoint_A(p0,d0);assert au0==Au
                replay=build_env(p0,d0,r0,M,check)
                assert verify(replay,au0,M,grid,cert["rows"],check)==cert["proof"]
                bad=deepcopy(cert["rows"]);bad[0]["endpoint"]="999"
                assert verify(replay,au0,M,grid,bad,check) is None
                report["certificate"]=dict(task_sha256=ns61.digest(task),degree=d,limit=n,c=c,
                                           reference=coeff,matrix=M,segments=grid,bridge=cert)
                report["verdict"]="REPLAYED_RESEARCH_BRIDGE"
                break
    except (TimeoutError,ns.WorkLimit) as exc:
        report["attempts"].append(dict(status="LIMIT",reason=str(exc)))
    report["elapsed_s"]=time.monotonic()-start;save()
    print("IRS26_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="certificate"}),flush=True)
if __name__=="__main__":main()
