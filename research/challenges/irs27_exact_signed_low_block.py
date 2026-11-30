#!/usr/bin/env python3
"""IRS-27: exact signed finite H1 quadratic block + analytic infinite tail.

For imaginary odd reference coefficients U_r=i*a_r, the symmetrized H1
linearized interaction between solenoidal modes p,k retains its actual
sign. Work in a rational orthogonal transverse basis, with diagonal H1
metric H. Certify lambda H - (S-d*K*H) positive semidefinite by an integer
Gram witness and a rigorously diagonally dominant remainder. The floating
eigensolver/Cholesky only proposes witnesses. No floating calculation enters
the mathematical acceptance predicate. Convexity in the reference Bernstein
vertices and in d gives a continuous bound. Infinite high/cross estimates,
full residual, strict bootstrap and Wiener tail remain from IRS-25/26.
"""
import argparse,gzip,hashlib,json,math,sys,time
from copy import deepcopy
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"runtime/core"))
from integration import ns66 as temporal,ns62 as h,ns61,ns60,ns_fourier as ns
import irs25_signed_spectral_dissipation as spectral
import irs26_temporal_triad_ledger as triad

FACTOR_LIMIT=2000000
DAMPINGS=(Q(0),Q(1))

def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])

@lru_cache(None)
def geometry(M):
    modes=h.matrix_low_modes(M);basis={};indices={};H=[];K=[]
    for i,k in enumerate(modes):
        j=min(range(3),key=lambda j:abs(k[j]))
        e=tuple(int(j==l) for l in range(3))
        v=cross(k,e);w=cross(k,v);k2=ns.dot(k,k)
        assert ns.dot(v,v)>0 and ns.dot(w,w)>0
        assert ns.dot(k,v)==ns.dot(k,w)==ns.dot(v,w)==0
        basis[k]=(v,w);indices[k]=2*i
        for a in (v,w):
            H.append(k2*ns.dot(a,a));K.append(k2)
    return modes,basis,indices,H,K

def signed_matrix(state,M,check):
    """S is the symmetric real H1 bilinear form, not entrywise magnitudes."""
    modes,basis,indices,H,K=geometry(M)
    a={}
    for (r,phase),v in state.items():
        check()
        if not any(v):continue
        if phase!=1 or not any(r) or ns.dot(r,v):
            raise ValueError("expected imaginary odd solenoidal reference")
        a[r]=v
    for r,v in a.items():
        assert a.get(tuple(-x for x in r))==tuple(-x for x in v)
    S=[{} for _ in H]
    for p in modes:
        check();p2=ns.dot(p,p)
        for r,v in a.items():
            k=tuple(x+y for x,y in zip(p,r))
            if k not in indices:continue
            k2=ns.dot(k,k);c=(k2-p2)*ns.dot(v,p)
            for i,t in enumerate(basis[k]):
                for j,u in enumerate(basis[p]):
                    value=(c*ns.dot(t,u)+k2*ns.dot(t,v)*ns.dot(r,u)
                           +p2*ns.dot(t,r)*ns.dot(v,u))/2
                    if value:S[indices[k]+i][indices[p]+j]=Q(value)
    for i,row in enumerate(S):
        for j,v in row.items():
            assert S[j].get(i,Q(0))==v,"signed matrix not symmetric"
    return S,H,K

def exact_psd(S,H,K,d,cert):
    """Integer product bounded against overflow; exact rational row test."""
    n=len(H)
    lam=Q(cert["lambda"])
    if cert["kind"]=="diagonal":
        if any(any(j!=i for j in row) for i,row in enumerate(S)):return None
        margin=min((lam+d*K[i])*H[i]-S[i].get(i,Q(0)) for i in range(n))
        return str(margin) if margin>=0 else None
    if cert["kind"]!="gram":return None
    scale=cert["scale"];rows=cert["factor"]
    if type(scale) is not int or not 1<=scale<=10**6:return None
    if n>248 or len(rows)!=n:return None
    if any(len(row)!=n or any(type(v) is not int or abs(v)>FACTOR_LIMIT for v in row) for row in rows):return None
    # n^2*FACTOR_LIMIT^2 < 2^63, including absolute row sums.
    assert n*n*FACTOR_LIMIT**2<2**63
    A=np.asarray(rows,dtype=np.int64)
    G=A@A.T
    sums=np.abs(G).sum(axis=1)
    scale2=scale*scale
    lower=None
    for i,row in enumerate(S):
        off=int(sums[i])-abs(int(G[i,i]))
        for j,v in row.items():
            if j==i:continue
            g=int(G[i,j]);q=-v*scale2
            # Both rounded endpoints enclose the exact remainder.
            off+=max(abs(math.floor(q)-g),abs(math.ceil(q)-g))-abs(g)
        diag=math.floor(((lam+d*K[i])*H[i]-row.get(i,Q(0)))*scale2)-int(G[i,i])
        margin=diag-off
        if margin<0:return None
        lower=margin if lower is None else min(lower,margin)
    return str(Q(lower,scale2))

def propose(S,H,K,d,check):
    n=len(H)
    if not any(any(j!=i for j in row) for i,row in enumerate(S)):
        lam=max(S[i].get(i,Q(0))/H[i]-d*K[i] for i in range(n))
        cert=dict(kind="diagonal",**{"lambda":str(lam)})
        proof=exact_psd(S,H,K,d,cert);assert proof is not None
        cert["margin"]=proof;return cert
    hf=np.asarray(H,dtype=float);kf=np.asarray(K,dtype=float)
    sf=np.zeros((n,n),dtype=float)
    for i,row in enumerate(S):
        for j,v in row.items():sf[i,j]=float(v)
    normalized=sf/np.sqrt(hf[:,None]*hf[None,:])-np.diag(float(d)*kf)
    eigen=float(np.linalg.eigvalsh(normalized)[-1])
    if not np.isfinite(eigen):raise ArithmeticError("nonfinite eigenvalue proposal")
    gap=max(.02,abs(eigen)*.002)
    for multiplier in (1,4,16,64,256):
        check()
        lam=Q(math.ceil((eigen+gap*multiplier)*10**6),10**6)
        delta=(float(lam)-eigen)*min(H)/4
        try:L=np.linalg.cholesky(np.diag((float(lam)+float(d)*kf)*hf)-sf-delta*np.eye(n))
        except np.linalg.LinAlgError:continue
        maxabs=float(np.max(np.abs(L)))
        scale=min(10**6,max(1,int(1900000/max(maxabs,1e-20))))
        if not np.isfinite(L).all() or maxabs*scale>FACTOR_LIMIT:continue
        ints=np.rint(L*scale).astype(np.int64)
        cert=dict(kind="gram",**{"lambda":str(lam)},scale=scale,factor=ints.tolist())
        margin=exact_psd(S,H,K,d,cert)
        if margin is not None:
            cert["margin"]=margin;return cert
    # A signed-row generalized Gershgorin certificate is a safe fallback.
    lam=max((S[i].get(i,Q(0))+sum(abs(v) for j,v in S[i].items() if j!=i))/H[i]-d*K[i]
            for i in range(n))
    cert=dict(kind="gram",**{"lambda":str(lam)},scale=1,factor=[[0]*n for _ in range(n)])
    margin=exact_psd(S,H,K,d,cert)
    if margin is None:
        # Flooring can remove one integer of slack per nonzero entry.
        cert["lambda"]=str(lam+n+1)
        margin=exact_psd(S,H,K,d,cert)
    assert margin is not None
    cert["margin"]=margin
    return cert

def matrix_env(P,D,M,check,witness=None):
    """Exact common Bernstein basis for P and D, with positive denominator."""
    states=h.compact_bern_fields(P,check);degree=len(states)+1
    assert degree>=len(D)-1
    den=h.bernstein(D,degree)
    if min(den)<=0:raise ArithmeticError("nonpositive denominator vertex")
    if witness is not None and len(witness)!=degree+1:raise ValueError("vertex count")
    rows=[];caps=[[],[]]
    for i in range(degree+1):
        check()
        factor=Q(i*(i-1),degree*(degree-1))/den[i]
        state={} if i<2 else {k:tuple(factor*x for x in v) for k,v in states[i-2].items()}
        S,H,K=signed_matrix(state,M,check)
        row=[]
        for j,d in enumerate(DAMPINGS):
            cert=propose(S,H,K,d,check) if witness is None else witness[i][j]
            margin=exact_psd(S,H,K,d,cert)
            if margin is None or margin!=cert["margin"]:raise ArithmeticError("signed matrix witness rejected")
            row.append(cert);caps[j].append(Q(cert["lambda"]))
        rows.append(row)
        print("IRS27_MATRIX_VERTEX "+json.dumps(dict(index=i,total=degree+1,split=M,
                lambda_0=str(caps[0][-1]),lambda_1=str(caps[1][-1]),
                kinds=[r["kind"] for r in row])),flush=True)
    env={};offsets=[]
    for j,vals in enumerate(caps):
        offset=max(Q(0),-min(vals));offsets.append(offset)
        # alpha_i=B_i(z) D_i / D(z) >=0, sum alpha_i=1.
        env["signed"+str(j)]=([(v+offset)*di for v,di in zip(vals,den)],den)
    return env,offsets,rows

def build(P,D,R,M,check,witness=None):
    env=triad.build_env(P,D,R,M,check)
    more,offsets,rows=matrix_env(P,D,M,check,witness)
    env.update(more)
    return env,offsets,rows

def bounds(env,offsets,n,check):
    for a in spectral.local_bounds(env,n,check):
        a["signed0"]-=offsets[0];a["signed1"]-=offsets[1]
        yield a

def rate_bound(a,M,d):
    old=max(a[str(ns.dot(k,k))]-d*ns.dot(k,k) for k in h.matrix_low_modes(M))
    signed=(1-d)*a["signed0"]+d*a["signed1"]
    low=min(old,signed)
    high=a["high"]-d*(M+1)**2
    cross=ns60.sqrt_upper(a["lh"]*a["hl"])
    def mu(L):return ns61.up((L+high+ns60.sqrt_upper((L-high)**2+4*cross*cross))/2)
    # The signed finite block is bounded before any absolute row-sum estimate.
    return min(mu(low),a["scalar"]-d),min(mu(old),a["scalar"]-d),low,old

def step(x,a,i,n,M,N,q,theta):
    if q<=x or N not in spectral.SPLITS or theta not in (Q(0),)+triad.THETAS:return None
    B,C=spectral.constants(N);d=1-B*q
    if d<=0:return None
    spend=theta*d;diff=d-spend
    rate,oldrate,low,oldlow=rate_bound(a,M,diff)
    rate=ns61.up(rate+C*q);oldrate=ns61.up(oldrate+C*q)
    lo,hi=spectral.dt_bounds(i,n)
    if theta:
        mass=ns61.up(a["l2gram"]*hi/(2*spend))
        e=h.exp_upper(ns61.up(2*max(Q(0),rate)*hi))
        if e is None:return None
        peak=ns60.sqrt_upper((x*x+mass)*e)
        decay=ns61.expneg(2*max(Q(0),-rate)*lo)[1]
        end=ns60.sqrt_upper((x*x*decay+mass)*e)
    else:
        mass=ns61.up(a["F"]*hi)
        e=h.exp_upper(ns61.up(max(Q(0),rate)*hi))
        if e is None:return None
        peak=ns61.up((x+mass)*e)
        decay=ns61.expneg(max(Q(0),-rate)*lo)[1]
        end=ns61.up((x*decay+mass)*e)
    if peak>=q or end>peak:return None
    return dict(cap=str(q),split=N,theta=str(theta),peak=str(peak),endpoint=str(end),
                reserve=str(d),diffusion=str(diff),rate=str(rate),legacy_rate=str(oldrate),
                signed_low=str(low),legacy_low=str(oldlow),mass=str(mass))

def choose(x,a,i,n,M,check):
    best=None;_,dt=spectral.dt_bounds(i,n)
    seeds=(max(x+a["F"]*dt,Q(1,10**10)),
           max(x+a["F"]*dt,ns60.sqrt_upper(x*x+a["l2gram"]*dt),Q(1,10**10)))
    for N in spectral.SPLITS:
        check();B,_=spectral.constants(N);cap=Q(999,1000)/B
        if cap<=x:continue
        qs={min(cap,ns61.up(seed*m)) for seed in seeds for m in (Q(101,100),Q(5,4),Q(3,2),Q(2),Q(3),Q(5),Q(10))}
        qs.update(Q(k,20)/B for k in (1,2,4,6,8,10,12,14,16,18,19))
        for q in sorted(qs):
            if q<=x:continue
            for theta in (Q(0),)+triad.THETAS:
                row=step(x,a,i,n,M,N,q,theta)
                if row and (best is None or (Q(row["endpoint"]),Q(row["peak"]))<(Q(best["endpoint"]),Q(best["peak"]))):
                    best=row
    return best

def verify(env,offsets,Au,M,n,rows,check):
    if n not in spectral.GRIDS or len(rows)!=n:return None
    x=Q(0);peak=Q(0);reserve=Q(1);wins=0
    for i,a in enumerate(bounds(env,offsets,n,check)):
        check();r=rows[i]
        if type(r["split"]) is not int:return None
        if step(x,a,i,n,M,r["split"],Q(r["cap"]),Q(r["theta"]))!=r:return None
        x=Q(r["endpoint"]);peak=max(peak,Q(r["peak"]));reserve=min(reserve,Q(r["reserve"]))
        wins+=Q(r["rate"])<Q(r["legacy_rate"])
    A=Au+spectral.constants(0)[0]*x
    if A>=Q(1,3):return None
    return dict(segments=n,peak_error_upper=str(peak),endpoint_H1_error_upper=str(x),
                endpoint_A_upper=str(A),tail_reserve=str(Q(1,3)-A),
                viscosity_reserve=str(reserve),signed_rate_wins=wins)

def search(env,offsets,Au,M,n,check):
    x=Q(0);rows=[]
    for i,a in enumerate(bounds(env,offsets,n,check)):
        check();r=choose(x,a,i,n,M,check)
        if r is None:
            rate,old,low,oldlow=rate_bound(a,M,Q(1))
            return None,dict(segments=n,completed=i,status="NO_LOCAL_STEP",first_failed_x=str(Q(i,n)),
                error_upper=str(x),force_h1=str(a["F"]),force_l2_squared=str(a["l2gram"]),
                signed_low_at_full_diffusion=str(low),legacy_low_at_full_diffusion=str(oldlow),
                signed_rate_at_full_diffusion=str(rate),legacy_rate_at_full_diffusion=str(old),
                signed_rate_wins=sum(Q(r["rate"])<Q(r["legacy_rate"]) for r in rows))
        x=Q(r["endpoint"]);rows.append(r)
    proof=verify(env,offsets,Au,M,n,rows,check)
    if proof is None:return None,dict(segments=n,completed=n,status="ENDPOINT_OR_REPLAY_REJECTED",error_upper=str(x))
    return dict(rows=rows,proof=proof),dict(segments=n,completed=n,status="PASS",proof=proof)

def selftest():
    S=[{1:Q(-2)},{0:Q(-2)}];H=[1,1];K=[1,1]
    cert=propose(S,H,K,Q(0),lambda:None)
    assert Q(cert["lambda"])>=2 and exact_psd(S,H,K,Q(0),cert)==cert["margin"]
    bad=deepcopy(cert);bad["lambda"]="1"
    assert exact_psd(S,H,K,Q(0),bad) is None
    # Nonzero odd reference: test signs and symmetry, then certify.
    state={((1,0,0),1):(Q(0),Q(1),Q(0)),((-1,0,0),1):(Q(0),Q(-1),Q(0))}
    S,H,K=signed_matrix(state,1,lambda:None)
    assert any(S)
    # Independent check against the original full convolution for real and
    # imaginary error coefficients, including the transverse metric.
    modes,basis,idx,_,_=geometry(1)
    x=[Q((i*7)%11-5,13) for i in range(len(H))]
    U=h.renewal_lift(state)
    for phase in (0,1):
        err={}
        for k in modes:
            j=idx[k];v,w=basis[k]
            err[k,0,0,phase]=tuple(x[j]*v[l]+x[j+1]*w[l] for l in range(3))
        linear=ns.combine((1,ns60.nonlinear(U,err)),(1,ns60.nonlinear(err,U)))
        direct=sum(ns.dot(k,k)*ns.dot(v,linear.get(key,ns.ZERO)) for key,v in err.items() for k in (key[0],))
        quadratic=sum(x[i]*v*x[j] for i,row in enumerate(S) for j,v in row.items())
        assert direct==quadratic,"signed quadratic form disagrees with full convolution"
    cert=propose(S,H,K,Q(1),lambda:None)
    assert exact_psd(S,H,K,Q(1),cert)==cert["margin"]
    env={k:spectral.pair([Q(0)],[Q(1)]) for k in ("1","2","3","lh","hl","high","scalar","force","gram","l2gram","signed0","signed1")}
    env["force"]=spectral.pair([Q(1,10000)],[Q(1)])
    env["gram"]=spectral.pair([Q(1,10**8)],[Q(1)])
    env["l2gram"]=env["gram"]
    cert,report=search(env,[Q(0),Q(1)],Q(0),1,16,lambda:None)
    assert cert is not None,report
    assert verify(env,[Q(0),Q(1)],Q(0),1,16,cert["rows"],lambda:None)==cert["proof"]

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int,choices=(0,1,2),required=True)
    p.add_argument("--policy",choices=("free","jet"),required=True)
    p.add_argument("--matrix",type=int,choices=(1,2),required=True)
    p.add_argument("--artifact",type=Path,required=True)
    p.add_argument("--bridge-source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=int,default=1800)
    args=p.parse_args()
    sys.path.insert(0,str(args.bridge_source.resolve()/"research/challenges"))
    import irs22_continuous_bridge as bridge
    selftest();start=time.monotonic()
    def check():
        if time.monotonic()-start>args.seconds:raise TimeoutError("IRS27 deadline")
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
                scope="Same unforced periodic initial datum; signed finite block and infinite tail; research certificate only.")
    def save():(args.out/"summary.json").write_text(json.dumps(report,indent=2))
    save()
    try:
        candidate=temporal.record(w,d,n,c,coeff,check)
        assert candidate["bound"]==Q(data["best_exact_upper"]),"archived bound mismatch"
        P,D,R=(candidate[k] for k in ("P","D","R"))
        Au=bridge.endpoint_A(P,D)
        env,offsets,witness=build(P,D,R,M,check)
        payload=json.dumps(witness,separators=(",",":")).encode()
        with gzip.open(args.out/"signed_matrix_witness.json.gz","wb") as f:f.write(payload)
        report["matrix_witness_sha256"]=hashlib.sha256(payload).hexdigest()
        report["matrix_vertices"]=len(witness)
        report["matrix_proofs"]=sum(len(row) for row in witness)
        print("IRS27_REFERENCE "+json.dumps(report),flush=True);save()
        for grid in spectral.GRIDS:
            cert,row=search(env,offsets,Au,M,grid,check)
            report["attempts"].append(row)
            print("IRS27_BARRIER "+json.dumps(row),flush=True);save()
            if cert:
                p0,d0,r0=temporal.recipe(w,d,n,c,coeff)
                au0=bridge.endpoint_A(p0,d0);assert au0==Au
                replay,off0,_=build(p0,d0,r0,M,check,json.loads(payload))
                assert off0==offsets
                assert verify(replay,off0,au0,M,grid,cert["rows"],check)==cert["proof"]
                bad=deepcopy(cert["rows"]);bad[0]["endpoint"]="999"
                assert verify(replay,off0,au0,M,grid,bad,check) is None
                report["certificate"]=dict(task_sha256=ns61.digest(task),degree=d,limit=n,c=c,
                    reference=coeff,matrix=M,segments=grid,bridge=cert,witness_sha256=report["matrix_witness_sha256"])
                report["verdict"]="REPLAYED_RESEARCH_BRIDGE"
                break
    except (TimeoutError,ns.WorkLimit) as exc:
        report["attempts"].append(dict(status="LIMIT",reason=str(exc)))
    report["elapsed_s"]=time.monotonic()-start;save()
    print("IRS27_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="certificate"}),flush=True)
if __name__=="__main__":main()
