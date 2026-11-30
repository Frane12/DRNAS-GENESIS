#!/usr/bin/env python3
"""IRS-28: multiband H1 logarithmic-norm comparison with infinite tail.

Four bands: a certified signed finite core, two finite shells, and the
infinite exterior. Every reference-induced crossing incident to a finite
mode is enumerated. The normalized symmetric block Frobenius norm is
bounded by exact integer arithmetic in rational transverse coordinates.
Schur row/column bounds give cross-band operator norms. The final infinite
diagonal uses the existing analytic high-high bound and its diffusion gap.
A positive integer weight witness certifies the four-band comparison rate.
The full residual, Young/H1 alternatives, bootstrap and Wiener gate remain.
No truncation of the unknown error, no universal claim; UNKNOWN is valid.
"""
import argparse,gzip,hashlib,json,math,sys,time
from collections import defaultdict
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
import irs27_exact_signed_low_block as signed

ROW_SCALE=10**10
CUTS={1:(1,3,5),2:(2,4,6)}
THETAS=(Q(0),)+triad.THETAS

def dot(a,b):return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
def band(k,cuts):
    m=max(map(abs,k))
    return next((i for i,c in enumerate(cuts) if m<=c),3)

@lru_cache(None)
def geom(k):
    k2=dot(k,k)
    if not k2:raise ValueError("zero wave")
    j=min(range(3),key=lambda j:abs(k[j]))
    e=tuple(int(j==l) for l in range(3))
    v=signed.cross(k,e);w=signed.cross(k,v)
    assert dot(k,v)==dot(k,w)==dot(v,w)==0
    H=(k2*dot(v,v),k2*dot(w,w))
    assert min(H)>0
    return k2,(v,w),H

@lru_cache(None)
def finite_modes(cuts):
    m=cuts[-1]
    return tuple((i,j,k) for i in range(-m,m+1) for j in range(-m,m+1)
                 for k in range(-m,m+1) if i or j or k)

def square(k,p,r,a):
    # a is an integer numerator for the imaginary odd reference coefficient.
    k2,kv,kh=geom(k);p2,pv,ph=geom(p)
    c=(k2-p2)*dot(a,p)
    ak=[dot(t,a) for t in kv];rk=[dot(t,r) for t in kv]
    ap=[dot(u,a) for u in pv];rp=[dot(u,r) for u in pv]
    v=0
    for i,t in enumerate(kv):
        for j,u in enumerate(pv):
            s=c*dot(t,u)+k2*ak[i]*rp[j]+p2*rk[i]*ap[j]
            v+=s*s*kh[1-i]*ph[1-j]
    return v,4*kh[0]*kh[1]*ph[0]*ph[1]

def sqrt_ceil(n,d):
    k=math.isqrt(n//d)
    return k+int(k*k*d<n)

def integer_state(state):
    L=1
    for (r,phase),v in state.items():
        if phase!=1 or not any(r) or dot(r,v):raise ValueError("not odd solenoidal reference")
        L=math.lcm(L,*(Q(x).denominator for x in v))
    a={r:tuple(int(Q(x)*L) for x in v) for (r,p),v in state.items() if any(v)}
    for r,v in a.items():
        assert a.get(tuple(-x for x in r))==tuple(-x for x in v)
    return a,L

def shell_vertex(state,cuts,check):
    """Integer outward row sums for the complete finite-incident graph."""
    a,L=integer_state(state);finite=finite_modes(cuts)
    bands={k:band(k,cuts) for k in finite}
    rows={k:[0,0,0,0] for k in finite}
    scale2=ROW_SCALE**2;L2=L*L
    edges=0
    for p in finite:
        check();bp=bands[p];pr=rows[p]
        for r,v in a.items():
            k=(p[0]+r[0],p[1]+r[1],p[2]+r[2])
            if not any(k):continue
            bk=bands.get(k,3)
            if bk!=3 and k<=p:continue
            if bp==bk==0:continue # core-core is certified separately
            num,den=square(k,p,r,v)
            if not num:continue
            z=sqrt_ceil(num*scale2,den*L2)
            pr[bk]+=z
            rows.setdefault(k,[0,0,0,0])[bp]+=z
            edges+=1
    maxima=[[0]*4 for _ in range(4)]
    diag={}
    for k,row in rows.items():
        b=bands.get(k,3)
        for j,value in enumerate(row):maxima[b][j]=max(maxima[b][j],value)
        if b in (1,2):
            key=f"mbd{b}_{dot(k,k)}"
            diag[key]=max(diag.get(key,0),row[b])
    out={k:Q(v,ROW_SCALE) for k,v in diag.items()}
    for i in range(4):
        for j in range(i+1,4):
            out[f"mbc{i}{j}"]=Q(sqrt_ceil(maxima[i][j]*maxima[j][i],1),ROW_SCALE)
    # Existing high-high analytic estimate: applies to each exterior
    # subspace, even when it is restricted to a finite annulus.
    for b in (1,2,3):
        m=cuts[b-1]+1;total=Q(0)
        for r,v in a.items():
            r2=dot(r,r)
            total+=(ns60.sqrt_upper(Q(r2))+Q(r2,m))*ns60.sqrt_upper(Q(dot(v,v),L2))
        out[f"mbh{b}"]=total
    return out,edges

def multiband_env(P,D,cuts,check):
    states=h.compact_bern_fields(P,check);seq={}
    edge_count=0
    for i,state in enumerate(states):
        check()
        row,edges=shell_vertex(state,cuts,check)
        edge_count+=edges
        if not seq:seq={k:[] for k in row}
        assert set(seq)==set(row)
        for k,v in row.items():seq[k].append(v)
        print("IRS28_SHELL_VERTEX "+json.dumps(dict(index=i,total=len(states),edges=edges,cuts=cuts)),flush=True)
    env={k:spectral.pair(spectral.with_z2(v),D) for k,v in seq.items()}
    return env,dict(shell_vertices=len(states),finite_modes=len(finite_modes(cuts)),enumerated_nonzero_edges=edge_count)

def build(P,D,R,M,cuts,check,witness=None):
    env,offsets,witness=signed.build(P,D,R,M,check,witness)
    extra,metrics=multiband_env(P,D,cuts,check)
    env.update(extra)
    return env,offsets,witness,metrics

@lru_cache(None)
def shell_keys(cuts):
    keys={1:set(),2:set()}
    for k in finite_modes(cuts):
        b=band(k,cuts)
        if b in keys:keys[b].add(dot(k,k))
    return {b:tuple(sorted(v)) for b,v in keys.items()}

def matrix(a,M,cuts,d):
    oldlow=max(a[str(ns.dot(k,k))]-d*ns.dot(k,k) for k in h.matrix_low_modes(M))
    core=min(oldlow,(1-d)*a["signed0"]+d*a["signed1"])
    diag=[core]
    for b in (1,2):
        values=shell_keys(cuts)[b]
        analytic=a[f"mbh{b}"]-d*(cuts[b-1]+1)**2
        finite=max(a[f"mbd{b}_{s}"]-d*s for s in values)
        diag.append(min(analytic,finite))
    diag.append(a["mbh3"]-d*(cuts[-1]+1)**2)
    A=[[Q(0)]*4 for _ in range(4)]
    for i in range(4):
        A[i][i]=diag[i]
        for j in range(i+1,4):
            A[i][j]=A[j][i]=a[f"mbc{i}{j}"]
            assert A[i][j]>=0
    return A

def weighted_bound(A,w):
    if len(w)!=4 or any(type(x) is not int or not 1<=x<=10**7 for x in w):raise ValueError("bad positive weight witness")
    # Collatz-Wielandt / diagonal similarity + Gershgorin. Off-diagonals
    # are nonnegative, so signed diagonal terms need not be discarded.
    return max(sum(A[i][j]*w[j] for j in range(4))/w[i] for i in range(4))

def propose_weights(A):
    a=np.asarray([[float(x) for x in row] for row in A])
    _,V=np.linalg.eigh(a)
    v=np.abs(V[:,-1]);scale=max(v)
    w=[max(1,round(float(x/scale)*10**6)) for x in v]
    ones=[1]*4
    return min((w,ones),key=lambda z:weighted_bound(A,z))

def rate_bound(a,M,cuts,d,w=None):
    A=matrix(a,M,cuts,d)
    if w is None:w=propose_weights(A)
    multi=ns61.up(weighted_bound(A,w))
    legacy=signed.rate_bound(a,M,d)[0]
    return min(multi,legacy),multi,legacy,w,A

def step(x,a,i,n,M,cuts,N,q,theta,w=None):
    if q<=x or N not in spectral.SPLITS or theta not in THETAS:return None
    B,C=spectral.constants(N);d=1-B*q
    if d<=0:return None
    spend=theta*d;diff=d-spend
    rate,multi,legacy,w,A=rate_bound(a,M,cuts,diff,w)
    rate=ns61.up(rate+C*q)
    multi=ns61.up(multi+C*q);legacy=ns61.up(legacy+C*q)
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
                reserve=str(d),diffusion=str(diff),rate=str(rate),multiband_rate=str(multi),
                legacy_rate=str(legacy),weights=w,mass=str(mass))

def choose(x,a,i,n,M,cuts,check):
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
            for theta in THETAS:
                row=step(x,a,i,n,M,cuts,N,q,theta)
                if row and (best is None or (Q(row["endpoint"]),Q(row["peak"]))<(Q(best["endpoint"]),Q(best["peak"]))):
                    best=row
    return best

def verify(env,offsets,Au,M,cuts,n,rows,check):
    if n not in spectral.GRIDS or len(rows)!=n:return None
    x=Q(0);peak=Q(0);reserve=Q(1);wins=0
    for i,a in enumerate(signed.bounds(env,offsets,n,check)):
        check();r=rows[i]
        if type(r["split"]) is not int:return None
        if step(x,a,i,n,M,cuts,r["split"],Q(r["cap"]),Q(r["theta"]),r["weights"])!=r:return None
        x=Q(r["endpoint"]);peak=max(peak,Q(r["peak"]));reserve=min(reserve,Q(r["reserve"]))
        wins+=Q(r["multiband_rate"])<Q(r["legacy_rate"])
    A=Au+spectral.constants(0)[0]*x
    if A>=Q(1,3):return None
    return dict(segments=n,peak_error_upper=str(peak),endpoint_H1_error_upper=str(x),
                endpoint_A_upper=str(A),tail_reserve=str(Q(1,3)-A),
                viscosity_reserve=str(reserve),multiband_rate_wins=wins)

def search(env,offsets,Au,M,cuts,n,check):
    x=Q(0);rows=[]
    for i,a in enumerate(signed.bounds(env,offsets,n,check)):
        check();r=choose(x,a,i,n,M,cuts,check)
        if r is None:
            rate,multi,legacy,w,A=rate_bound(a,M,cuts,Q(1))
            return None,dict(segments=n,completed=i,status="NO_LOCAL_STEP",first_failed_x=str(Q(i,n)),
                error_upper=str(x),force_h1=str(a["F"]),force_l2_squared=str(a["l2gram"]),
                multiband_rate_at_full_diffusion=str(multi),legacy_rate_at_full_diffusion=str(legacy),
                comparison_matrix=[[str(v) for v in row] for row in A],weight_witness=w,
                multiband_rate_wins=sum(Q(r["multiband_rate"])<Q(r["legacy_rate"]) for r in rows))
        x=Q(r["endpoint"]);rows.append(r)
    proof=verify(env,offsets,Au,M,cuts,n,rows,check)
    if proof is None:return None,dict(segments=n,completed=n,status="ENDPOINT_OR_REPLAY_REJECTED",error_upper=str(x))
    return dict(rows=rows,proof=proof),dict(segments=n,completed=n,status="PASS",proof=proof)

def selftest():
    # Cross-check exact block numerator against the independent projected
    # 3x3 Frobenius formula for multiple shifts and input modes.
    for r,a in (((1,0,0),(0,2,3)),((1,2,-1),(2,-1,0)),((2,-1,1),(1,3,1))):
        assert dot(r,a)==0
        for p in ((1,1,1),(-2,1,3),(3,-1,2),(4,5,-2)):
            k=tuple(x+y for x,y in zip(p,r))
            if not any(k):continue
            n,d=square(k,p,r,a)
            assert Q(n,d)==h.energy_pair_squared(k,p,r,a)
    A=[[Q(2),Q(1),Q(0),Q(0)],[Q(1),Q(2),Q(0),Q(0)],
       [Q(0),Q(0),Q(-4),Q(0)],[Q(0),Q(0),Q(0),Q(-9)]]
    assert weighted_bound(A,[1]*4)==3
    assert weighted_bound(A,propose_weights(A))==3
    assert sqrt_ceil(10,4)==2 and sqrt_ceil(16,4)==2
    # Finite cross-bound zero reference must include all shells and exterior.
    row,edges=shell_vertex({},CUTS[1],lambda:None)
    assert edges==0 and not any(row.values())
    env={k:spectral.pair([Q(0)],[Q(1)]) for k in
         ("1","2","3","lh","hl","high","scalar","force","gram","l2gram","signed0","signed1",*row)}
    env["force"]=spectral.pair([Q(1,10000)],[Q(1)])
    env["gram"]=spectral.pair([Q(1,10**8)],[Q(1)])
    env["l2gram"]=env["gram"]
    cert,report=search(env,[Q(0),Q(1)],Q(0),1,CUTS[1],16,lambda:None)
    assert cert is not None,report
    assert verify(env,[Q(0),Q(1)],Q(0),1,CUTS[1],16,cert["rows"],lambda:None)==cert["proof"]
    bad=deepcopy(cert["rows"]);bad[0]["endpoint"]="999"
    assert verify(env,[Q(0),Q(1)],Q(0),1,CUTS[1],16,bad,lambda:None) is None

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int,choices=(0,1,2),required=True)
    p.add_argument("--policy",choices=("free","jet"),required=True)
    p.add_argument("--matrix",type=int,choices=(1,2),required=True)
    p.add_argument("--artifact",type=Path,required=True)
    p.add_argument("--bridge-source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=int,default=2100)
    args=p.parse_args()
    sys.path.insert(0,str(args.bridge_source.resolve()/"research/challenges"))
    import irs22_continuous_bridge as bridge
    selftest();start=time.monotonic()
    def check():
        if time.monotonic()-start>args.seconds:raise TimeoutError("IRS28 deadline")
    args.out.mkdir(parents=True,exist_ok=True)
    raw=args.artifact.read_bytes();data=json.loads(raw)
    tasks=json.loads((ROOT/"research/challenges/DRNAS_IRS_19_TEMPORAL.json").read_text())["task"]["tasks"]
    task=tasks[args.case]
    assert data["case"]==args.case and data["policy"]==args.policy
    assert data["exact_residual_replay"] is True
    assert data["verdict"] in ("UNKNOWN","REPLAYED_SCOPED_CERTIFICATE")
    _,order,w=ns.parse(task);assert order==3
    d,n,c,coeff=(data["best_candidate"][k] for k in ("degree","limit","c","coeff"))
    M=args.matrix;cuts=CUTS[M]
    report=dict(case=args.case,policy=args.policy,matrix=M,cuts=cuts,degree=d,limit=n,c=c,
                artifact_sha256=hashlib.sha256(raw).hexdigest(),task_sha256=ns61.digest(task),
                attempts=[],verdict="UNKNOWN",registered_nhc_certificate=False,universal_regularity="UNKNOWN",
                scope="Same unforced periodic initial datum; four-band comparison with infinite tail; research certificate only.")
    def save():(args.out/"summary.json").write_text(json.dumps(report,indent=2))
    save()
    try:
        candidate=temporal.record(w,d,n,c,coeff,check)
        assert candidate["bound"]==Q(data["best_exact_upper"]),"archived bound mismatch"
        P,D,R=(candidate[k] for k in ("P","D","R"))
        Au=bridge.endpoint_A(P,D)
        env,offsets,witness,metrics=build(P,D,R,M,cuts,check)
        payload=json.dumps(witness,separators=(",",":")).encode()
        with gzip.open(args.out/"signed_matrix_witness.json.gz","wb") as f:f.write(payload)
        report.update(metrics,matrix_witness_sha256=hashlib.sha256(payload).hexdigest(),
                      matrix_proofs=sum(len(row) for row in witness))
        print("IRS28_REFERENCE "+json.dumps(report),flush=True);save()
        for grid in spectral.GRIDS:
            cert,row=search(env,offsets,Au,M,cuts,grid,check)
            report["attempts"].append(row)
            print("IRS28_BARRIER "+json.dumps(row),flush=True);save()
            if cert:
                p0,d0,r0=temporal.recipe(w,d,n,c,coeff)
                au0=bridge.endpoint_A(p0,d0);assert au0==Au
                replay,off0,_,_=build(p0,d0,r0,M,cuts,check,json.loads(payload))
                assert off0==offsets
                assert verify(replay,off0,au0,M,cuts,grid,cert["rows"],check)==cert["proof"]
                bad=deepcopy(cert["rows"]);bad[0]["endpoint"]="999"
                assert verify(replay,off0,au0,M,cuts,grid,bad,check) is None
                report["certificate"]=dict(task_sha256=ns61.digest(task),degree=d,limit=n,c=c,
                    reference=coeff,matrix=M,cuts=cuts,segments=grid,bridge=cert,witness_sha256=report["matrix_witness_sha256"])
                report["verdict"]="REPLAYED_RESEARCH_BRIDGE"
                break
    except (TimeoutError,ns.WorkLimit) as exc:
        report["attempts"].append(dict(status="LIMIT",reason=str(exc)))
    report["elapsed_s"]=time.monotonic()-start;save()
    print("IRS28_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="certificate"}),flush=True)
if __name__=="__main__":main()
