#!/usr/bin/env python3
"""Exact weighted H1/L2 error tube, signed strain and adaptive dissipation.
The numerical reference is a proposal only. All accepted bounds are rational.
No universal PDE proof and no new registered NHC certificate."""
import argparse, json, math, subprocess
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import numpy as np
import ns_global_system_03 as prev
from ns_global_system_02_exact import differential, make_b

Q=prev.Q
def ceilq(x): return prev.ceil_q(x)
def sqrt_up(x):
    assert x>=0
    n=-(-x.numerator*Q*Q//x.denominator)
    return F(prev.ceil_sqrt(n),Q)
def exp_up(z):
    assert 0<=z<1
    # exp(z) <= (1-z/n)^(-n), by -log(1-y)>=y.
    n=16
    return ceilq((1-z/n)**(-n))
def constants(lam):
    splits=(0,1,2,4,8,16)
    # Sum shell bounds exactly with upward fixed-point rounding for all finite terms.
    a=[0]*17;b=[0]*17
    for k in product(range(-16,17),repeat=3):
        kk=sum(x*x for x in k)
        if kk==0: continue
        n=max(map(abs,k))
        a[n]+=-(-Q//(kk+lam))
        b[n]+=-(-Q//(kk*(kk+lam)))
    tail=F(24,16)+F(2,3*16**3)
    ans={}
    for M in splits:
        A2=F(sum(a[:M+1]),Q)
        B2=F(sum(b[M+1:]),Q)+tail
        ans[M]=(A2,sqrt_up(B2))
    return ans

def growth_mass(c,ks,H,lam):
    # 2*||S_U||op <= sum |k||a_k| for divergence-free Fourier modes,
    # since each symmetrized rank-one matrix has eigenvalues +/-|k||a|/2,0.
    # Cross Hessian coefficient is <= min(1,1/(2*sqrt(lambda))).
    root=math.isqrt(lam)
    assert root*root==lam
    factor=F(1) if lam==0 else F(1,2*root)
    g=F(0)
    for j in range(4):
        s=F(0)
        for k,a in zip(ks,c[j]):
            kk=sum(x*x for x in k); aa=sum(int(v)**2 for v in a)
            s+=prev.ceil_sqrt(kk*aa)+factor*kk*prev.ceil_sqrt(aa)
        g+=s/(Q*H*(j+1))
    return ceilq(g)
def mass_residual(c,K,H,lam,helper):
    assert c.shape==(4,(2*K+1)**3,3) and c.dtype==np.int64
    flat=c.reshape(-1)
    assert sum(abs(int(x)) for x in flat)<=(1<<50)
    msg=f"{K} {H} {lam}\n"+" ".join(str(int(x)) for x in flat)+"\n"
    p=subprocess.run([helper],input=msg,text=True,capture_output=True,check=True,timeout=240)
    ss=[int(v,16) for v in p.stdout.split()]
    assert len(ss)==7 and all(x>=0 for x in ss)
    m=sum((F(prev.ceil_sqrt(v),Q**2*H*(j+1)) for j,v in enumerate(ss)),F(0))
    return ceilq(m),ss
def verify_helper(helper,lam):
    K,H=2,512; ks=prev.modes(K)
    for scale in ("1","shear","-1"):
        c=np.zeros((4,len(ks),3),dtype=np.int64)
        c[0]=prev.initial(K,scale)
        _,ss=mass_residual(c,K,H,lam,helper)
        full,_,_,_=differential(make_b(prev.source(scale)),F(1))
        exact=sum((sum(x*x for x in k)+lam)*sum(v*v for v in a) for k,a in full.items())
        assert exact<=F(ss[0],Q**4) and ss[1:]==[0]*6
        if scale=="shear": assert F(ss[0],Q**4)==128*(1+lam)
    bad=np.zeros((4,len(ks),3),dtype=np.int64)
    bad[0,ks.index((1,0,0)),0]=1
    try: mass_residual(bad,K,H,lam,helper)
    except subprocess.CalledProcessError: pass
    else: raise AssertionError("bad divergence accepted")

def choose(x,m,g,h,const):
    caps=sorted(set([F(1,16),F(1,10),F(1,8),F(1,5),F(1,4),F(1,3),F(1,2),F(3,4),F(1),F(3,2),F(2),F(3),F(4)]))
    best=None
    for M,(A2,B) in const.items():
        for cap in caps:
            if x>=cap or B*cap>=1: continue
            reserve=1-B*cap
            d=reserve if M==0 else reserve/2
            extra=F(0) if M==0 else A2*cap*cap/(4*d)
            exponent=g+extra*h
            if exponent>=1: continue
            exp=exp_up(exponent)
            peak=ceilq((x+m)*exp)
            if peak>=cap: continue
            # Retain a positive dissipative rate by Y_lambda^2 >= W^2.
            # e^(-d h) <= 1/(1+d h).
            end=ceilq((x/(1+d*h)+m)*exp)
            candidate=(end,peak,M,cap,d,extra,exponent)
            if best is None or candidate<best: best=candidate
    return best

def run(K,H,scale,steps,lam,helper,out,replay):
    assert 1<=K<=8 and lam in (0,4,16,64) and 1<=H<=16384
    out.mkdir(parents=True,exist_ok=True)
    ks=prev.modes(K)
    verify_helper(helper,lam)
    const=constants(lam)
    B=prev.initial(K,scale); x=F(0); reached=0; rows=[]; failure=None
    tail=prev.rms_bound(B,ks)<F(1,5)
    total_growth=F(0); total_residual=F(0)
    itr=(np.load(out/f"step_{i:04d}.npy",allow_pickle=False) for i in range(steps)) if replay else prev.propose(K,H,scale,steps)
    for i,c in enumerate(itr):
        assert np.array_equal(c[0],B), "reference continuity"
        if not replay: np.save(out/f"step_{i:04d}.npy",c,allow_pickle=False)
        m,ss=mass_residual(c,K,H,lam,helper)
        g=growth_mass(c,ks,H,lam)
        chosen=choose(x,m,g,F(1,H),const)
        if chosen is None:
            failure=dict(interval=i,reason="NO_ADAPTIVE_CAP_CLOSED",x=str(x),g=str(g),m=str(m))
            break
        end,peak,M,cap,d,extra,exponent=chosen
        B1=np.sum(c,axis=0,dtype=np.int64)
        U1=prev.rms_bound(B1,ks)
        row=dict(i=i,t0=str(F(i,H)),t1=str(F(i+1,H)),x=str(x),m=str(m),g=str(g),
                 end=str(end),peak=str(peak),split=M,cap=str(cap),d=str(d),
                 extra_rate=str(extra),exponent=str(exponent),reference_H1=str(U1),
                 residual_weighted_norm_squared_integer=[str(s) for s in ss])
        rows.append(row)
        reached=i+1; B=B1; x=end; total_growth+=g; total_residual+=m
        print("NS_GLOBAL_SYSTEM_04_STEP "+json.dumps(dict(i=i,t=float(F(i+1,H)),end=float(end),peak=float(peak),
            split=M,cap=float(cap),d=float(d),m=float(m),g=float(g),reference_H1=float(U1))),flush=True)
        if U1+x<F(1,5): tail=True
        if tail and scale=="1": break
    report=dict(schema="NS_GLOBAL_SYSTEM_04",K=K,H=H,scale=scale,lambda_weight=lam,requested_steps=steps,
        closed_steps=reached,reached=str(F(reached,H)),error_bound=str(x),error_bound_float=float(x),
        max_cap=float(max((F(r["cap"]) for r in rows),default=F(0))),
        max_split=max((r["split"] for r in rows),default=0),
        integrated_linear_growth=float(total_growth),integrated_residual_mass=float(total_residual),
        failure=failure,small_H1_tail_proved=tail,
        datum_regularity="ANALYTIC_SUFFICIENT_BOUND_REPLAYED" if tail else "UNKNOWN",
        global_universal_regularity="UNKNOWN",registered_nhc_certificate=False,
        scope="Exact rational full residual and conditional weighted H1 tube; independent mathematical review still required.",
        constants={str(k):[str(a),str(b)] for k,(a,b) in const.items()},rows=rows)
    (out/"proof.json").write_text(json.dumps(report,indent=2))
    print("NS_GLOBAL_SYSTEM_04_SUMMARY "+json.dumps({k:v for k,v in report.items() if k not in ("rows","constants")}),flush=True)
    return report

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for name in ("K","H","steps","lam"): p.add_argument("--"+name,type=int,required=True)
    p.add_argument("--scale",required=True);p.add_argument("--helper",required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--replay",action="store_true")
    a=p.parse_args()
    run(a.K,a.H,a.scale,a.steps,a.lam,a.helper,a.out,a.replay)
