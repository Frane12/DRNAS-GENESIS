#!/usr/bin/env python3
"""Hybrid exact L2, H1 and weighted matrix-cubic continuation.
Floating FFT/eigenfactor candidates are untrusted. Exact arithmetic
checks full residuals, matrix enclosure and all scalar acceptance gates."""
import argparse,json,math,subprocess
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
import numpy as np
import ns_global_system_03 as base
import ns_global_system_04 as prior
import ns_global_system_05 as signed
import ns_global_system_06 as mat
import ns_global_system_08 as old
from ns_global_system_02_exact import differential,make_b

Q=base.Q
up=prior.ceilq
sq=prior.sqrt_up

def residual(c,K,H,lam,helper):
    assert c.shape==(4,(2*K+1)**3,3) and c.dtype==np.int64
    flat=c.reshape(-1);assert sum(abs(int(v)) for v in flat)<=2**50
    p=subprocess.run([helper],input=f"{K} {H} {lam}\n"+" ".join(str(int(v)) for v in flat)+"\n",
                     text=True,capture_output=True,check=True,timeout=300)
    ss=[int(v,16) for v in p.stdout.split()]
    assert len(ss)==21 and all(x>=0 for x in ss)
    for j in range(7):
        assert ss[3*j]==ss[3*j+2]+lam*ss[3*j+1]
        assert ss[3*j+2]>=ss[3*j+1]
    def m(offset):
        return up(sum((F(base.ceil_sqrt(ss[3*j+offset]),Q**2*H*(j+1)) for j in range(7)),F(0)))
    return m(1),m(2),m(0),ss

def constants(lam):
    # GLOBAL-04 rigorously sums the low modes through 16. Beyond 16
    # use shell counts 24n^2+2, denominator >=n^2 and integral comparison.
    c=prior.constants(lam)
    for M in (24,32,48,64,96,128):
        A2=c[16][0]+26*(M-16)
        B=sq(F(24,M)+F(2,3*M**3))
        c[M]=(A2,B)
    return c

RHOS=(1,4,16,64,256,1024)
SPLITS=(0,1,2,4,8,16,24,32,48,64,96,128)

@lru_cache(maxsize=None)
def mixed_constants(lam):
    # A rigorous upper bound for sum_{0<|k|_inf<=M} 1/(|k|^2+lam+rho).
    # Upward fixed-point rounding term by term, then shell upper bounds.
    hist={}
    for k in product(range(-16,17),repeat=3):
        n=max(map(abs,k))
        if n:
            key=(n,sum(v*v for v in k))
            hist[key]=hist.get(key,0)+1
    D=2**48
    result={M:{} for M in SPLITS}
    for rho in RHOS:
        a=[0]*17
        for (n,s),count in hist.items():
            den=s+lam+rho
            a[n]+=count*((D+den-1)//den)
        total=0
        for n in range(129):
            if n<=16:
                total+=a[n]
            else:
                den=n*n+lam+rho
                total+=(24*n*n+2)*((D+den-1)//den)
            if n in result:
                result[n][rho]=F(total,D)
    return result

def low_mixed(M,lam,A2,q,L):
    # Weighted Cauchy-Schwarz with E_W<=q^2, E_L2<=L^2:
    # (sum |e_k|)^2 <= (q^2+rho L^2) sum 1/(|k|^2+lam+rho).
    count=(2*M+1)**3-1
    baseline=min(A2*q*q,count*L*L)
    options=[(baseline,0)]
    options.extend(((q*q+rho*L*L)*c,rho)
                   for rho,c in mixed_constants(lam)[M].items())
    bound,rho=min(options)
    # Round up for compact comparison, preserving the original exact bound.
    bound=min(baseline,up(bound))
    return bound,rho,baseline

def mixed_controls(lam):
    cs=mixed_constants(lam)
    assert set(cs)==set(SPLITS)
    for M in (1,2,4):
        ks=[sum(v*v for v in k) for k in product(range(-M,M+1),repeat=3) if any(k)]
        for rho in RHOS:
            exact=sum((F(1,s+lam+rho) for s in ks),F(0))
            assert cs[M][rho]>=exact
    # Independent rational amplitudes on a conjugate-symmetric pair of shells.
    for a,b in ((F(1,7),F(3,8)),(F(2),F(1,11)),(F(0),F(3,7))):
        L2=2*a*a+2*b*b
        W2=2*(1+lam)*a*a+2*(9+lam)*b*b
        for rho in RHOS:
            assert (2*a+2*b)**2 <= (W2+rho*L2)*cs[4][rho]
    for M,(A2,_) in constants(lam).items():
        for q,L in ((F(5,8),F(68,1000)),(F(1,32),F(1,1000))):
            val,_,base=low_mixed(M,lam,A2,q,L)
            assert 0<=val<=base
    if lam==0:
        A2=constants(0)[16][0]
        val,rho,base=low_mixed(16,0,A2,F(5,8),F(68,1000))
        assert rho>0 and val<base
        print("NS_GLOBAL_SYSTEM_10_MIXED_CONTROL "+json.dumps(dict(M=16,rho=rho,
              baseline=str(base),bound=str(val),ratio=float(val/base))),flush=True)

def grid_up(x,den=32):
    return F(math.ceil(x*den),den)

def cap_candidates(x):
    static=(F(1,64),F(1,32),F(1,16),F(1,10),F(1,8),F(1,5),F(1,4),
            F(1,3),F(1,2),F(3,4),F(1),F(3,2),F(2),F(3),F(4))
    higher=[q for q in static if q>x][:3]
    adaptive=[grid_up(x*r,64)+F(1,64) for r in (F(101,100),F(21,20),F(6,5))]
    return sorted(set(q for q in higher+adaptive if x<q<=4))

def choose(x,m,L,g,b,lam,h,const):
    # g>= linear rate, b>= additive Hessian*L term (zero for weighted).
    # The same routine treats lambda=0 as an unweighted H1 comparison.
    if L==0:
        return dict(end=F(0),peak=F(0),method="zero_L2",M=0,cap=F(1,16),d=F(1),extra=F(0),k=F(0),low2=F(0),a=F(0))
    best=None
    for q in cap_candidates(x):
        for M,(A2,B) in const.items():
            if B*q>=1:continue
            reserve=1-B*q
            count=(2*M+1)**3-1
            # Low frequencies: either weighted H1 or the independently
            # enclosed L2 norm. Retain the smaller squared bound.
            low2,rho,baseline_low2=low_mixed(M,lam,A2,q,L)
            for d in ((reserve,) if M==0 else (reserve/2,3*reserve/4,reserve/4)):
                extra=F(0) if M==0 else low2/(4*(reserve-d))
                opts=[]
                linear=old.linear_step(x,m+b*h,g+extra-d,h)
                if linear is not None:opts.append((*linear,"poincare",F(0),g+extra))
                a=g+extra+d*lam
                # V^2 >= W^4/L^2-lambda*W^2. Tangents are all
                # exact sufficient comparisons, not numerical optimizers.
                r=min(F(256),x/L)
                threshold=sq(a/d)
                candidates={F(1),F(2),F(4),F(8),F(16),F(32),
                            grid_up(r),grid_up(r*F(5,4)),
                            grid_up(threshold/2),grid_up(threshold),
                            grid_up(threshold*F(3,2))}
                for k in candidates:
                    if k<=0 or k>512:continue
                    z=old.tangent(x,m,a,b,d,L,k,h)
                    if z is not None:opts.append((*z,"weighted_cubic" if lam else "cubic",k,a))
                for peak,end,method,k,a0 in opts:
                    if peak>=q:continue
                    key=(end,peak,q,M,d,method,k)
                    if best is None or key<best[0]:
                        best=(key,dict(end=end,peak=peak,method=method,M=M,cap=q,d=d,
                                       extra=extra,k=k,low2=low2,a=a0,mixed_rho=rho,baseline_low2=baseline_low2))
    return None if best is None else best[1]

def controls(helper,K,N,ks,table,lam,c0,cw):
    mixed_controls(0)
    mixed_controls(lam)
    mat.check(K,N,ks,table,lam)
    old.controls(K,ks,prior.constants(0))
    # Independently reproduce exact residual norms for each weight.
    k0,h0=2,512;small=base.modes(k0)
    for scale in ("1","-1","shear"):
        c=np.zeros((4,len(small),3),dtype=np.int64);c[0]=base.initial(k0,scale)
        m0,m1,mw,ss=residual(c,k0,h0,lam,helper)
        full,_,_,_=differential(make_b(base.source(scale)),F(1))
        a=sum(sum(v*v for v in u) for u in full.values())
        b=sum(sum(y*y for y in k)*sum(v*v for v in u) for k,u in full.items())
        assert a<=F(ss[1],Q**4) and b<=F(ss[2],Q**4)
        assert b+lam*a<=F(ss[0],Q**4) and ss[3:]==[0]*18
        if scale=="shear":
            assert F(ss[0],Q**4)==128*(1+lam)
    c[0,small.index((1,0,0)),0]=1
    try:residual(c,k0,h0,lam,helper)
    except subprocess.CalledProcessError:pass
    else:raise AssertionError("invalid divergence accepted")
    # Two exact spectral moments; verify new weighted inequality and
    # the gap factorization independently of trajectory construction.
    for e1 in (F(1,5),F(2),F(7)):
        for e2 in (F(1,9),F(1),F(11)):
            L2=e1+e2;X2=e1+9*e2;Y2=e1+81*e2
            W2=X2+lam*L2;V2=Y2+lam*X2
            assert V2-W2*(W2/L2-lam)==Y2-X2*X2/L2>=0
            assert V2>=W2
    # Exact scalar comparison controls, including forced small equilibrium.
    ch=choose(F(1,32),F(1,2**20),F(1,1000),F(3),F(0),lam,F(1,1024),cw)
    assert ch is not None and ch["peak"]<ch["cap"] and ch["d"]>0
    for C in (c0,cw):
        assert all(A>=0 and B>0 for A,B in C.values())
    print("NS_GLOBAL_SYSTEM_09_CONTROLS "+json.dumps(dict(weighted_moment_identity="PASS",
          triple_residual="PASS",tampered_divergence="REJECTED",scalar_comparison="PASS")),flush=True)

def serialize(v):
    if v is None:return None
    return {k:str(x) if isinstance(x,F) else x for k,x in v.items()}

def run(K,H,scale,steps,lam,N,stride,helper,out,replay,proposal=None):
    assert 1<=K<=12 and lam in (4,16,64) and 1<=H<=16384
    assert N in (24,32,48) and 1<=stride<=32
    out.mkdir(parents=True,exist_ok=True)
    ks=base.modes(K);table=signed.roots(N,K)
    const0=constants(0);constw=constants(lam);tail_const=prior.constants(0)
    controls(helper,K,N,ks,table,lam,const0,constw)
    B=base.initial(K,scale);l=x=w=F(0)
    rows=[];reached=0;failure=None;cnt=dict(weighted_cubic=0,cubic=0,weighted_only=0,H1_only=0,both=0)
    gate=old.tail_gate(B,ks,l,x,tail_const)
    success=dict(time="0",**gate) if gate["gate"]!="UNKNOWN" else None
    anchors=points=fallbacks=0
    itr=(np.load(out/f"step_{i:04d}.npy",allow_pickle=False) for i in range(steps)) if replay else (base.propose(K,H,scale,steps) if proposal is None else proposal)
    for i,c in enumerate(itr):
        assert np.array_equal(c[0],B)
        if not replay:np.save(out/f"step_{i:04d}.npy",c,allow_pickle=False)
        m0,m1,mw,ss=residual(c,K,H,lam,helper)
        if i%stride==0:
            anchor=c[0].copy()
            gamma_anchor,_,rec=mat.coupled(anchor,ks,K,N,table,lam)
            sa=F(rec.get("signed_strain","0"))
            rec["anchor_index"]=i
            anchors+=1;points+=rec.get("exact_factor_points",0);fallbacks+=rec.get("gershgorin_points",0)
        tri,H0,_,_=mat.sums(c[0],ks)
        ds,dh,_,_=mat.sums(c[0]-anchor,ks)
        s=min(tri,sa+ds);Hess=H0
        gamma=min(signed.joint(s,H0,lam),gamma_anchor+signed.joint(ds,dh,lam))
        # Uniform bounds throughout this polynomial interval.
        for j in range(1,4):
            sj,hj,_,_=mat.sums(c[j],ks);s+=sj;Hess+=hj
            gamma+=signed.joint(sj,hj,lam)
        h=F(1,H)
        Lstep=old.linear_step(l,m0,s-1,h)
        if Lstep is None:
            failure=dict(interval=i,reason="L2_EXPONENT_TOO_LARGE");break
        Lpeak,Lend=Lstep
        U=choose(x,m1,Lpeak,2*s,Hess*Lpeak,0,h,const0)
        W=choose(w,mw,Lpeak,gamma,F(0),lam,h,constw)
        if U is None and W is None:
            failure=dict(interval=i,reason="BOTH_CAPS_NOT_CLOSED",L2_peak=str(Lpeak),H1_start=str(x),
                weighted_start=str(w),residual_H1=str(m1),residual_weighted=str(mw),
                strain=str(s),gamma=str(gamma));break
        # Each closed path establishes continuation through the interval
        # independently. Do NOT use an unsuccessful path to update any norm.
        if U and W:
            Xend=min(U["end"],W["end"]);Wend=W["end"];kind="both"
        elif U:
            Xend=U["end"];Wend=sq(Xend*Xend+lam*Lend*Lend);kind="H1_only"
        else:
            Wend=W["end"];Xend=Wend;kind="weighted_only"
        # All conversions are upper bounds on the same physical error.
        Lend=min(Lend,Xend,Wend/math.isqrt(lam))
        Wend=min(Wend,sq(Xend*Xend+lam*Lend*Lend))
        Xend=min(Xend,Wend)
        cnt[kind]+=1
        cnt["cubic"]+=int(U is not None and U["method"]=="cubic")
        cnt["weighted_cubic"]+=int(W is not None and W["method"]=="weighted_cubic")
        B1=np.sum(c,axis=0,dtype=np.int64)
        row=dict(i=i,t1=str(F(i+1,H)),L2_start=str(l),H1_start=str(x),W_start=str(w),L2_peak=str(Lpeak),
                 L2_end=str(Lend),H1_end=str(Xend),W_end=str(Wend),mode=kind,
                 unweighted=serialize(U),weighted=serialize(W),strain=str(s),gamma=str(gamma),
                 Hessian=str(Hess),residual_L2=str(m0),residual_H1=str(m1),residual_weighted=str(mw),
                 residual_norm_squared_integer=[str(z) for z in ss],anchor=rec)
        rows.append(row);reached=i+1;B=B1;l=Lend;x=Xend;w=Wend
        if reached%16==0 or reached==steps:
            g=old.tail_gate(B,ks,l,x,tail_const)
            if success is None and g["gate"]!="UNKNOWN":success=dict(time=str(F(reached,H)),**g)
        print("NS_GLOBAL_SYSTEM_09_STEP "+json.dumps(dict(i=i,t=float(F(reached,H)),L2=float(l),H1=float(x),W=float(w),
            kind=kind,unweighted=None if U is None else U["method"],weighted=None if W is None else W["method"],
            gamma=float(gamma),strain=float(s),m0=float(m0),m1=float(m1),mw=float(mw))),flush=True)
        if success and scale=="1":break
    last=old.tail_gate(B,ks,l,x,tail_const)
    if success is None and last["gate"]!="UNKNOWN":success=dict(time=str(F(reached,H)),**last)
    report=dict(schema="NS_GLOBAL_SYSTEM_09",K=K,H=H,lambda_weight=lam,N=N,stride=stride,scale=scale,
        requested_steps=steps,closed_steps=reached,reached=str(F(reached,H)),L2_error=float(l),
        H1_error=float(x),weighted_error=float(w),route_counts=cnt,anchors=anchors,
        exact_factor_points=points,gershgorin_points=fallbacks,failure=failure,initial_gate=gate,
        last_gate=last,tail_gate=success,datum_regularity="ANALYTIC_SUFFICIENT_BOUND_REPLAYED" if success else "UNKNOWN",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False,
        scope="SYSTEM-10 mixed spectral Cauchy-Schwarz plus hybrid rational full residual and independent H1/weighted matrix-cubic continuation; independent review required.",rows=rows)
    (out/"proof.json").write_text(json.dumps(report,indent=2))
    print("NS_GLOBAL_SYSTEM_09_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="rows"}),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("K","H","steps","lam","N","stride"):p.add_argument("--"+n,type=int,required=True)
    p.add_argument("--scale",required=True);p.add_argument("--helper",required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--replay",action="store_true")
    a=p.parse_args();run(a.K,a.H,a.scale,a.steps,a.lam,a.N,a.stride,a.helper,a.out,a.replay)
