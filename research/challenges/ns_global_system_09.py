#!/usr/bin/env python3
"""Joint weighted energy certificates, alongside independent L2/H1 bounds.
All accepted bounds are rational; FFT is a reference proposal only."""
import argparse,json,math,subprocess
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import ns_global_system_03 as base
import ns_global_system_04 as prior
import ns_global_system_05 as signed
from ns_global_system_02_exact import differential,make_b

Q=base.Q
def up(x):return prior.ceilq(x)
def sqr(x):return prior.sqrt_up(x)
def eupper(z):
    assert z<1
    return up((1-z/16)**(-16))
def norms(c,ks):
    ss=[sum(int(v)**2 for v in a) for a in c]
    return F(base.ceil_sqrt(sum(ss)),Q),F(base.ceil_sqrt(sum(sum(y*y for y in k)*s for k,s in zip(ks,ss))),Q)

def residual(c,K,H,helper):
    assert c.shape==(4,(2*K+1)**3,3) and c.dtype==np.int64
    flat=c.reshape(-1);assert sum(abs(int(x)) for x in flat)<=2**50
    msg=f"{K} {H} 0\n"+" ".join(str(int(v)) for v in flat)+"\n"
    p=subprocess.run([helper],input=msg,text=True,capture_output=True,check=True,timeout=300)
    ss=[int(v,16) for v in p.stdout.split()]
    assert len(ss)==14 and all(x>=0 for x in ss)
    assert all(ss[j]>=ss[j+1] for j in range(0,14,2))
    m1=sum((F(base.ceil_sqrt(ss[2*j]),Q**2*H*(j+1)) for j in range(7)),F(0))
    m0=sum((F(base.ceil_sqrt(ss[2*j+1]),Q**2*H*(j+1)) for j in range(7)),F(0))
    return up(m0),up(m1),ss

def checks(helper):
    K,H=2,512;ks=base.modes(K)
    for scale in ("1","-1","shear"):
        c=np.zeros((4,len(ks),3),dtype=np.int64);c[0]=base.initial(K,scale)
        m0,m1,ss=residual(c,K,H,helper)
        f,_,_,_=differential(make_b(base.source(scale)),F(1))
        l2=sum(sum(v*v for v in a) for a in f.values())
        h1=sum(sum(x*x for x in k)*sum(v*v for v in a) for k,a in f.items())
        assert l2<=F(ss[1],Q**4) and h1<=F(ss[0],Q**4) and ss[2:]==[0]*12
        if scale=="shear":assert F(ss[0],Q**4)==F(ss[1],Q**4)==128
    c[0,ks.index((1,0,0)),0]=1
    try:residual(c,K,H,helper)
    except subprocess.CalledProcessError:pass
    else:raise AssertionError("forged divergence accepted")

def linear_step(x,m,a,h):
    # W'<=a W+f, integral f<=m. Uniform peak and endpoint.
    p=max(F(0),a*h);e=a*h
    if p>=1:return None
    ep=eupper(p);ee=eupper(e)
    return up((x+m)*ep),up(x*ee+m*ep)

def tangent(x,m,a,b,d,L,k,h):
    # f(X)=a X+b-d X^3/L^2; concavity on X>=0.
    # Tangent at r=k L gives f(X)<=-c X+B.
    c=3*d*k*k-a
    if c<=0:return None
    B=b+2*d*k**3*L
    eq=B/c
    # Exact outward enclosure of y'=B-c y at h, for either sign of x-eq.
    if x>=eq:
        y=eq+(x-eq)/(1+c*h)
    else:
        y=x+(eq-x)*min(F(1),c*h)
    peak=up(max(x,y)+m)
    end=up(y+m)
    return peak,end

def choose(x,m1,L,s,Hess,h,const):
    # L is a uniform upper bound on ||v||_2 over this interval.
    caps=(F(1,16),F(1,10),F(1,8),F(1,5),F(1,4),F(1,3),F(1,2),F(3,4),F(1),F(3,2),F(2),F(3),F(4))
    best=None
    if L==0:
        # Exact zero error throughout interval implies X=0.
        assert x==0 and m1==0
        return (F(0),F(0),0,F(1,16),F(1),F(0),"zero",F(0))
    b=Hess*L
    for M,(A2,B) in const.items():
        for cap in caps:
            if x>=cap or B*cap>=1:continue
            svis=1-B*cap;d=svis if M==0 else svis/2
            extra=F(0) if M==0 else A2*cap*cap/(4*d)
            a=2*s+extra
            # Independent baseline with Poincare, plus the Hessian forcing h*L.
            old=linear_step(x,m1+b*h,a-d,h)
            opts=[]
            if old is not None:opts.append((*old,"poincare",F(0)))
            # All k candidates are admissible if c>0; the optimum is not trusted.
            # Use exact rounded values near the current error and damping scale.
            ratio=min(F(128),x/L)
            threshold=sqr(a/d)
            candidates=set([F(1),F(2),F(4),F(8),F(16),ratio,
                            threshold/2,threshold,threshold*F(3,2),
                            max(ratio,threshold/2)])
            for k in candidates:
                if k<=0:continue
                z=tangent(x,m1,a,b,d,L,k,h)
                if z is not None:opts.append((*z,"interpolation_tangent",k))
            for peak,end,method,k in opts:
                if peak>=cap:continue
                candidate=(end,peak,M,cap,d,extra,method,k)
                if best is None or candidate<best:best=candidate
    return best


# W_lambda=X^2+lambda L^2, y=sqrt(W_lambda). All candidates use
# Y^2 >= 2*r*X^2-r^2*L^2 from ||Delta v+r v||^2>=0.
LAMBDAS=(1,4,16,64)
def joint_step(x,l,m0,m1,s,Hess,h,const,carry):
    result={}
    for lam in LAMBDAS:
        root=F(math.isqrt(lam))
        y0=min(carry.get(lam,sqr(x*x+lam*l*l)),sqr(x*x+lam*l*l))
        mass=up(m1+root*m0)
        best=None
        for M,(A2,B) in const.items():
            for cap in (F(1,16),F(1,8),F(1,4),F(1,2),F(3,4),F(1),F(3,2),F(2),F(3),F(4)):
                if y0>=cap or B*cap>=1:continue
                sv=1-B*cap;d=sv if M==0 else sv/2
                extra=F(0) if M==0 else A2*cap*cap/(4*d)
                a=2*s+extra
                # Signed 2x2 matrix in (X,sqrt(lambda)*L).
                # Its largest eigenvalue is a rigorous comparison rate.
                for r in (F(0),F(1),F(4),F(16)):
                    A=a-lam-2*d*r
                    Bq=s+d*r*r/lam
                    g=up((A+Bq+sqr((A-Bq)**2+Hess*Hess/lam))/2)
                    step=linear_step(y0,mass,g,h)
                    if step is None:continue
                    peak,end=step
                    if peak>=cap:continue
                    candidate=(end,peak,M,cap,d,extra,"joint_matrix",r,g)
                    if best is None or candidate<best:best=candidate
        if best is not None:result[lam]=best
    return result

def joint_controls():
    # Verify the spectral tangent on exact scalar modes and the
    # matrix rate using an outward square root and PSD minors.
    for k in (1,2,3,7):
        for r in (F(0),F(1),F(4),F(16)):
            assert k**4-2*r*k*k+r*r==(k*k-r)**2>=0
    for A,B,H in ((F(-3),F(2),F(4)),(F(9),F(1),F(5)),(F(-4),F(-2),F(0))):
        for lam in LAMBDAS:
            g=up((A+B+sqr((A-B)**2+H*H/lam))/2)
            assert g>=A and g>=B and (g-A)*(g-B)>=H*H/(4*lam)
    print("NS_GLOBAL_SYSTEM_09_JOINT_CONTROLS PASS",flush=True)

def tail_gate(c,ks,L,X,const):
    # Two independent forward invariant balls and a heat-mode neighborhood.
    _,U1=norms(c,ks); fullH1=U1+X
    h1_limit=1/const[0][1]
    crit_ref=F(0); strongest=None
    for i,(k,a) in enumerate(zip(ks,c)):
        kk=sum(y*y for y in k);aa=sum(int(v)**2 for v in a)
        if kk and aa:
            crit_ref+=sqr(F(aa,Q*Q*kk))
            if strongest is None or aa*strongest[0]>strongest[1]*kk:
                strongest=(kk,aa,i)
    error_crit=min(sqr(A2)*L+B*X for A2,B in const.values())
    crit=crit_ref+error_crit
    # Exact single Fourier pair V(t)=exp(-|k|^2 t)V(0), nonlinear self term zero.
    # If X_error*exp(int G)<1/B0, perturbation stays globally small.
    heat=None
    if strongest is not None:
        kk,aa,i=strongest
        rest=c.copy();rest[i]=0;rest[len(ks)-1-i]=0
        _,restH1=norms(rest,ks)
        coeff=sqr(F(aa,Q*Q))
        # int G <=2|b|(1+1/|k|)<=4|b|; e^g<=2^ceil(2g).
        exponent=math.ceil(8*coeff)
        if exponent<=1024:
            heat=(restH1+X)*(2**exponent)
    gate="UNKNOWN"
    if fullH1<h1_limit:gate="SMALL_H1_INVARIANT"
    elif crit<1:gate="CRITICAL_FOURIER_INVARIANT"
    elif heat is not None and heat<h1_limit:gate="EXACT_HEAT_MODE_NEIGHBORHOOD"
    return dict(gate=gate,H1_upper=float(fullH1),H1_limit=float(h1_limit),
        critical_Fourier_upper=float(crit),heat_amplified_error=None if heat is None else float(heat) if heat<10**100 else "large",
        exact_H1_upper=str(fullH1),exact_critical_upper=str(crit),
        exact_heat_upper=None if heat is None else str(heat))

def controls(K,ks,const):
    # Large shear belongs to a stable neighborhood despite failing small-H1.
    c=base.initial(K,"shear")
    g=tail_gate(c,ks,F(0),F(0),const)
    assert g["gate"]=="EXACT_HEAT_MODE_NEIGHBORHOOD" and g["H1_upper"]>10
    z=tail_gate(c,ks,F(1,2**100),F(1,2**100),const)
    assert z["gate"]=="EXACT_HEAT_MODE_NEIGHBORHOOD"
    a=base.initial(K,"1/256")
    assert tail_gate(a,ks,F(0),F(0),const)["gate"]=="SMALL_H1_INVARIANT"
    # A critical Fourier ball can include high-H1 fields:
    # u=A sin(3y)e_x, A=1. Its A_-1=1/3, H1=3/sqrt(2).
    if K>=3:
        u=np.zeros_like(c)
        i=ks.index((0,-3,0));u[i,0]=Q//2;u[len(ks)-1-i,0]=-Q//2
        assert tail_gate(u,ks,F(0),F(0),const)["gate"]=="CRITICAL_FOURIER_INVARIANT"
    # Cubic tangent inequality by exact polynomial factorization:
    # X^3-3r^2 X+2r^3=(X-r)^2(X+2r)>=0 for X,r>=0.
    for x in (F(0),F(1,2),F(2),F(5)):
        for r in (F(0),F(1),F(3)):
            assert x**3-3*r*r*x+2*r**3==(x-r)**2*(x+2*r)>=0
    print("NS_GLOBAL_SYSTEM_09_CONTROLS "+json.dumps(dict(large_shear=g,near_shear=z,
          tangent_identity="PASS",critical_high_H1="PASS" if K>=3 else "NOT_APPLICABLE")),flush=True)

def run(K,H,scale,steps,N,stride,helper,out,replay):
    assert 1<=K<=12 and 1<=H<=16384 and N in (24,32,48) and 1<=stride<=32
    out.mkdir(parents=True,exist_ok=True)
    ks=base.modes(K);table=signed.roots(N,K);const=prior.constants(0)
    signed.check_spatial(K,N,ks,table);checks(helper);controls(K,ks,const);joint_controls()
    B=base.initial(K,scale);l=x=F(0);rows=[];reached=0;failure=None
    gate=tail_gate(B,ks,l,x,const);last_gate=gate
    success=gate if gate["gate"]!="UNKNOWN" else None
    tangent_steps=0;joint_steps=0;carry={}
    itr=(np.load(out/f"step_{i:04d}.npy",allow_pickle=False) for i in range(steps)) if replay else base.propose(K,H,scale,steps)
    for i,c in enumerate(itr):
        assert np.array_equal(c[0],B)
        if not replay:np.save(out/f"step_{i:04d}.npy",c,allow_pickle=False)
        m0,m1,ss=residual(c,K,H,helper)
        if i%stride==0:
            anchor=c[0].copy();s_anchor,rec=signed.signed_strain(anchor,ks,K,N,table)
            rec["anchor_index"]=i
        tri,H0,_=signed.fourier_sums(c[0],ks)
        ds,_,_=signed.fourier_sums(c[0]-anchor,ks)
        s=min(tri,s_anchor+ds);Hess=H0
        # Uniform rather than integrated bounds on the higher time monomials.
        for j in range(1,4):
            sj,hj,_=signed.fourier_sums(c[j],ks);s+=sj;Hess+=hj
        h=F(1,H)
        Lstep=linear_step(l,m0,s-1,h)
        if Lstep is None:
            failure=dict(interval=i,reason="L2_EXPONENT_TOO_LARGE");break
        Lpeak,Lend=Lstep
        chosen=choose(x,m1,Lpeak,s,Hess,h,const)
        joint=joint_step(x,l,m0,m1,s,Hess,h,const,carry)
        options=[] if chosen is None else [(chosen,0)]
        options.extend((z[:8],lam) for lam,z in joint.items())
        if not options:
            failure=dict(interval=i,reason="NO_H1_CAP_CLOSED",L2_peak=str(Lpeak),
                         H1_start=str(x),residual_H1=str(m1),strain=str(s));break
        chosen,selected_lambda=min(options)
        end,peak,M,cap,d,extra,method,k=chosen
        # Each accepted joint bound also bounds X and sqrt(lambda)*L.
        for lam,z in joint.items():
            Lend=min(Lend,up(z[0]/math.isqrt(lam)))
        carry={lam:min(joint[lam][0] if lam in joint else sqr(end*end+lam*Lend*Lend),
                       sqr(end*end+lam*Lend*Lend)) for lam in LAMBDAS}
        joint_steps+=int(selected_lambda!=0)
        B1=np.sum(c,axis=0,dtype=np.int64)
        # Mean-zero Poincare allows each L2 bound to be tightened by H1.
        Lend=min(Lend,end)
        row=dict(i=i,t1=str(F(i+1,H)),L2_start=str(l),L2_peak=str(Lpeak),L2_end=str(Lend),
                 H1_start=str(x),H1_end=str(end),H1_peak=str(peak),split=M,cap=str(cap),d=str(d),
                 extra=str(extra),method=method,k=str(k),strain=str(s),hessian=str(Hess),
                 selected_lambda=selected_lambda,joint_bounds={str(lam):[str(v) for v in z] for lam,z in joint.items()},joint_carry={str(lam):str(v) for lam,v in carry.items()},
                 residual_L2_mass=str(m0),residual_H1_mass=str(m1),
                 residual_norm_squared_integer=[str(v) for v in ss],anchor=rec)
        rows.append(row);reached=i+1;B=B1;l=Lend;x=end
        tangent_steps+=int(method=="interpolation_tangent")
        if reached%8==0 or reached==steps:
            last_gate=tail_gate(B,ks,l,x,const)
            if last_gate["gate"]!="UNKNOWN" and success is None:
                success=dict(time=str(F(reached,H)),**last_gate)
        print("NS_GLOBAL_SYSTEM_09_STEP "+json.dumps(dict(i=i,t=float(F(reached,H)),L2=float(l),H1=float(x),
            H1_peak=float(peak),cap=float(cap),d=float(d),method=method,selected_lambda=selected_lambda,
            strain=float(s),m0=float(m0),m1=float(m1))),flush=True)
        if success and scale=="1":break
    last_gate=tail_gate(B,ks,l,x,const)
    if last_gate["gate"]!="UNKNOWN" and success is None:success=dict(time=str(F(reached,H)),**last_gate)
    report=dict(schema="NS_GLOBAL_SYSTEM_09",K=K,H=H,N=N,stride=stride,scale=scale,requested_steps=steps,
        closed_steps=reached,reached=str(F(reached,H)),L2_error=float(l),H1_error=float(x),
        tangent_steps=tangent_steps,joint_steps=joint_steps,failure=failure,initial_gate=gate,last_gate=last_gate,tail_gate=success,
        datum_regularity="ANALYTIC_SUFFICIENT_BOUND_REPLAYED" if success else "UNKNOWN",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False,
        scope="Exact residual, joint weighted-energy and conditional H1 interpolation tubes; invariant tail gates for the supplied datum only; independent review required.",rows=rows)
    (out/"proof.json").write_text(json.dumps(report,indent=2))
    print("NS_GLOBAL_SYSTEM_09_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="rows"}),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("K","H","steps","N","stride"):p.add_argument("--"+n,type=int,required=True)
    p.add_argument("--scale",required=True);p.add_argument("--helper",required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--replay",action="store_true")
    a=p.parse_args();run(a.K,a.H,a.scale,a.steps,a.N,a.stride,a.helper,a.out,a.replay)
