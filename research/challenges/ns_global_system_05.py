#!/usr/bin/env python3
"""Whole-field signed strain enclosure. Integer DFT, exact 3x3 PD test,
spatial interpolation remainder; no floating point is trusted in the proof."""
import argparse,json,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import ns_global_system_03 as base
import ns_global_system_04 as prior

Q=base.Q
R=1<<22
T=1<<10
PAIRS=((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))

def atan_interval(q,n=24):
    assert n%2==0
    s=sum((F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n)),F(0))
    return s,s+F(1,(2*n+1)*q**(2*n+1))
def roots(N,K):
    a,b=atan_interval(5); c,d=atan_interval(239)
    lo,hi=16*a-4*d,16*b-4*c
    p=F(314159265358979323846,10**20)
    assert p<lo<hi<p+F(1,10**20)<F(22,7)
    # Uniform trig approximation error <1/(2R), before nearest rounding.
    err=F(1,10**20)+max(F(22,7)**48/math.factorial(48),F(22,7)**49/math.factorial(49))
    assert err<F(1,2*R)
    vals=[]
    for r in range(N):
        t=F(2*(r if 2*r<=N else r-N),N)*p
        cs=sum(((-1)**j*t**(2*j)/math.factorial(2*j) for j in range(24)),F(0))
        sn=sum(((-1)**j*t**(2*j+1)/math.factorial(2*j+1) for j in range(24)),F(0))
        vals.append((math.floor(cs*R+F(1,2)),math.floor(sn*R+F(1,2))))
    arr=np.array([[vals[(k*x)%N] for x in range(N)] for k in range(-K,K+1)],dtype=np.int64)
    assert np.max(np.abs(arr))<=R
    return arr[:,:,0],arr[:,:,1]

def fourier_sums(c,ks):
    # Sum ||strain_k||_op, sum ||Hessian_k||_F, sum_j ||d_jj strain||_op.
    s=h=curv=0
    for k,v in zip(ks,c):
        kk=sum(x*x for x in k); aa=sum(int(x)**2 for x in v)
        p=base.ceil_sqrt(kk*aa)
        s+=p; h+=kk*base.ceil_sqrt(aa);curv+=kk*p
    return F(s,2*Q),F(h,Q),F(curv,2*Q)

def idft_fixed(re,cos,sin):
    im=np.zeros_like(re)
    M=cos.shape[0]
    for axis in (1,2,3):
        a=np.moveaxis(re,axis,-1)
        b=np.moveaxis(im,axis,-1)
        mx=int(np.max(np.abs(a)))+int(np.max(np.abs(b)))
        # Bound every dot product AND the sum/difference of two products.
        assert M*R*mx<2**62,"integer DFT envelope"
        ar=(a@cos-b@sin)//R
        ai=(a@sin+b@cos)//R
        re=np.moveaxis(ar,-1,axis)
        im=np.moveaxis(ai,-1,axis)
    return re

def negative_eigen_bound(grid):
    # Each entry has been rounded downward to denominator T. Test all
    # 3x3 matrices with exact signed leading principal minors (Sylvester).
    a,b,c,d,e,f=grid.reshape(6,-1)
    mx=int(np.max(np.abs(grid)))
    hi=max(1,3*mx+1);lo=0
    if mx+hi>=2**19:
        return None
    def good(j):
        aa=a+j;bb=b+j;cc=c+j
        return bool(np.all(aa>0) and np.all(aa*bb-d*d>0)
                    and np.all(aa*bb*cc+2*d*e*f-aa*f*f-bb*e*e-cc*d*d>0))
    assert good(hi)
    if good(0): return F(0)
    while hi-lo>1:
        j=(lo+hi)//2
        if good(j):hi=j
        else:lo=j
    assert good(hi)
    return F(hi,T)

def signed_strain(c,ks,K,N,table):
    M=2*K+1
    assert c.shape==(M**3,3) and c.dtype==np.int64
    assert sum(abs(int(x)) for x in c.flat)<=2**50
    w=np.array(ks,dtype=np.int64)
    assert np.all(np.sum(w*c,axis=1)==0)
    assert np.array_equal(c,-c[::-1])
    S,H,J=fourier_sums(c,ks)
    # S_hat=-(k_j b_i+k_i b_j)/(2Q), real and even for i*b sine data.
    fields=np.stack([-(w[:,j]*c[:,i]+w[:,i]*c[:,j])//(2*Q//R) for i,j in PAIRS])
    g=idft_fixed(fields.reshape(6,M,M,M),*table)
    grid=g//(R//T)
    sampled=negative_eigen_bound(grid)
    # Per-entry error: root product error <=7/R times exact coefficient l1;
    # initial coefficient rounding and each of 3 transform stages rounded.
    eps=(7*S+2*M**3+4*M*M+4*M+2)/R+F(1,T)
    # Trilinear interpolation error in operator norm, on the full torus.
    space=F(1,8)*F(44,7*N)**2*J
    certified=S if sampled is None else min(S,sampled+3*eps+space)
    assert 0<=certified<=S
    return certified,dict(sample=None if sampled is None else str(sampled),
                    entry_error=str(eps),space_error=str(space),triangle=str(S),
                    bound=str(certified))

def joint(s,h,lam):
    if lam==0:return 2*s+h
    # Largest eigenvalue of [[2s,h/(2sqrt(lam))],[h/(2sqrt(lam)),s]].
    return (3*s+prior.sqrt_up(s*s+h*h/lam))/2

def check_spatial(K,N,ks,table):
    a=base.initial(K,"shear")
    s,rec=signed_strain(a,ks,K,N,table)
    # Exact shear 16*sin(y)e_x has min strain eigenvalue -8.
    assert 8<=s<=8+F(1,2),(s,rec)
    z=np.zeros_like(a)
    b,_=signed_strain(z,ks,K,N,table)
    assert b==0
    # The exact x=0 sample is a signed rational matrix. Independently test
    # the eigen enclosure using rational leading principal minors.
    a=base.initial(K,"1")
    for c in (a,-a):
        bound,_=signed_strain(c,ks,K,N,table)
        d=[[sum((-F(int(v[i])*k[j]+int(v[j])*k[i],2*Q) for k,v in zip(ks,c)),F(0)) for j in range(3)] for i in range(3)]
        for i in range(3): d[i][i]+=bound+F(1,Q)
        aa,bb,cc=d[0][0],d[1][1],d[2][2]
        p,q,r=d[0][1],d[0][2],d[1][2]
        assert aa>0 and aa*bb-p*p>0 and aa*bb*cc+2*p*q*r-aa*r*r-bb*q*q-cc*p*p>0

def run(K,H,scale,steps,lam,N,stride,helper,out,replay):
    assert 1<=K<=10 and lam in (0,4,16,64) and 1<=H<=16384
    assert N in (24,32,48) and 1<=stride<=16
    out.mkdir(parents=True,exist_ok=True)
    ks=base.modes(K); table=roots(N,K)
    check_spatial(K,N,ks,table)
    prior.verify_helper(helper,lam)
    const=prior.constants(lam)
    B=base.initial(K,scale); x=F(0); reached=0;rows=[];failure=None
    tail=base.rms_bound(B,ks)<F(1,5)
    growth=old_growth=mass=F(0)
    anchor=None
    itr=(np.load(out/f"step_{i:04d}.npy",allow_pickle=False) for i in range(steps)) if replay else base.propose(K,H,scale,steps)
    for i,c in enumerate(itr):
        assert np.array_equal(c[0],B)
        if not replay:np.save(out/f"step_{i:04d}.npy",c,allow_pickle=False)
        m,ss=prior.mass_residual(c,K,H,lam,helper)
        if i%stride==0:
            anchor=c[0].copy()
            s_anchor,rec=signed_strain(anchor,ks,K,N,table)
            rec["anchor_index"]=i
        tri,h0,_=fourier_sums(c[0],ks)
        diff,_,_=fourier_sums(c[0]-anchor,ks)
        s0=min(tri,s_anchor+diff)
        g=joint(s0,h0,lam)/H
        for j in range(1,4):
            sj,hj,_=fourier_sums(c[j],ks)
            g+=joint(sj,hj,lam)/(H*(j+1))
        g=prior.ceilq(g)
        old=prior.growth_mass(c,ks,H,lam)
        g=min(g,old)
        chosen=prior.choose(x,m,g,F(1,H),const)
        if chosen is None:
            failure=dict(interval=i,reason="NO_ADAPTIVE_CAP_CLOSED",x=str(x),g=str(g),m=str(m),old_g=str(old))
            break
        end,peak,M,cap,d,extra,exponent=chosen
        B1=np.sum(c,axis=0,dtype=np.int64)
        U1=base.rms_bound(B1,ks)
        row=dict(i=i,t1=str(F(i+1,H)),x=str(x),m=str(m),g=str(g),old_g=str(old),
                 end=str(end),peak=str(peak),split=M,cap=str(cap),d=str(d),
                 extra_rate=str(extra),reference_H1=str(U1),s0=str(s0),
                 anchor=rec,residual_weighted_norm_squared_integer=[str(s) for s in ss])
        rows.append(row)
        reached=i+1;B=B1;x=end;growth+=g;old_growth+=old;mass+=m
        print("NS_GLOBAL_SYSTEM_05_STEP "+json.dumps(dict(i=i,t=float(F(i+1,H)),end=float(end),
             peak=float(peak),split=M,cap=float(cap),d=float(d),g=float(g),old_g=float(old),
             signed_strain=float(s0),triangle_strain=float(tri),m=float(m),reference_H1=float(U1))),flush=True)
        if U1+x<F(1,5):tail=True
        if tail and scale=="1":break
    report=dict(schema="NS_GLOBAL_SYSTEM_05",K=K,H=H,scale=scale,lambda_weight=lam,N=N,stride=stride,
        requested_steps=steps,closed_steps=reached,reached=str(F(reached,H)),error_bound_float=float(x),
        max_cap=float(max((F(r["cap"]) for r in rows),default=F(0))),
        integrated_signed_growth=float(growth),integrated_previous_growth=float(old_growth),
        growth_reduction=float(1-growth/old_growth) if old_growth else 0.,
        integrated_residual_mass=float(mass),failure=failure,small_H1_tail_proved=tail,
        datum_regularity="ANALYTIC_SUFFICIENT_BOUND_REPLAYED" if tail else "UNKNOWN",
        universal_regularity="UNKNOWN",registered_nhc_certificate=False,
        scope="Signed spatial strain plus joint H1/L2 majorant and exact residual; independent review required.",rows=rows)
    (out/"proof.json").write_text(json.dumps(report,indent=2))
    print("NS_GLOBAL_SYSTEM_05_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="rows"}),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("K","H","steps","lam","N","stride"):p.add_argument("--"+n,type=int,required=True)
    p.add_argument("--scale",required=True);p.add_argument("--helper",required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--replay",action="store_true")
    a=p.parse_args();run(a.K,a.H,a.scale,a.steps,a.lam,a.N,a.stride,a.helper,a.out,a.replay)
