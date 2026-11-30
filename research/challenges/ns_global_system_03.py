#!/usr/bin/env python3
"""Exact-arithmetic a posteriori H1 tube for finite Fourier reference.
Floating-point RK4 only proposes cubic reference coefficients. The proof
replays integer coefficients and FULL convolution, including outside modes.
No registered NHC certificate or universal regularity claim.
"""
import argparse
import json
import math
import subprocess
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import numpy as np
from ns_global_system_02_exact import differential, make_b

Q=1<<40
CAP=F(1,10)
def ceil_sqrt(n): return math.isqrt(n)+(math.isqrt(n)**2!=n)
def ceil_q(x): return F(-(-x.numerator*Q//x.denominator),Q)
def qstr(x): return str(x)
def modes(K): return list(product(range(-K,K+1),repeat=3))
def bconstant():
    # Exact cube shell count; the rest is bounded by integral of decreasing powers.
    B2=sum((F(1,sum(x*x for x in k)**2) for k in modes(8) if any(k)),F(0))
    B2+=F(24,8)+F(2,3*8**3)
    assert B2<25
    return B2
def source(scale):
    task=json.loads(Path(__file__).with_name("DRNAS_IRS_08_STRAIN.json").read_text())["task"]["tasks"][0]
    ms=task["modes"][:1] if scale=="shear" else task["modes"]
    a=F(1) if scale=="shear" else F(scale)
    return [(tuple(m["k"]),tuple(a*F(x) for x in m["amplitude"])) for m in ms]
def initial(K,scale):
    ks=modes(K); b=make_b(source(scale))
    vals=[]
    for k in ks:
        v=[F(x)*Q for x in b.get(k,(0,0,0))]
        assert all(x.denominator==1 for x in v)
        vals.append([int(x) for x in v])
    return np.array(vals,dtype=np.int64)
def rms_bound(c,ks):
    return F(ceil_sqrt(sum(sum(x*x for x in k)*sum(int(v)**2 for v in a) for k,a in zip(ks,c))),Q)
def linear_mass(c,ks,H):
    # G=2 sup|grad U|_F + sup|Hess U|_F. Fourier coefficient triangle bounds.
    g=F(0)
    for j in range(4):
        s=0
        for k,a in zip(ks,c[j]):
            kk=sum(x*x for x in k); aa=sum(int(v)**2 for v in a)
            s+=2*ceil_sqrt(kk*aa)+kk*ceil_sqrt(aa)
        g+=F(s,Q*H*(j+1))
    return g
def exact_residual(c,K,H,helper):
    assert c.shape==(4,(2*K+1)**3,3) and c.dtype==np.int64
    flat=c.reshape(-1)
    assert sum(abs(int(x)) for x in flat)<=(1<<50)
    msg=f"{K} {H}\n"+" ".join(str(int(x)) for x in flat)+"\n"
    p=subprocess.run([helper],input=msg,text=True,capture_output=True,check=True,timeout=180)
    ss=[int(v,16) for v in p.stdout.split()]
    assert len(ss)==7 and all(x>=0 for x in ss)
    mass=sum((F(ceil_sqrt(v),Q**2*H*(j+1)) for j,v in enumerate(ss)),F(0))
    return mass,ss
def check_helper(helper):
    K,H=2,512
    ks=modes(K)
    for scale in ("1","shear","-1"):
        c=np.zeros((4,len(ks),3),dtype=np.int64)
        c[0]=initial(K,scale)
        _,ss=exact_residual(c,K,H,helper)
        b=make_b(source(scale)); full,_,_,_=differential(b,F(1))
        exact=sum(sum(x*x for x in k)*sum(v*v for v in a) for k,a in full.items())
        assert exact<=F(ss[0],Q**4)
        assert ss[1:]==[0]*6
        if scale=="shear": assert F(ss[0],Q**4)==128
    bad=np.zeros((4,len(ks),3),dtype=np.int64)
    bad[0,ks.index((1,0,0)),0]=1
    try: exact_residual(bad,K,H,helper)
    except subprocess.CalledProcessError: pass
    else: raise AssertionError("invalid reference accepted")
def propose(K,H,scale,steps):
    # A finite Galerkin path is only a source of candidate reference coefficients.
    N=3*K+1
    f=np.fft.fftfreq(N)*N
    k=np.rint(np.array(np.meshgrid(f,f,f,indexing="ij"))).astype(np.int64)
    k2=np.sum(k*k,axis=0)
    inv=np.zeros_like(k2,dtype=float)
    np.divide(1,k2,out=inv,where=k2!=0)
    mask=np.max(abs(k),axis=0)<=K
    ax=(1,2,3); ks=modes(K)
    idx=tuple(np.array(ks).T%N)
    def proj(h):
        return (h-k*(np.sum(k*h,axis=0)*inv))*mask
    def rhs(h):
        u=np.fft.ifftn(h,axes=ax,norm="forward").real
        w=np.fft.ifftn(1j*np.cross(k,h,axisa=0,axisb=0,axisc=0),axes=ax,norm="forward").real
        n=np.fft.fftn(np.cross(u,w,axisa=0,axisb=0,axisc=0),axes=ax,norm="forward")
        return proj(n)-k2*h
    def quant(h):
        raw=h[(slice(None),*idx)].imag.T
        a=np.zeros((len(ks),3),np.int64)
        for i,w in enumerate(ks):
            if w<tuple(-x for x in w):
                kk=sum(x*x for x in w)
                ww=np.array(w,dtype=np.int64)
                # exact projection in integer lattice; negative partner imposed.
                z=np.rint(raw[i]*Q/kk).astype(np.int64)
                a[i]=kk*z-ww*np.dot(ww,z)
                a[len(ks)-1-i]=-a[i]
        return a
    B=initial(K,scale)
    h=np.zeros((3,N,N,N),complex); h[(slice(None),*idx)]=1j*B.T/Q
    dt=1/(H*4)
    for _ in range(steps):
        d0=quant(rhs(h)/H)
        for sub in range(4):
            a=rhs(h);b=rhs(h+dt*a/2);c=rhs(h+dt*b/2);d=rhs(h+dt*c)
            h=proj(h+dt*(a+2*b+2*c+d)/6)
        B1=quant(h);d1=quant(rhs(h)/H)
        delta=B1-B
        c=np.array([B,d0,3*delta-2*d0-d1,-2*delta+d0+d1],dtype=np.int64)
        yield c
        B=B1
def run(K,H,scale,steps,helper,out,replay):
    out.mkdir(parents=True,exist_ok=True)
    ks=modes(K)
    B=initial(K,scale)
    x=F(0);rows=[];accum=F(0);reached=0;tail=False;failure=None
    B2=bconstant()
    check_helper(helper)
    if rms_bound(B,ks)<F(1,5):
        # Direct H1 dissipation inequality on the exact initial datum.
        tail=True
    iterator=(np.load(out/f"step_{i:04d}.npy",allow_pickle=False) for i in range(steps)) if replay else propose(K,H,scale,steps)
    for i,c in enumerate(iterator):
        assert np.array_equal(c[0],B), "reference discontinuity"
        if not replay: np.save(out/f"step_{i:04d}.npy",c,allow_pickle=False)
        mass,ss=exact_residual(c,K,H,helper)
        g=linear_mass(c,ks,H)
        if g>=1:
            failure={"interval":i,"reason":"G_MASS_AT_LEAST_ONE","g":str(g)}
            break
        peak=ceil_q((x+mass)/(1-g))
        B1=np.sum(c,axis=0,dtype=np.int64)
        endnorm=rms_bound(B1,ks)
        row=dict(i=i,t0=str(F(i,H)),t1=str(F(i+1,H)),error_start=str(x),
                 residual_mass=str(mass),growth_mass=str(g),error_peak=str(peak),
                 reference_end_H1_upper=str(endnorm),residual_norm_squared_integer=[str(s) for s in ss],
                 closed=peak<CAP)
        rows.append(row)
        print("NS_GLOBAL_SYSTEM_03_STEP "+json.dumps({**row,"error_peak_float":float(peak),"residual_mass_float":float(mass),"growth_mass_float":float(g)}),flush=True)
        if peak>=CAP:
            failure={"interval":i,"reason":"H1_CAP_NOT_CLOSED","peak":str(peak)}
            break
        x=peak;B=B1;reached=i+1;accum+=g
        if endnorm+x<F(1,5):
            tail=True
            if scale!="shear" and F(scale)==1: break
    report=dict(schema="NS_GLOBAL_SYSTEM_03",K=K,H=H,scale=scale,requested_steps=steps,
        closed_steps=reached,reached=str(F(reached,H)),error_bound=str(x),error_bound_float=float(x),
        accumulated_linear_growth_bound=str(accum),cap=str(CAP),B2_upper=str(B2),
        failure=failure,small_H1_tail_proved=tail,
        datum_regularity="ANALYTIC_SUFFICIENT_BOUND_REPLAYED" if tail else "UNKNOWN",
        global_universal_regularity="UNKNOWN",registered_nhc_certificate=False,
        scope="Analytic H1 tube inequality plus exact rational full residual bounds for this datum; not independent peer review or an NHC certificate.",
        rows=rows)
    (out/"proof.json").write_text(json.dumps(report,indent=2))
    print("NS_GLOBAL_SYSTEM_03_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="rows"}),flush=True)
    return report
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--K",type=int,required=True)
    p.add_argument("--H",type=int,required=True)
    p.add_argument("--scale",required=True)
    p.add_argument("--steps",type=int,required=True)
    p.add_argument("--helper",required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--replay",action="store_true")
    a=p.parse_args()
    assert 1<=a.K<=6 and 1<=a.H<=16384 and a.steps>0
    run(a.K,a.H,a.scale,a.steps,a.helper,a.out,a.replay)
