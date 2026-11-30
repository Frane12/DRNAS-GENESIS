#!/usr/bin/env python3
"""Exploratory time evolution of the full coupled Fourier-Galerkin system.
2/3 dealiased, RK4. No validated PDE error bound; never a global certificate."""
from pathlib import Path
import json
from fractions import Fraction
import argparse
import numpy as np

def run(N,scale,dt,T):
    k0=np.fft.fftfreq(N)*N
    k=np.array(np.meshgrid(k0,k0,k0,indexing="ij"))
    k2=np.sum(k*k,axis=0)
    inv=np.zeros_like(k2)
    np.divide(1,k2,out=inv,where=k2!=0)
    kn=np.max(np.abs(k),axis=0)
    Kmax=(N-1)//3
    mask=(kn<=Kmax)
    ax=(1,2,3)
    def fft(x): return np.fft.fftn(x,axes=ax,norm="forward")
    def ifft(x): return np.fft.ifftn(x,axes=ax,norm="forward").real
    def curl(h): return 1j*np.cross(k,h,axisa=0,axisb=0,axisc=0)
    def project(h): return (h-k*(np.sum(k*h,axis=0)*inv))*mask
    def rhs(h):
        u=ifft(h)
        w=ifft(curl(h))
        rot=fft(np.cross(u,w,axisa=0,axisb=0,axisc=0))
        return project(rot)-k2*h
    h=np.zeros((3,N,N,N),complex)
    data=json.loads(Path(__file__).with_name("DRNAS_IRS_08_STRAIN.json").read_text())["task"]["tasks"][0]["modes"]
    if scale=="shear":
        data=data[:1]
        amp=1.
    else:
        amp=float(Fraction(scale))
    for m in data:
        p=np.array(m["k"])
        a=np.array([float(Fraction(x)) for x in m["amplitude"]])*amp
        h[(slice(None),*tuple(p%N))]+=-.5j*a
        h[(slice(None),*tuple(-p%N))]+=.5j*a
    h=project(h)
    h[:,0,0,0]=0
    def sample(h,t):
        wh=curl(h)
        w=ifft(wh)
        E=float(.5*np.sum(abs(h)**2))
        Z=float(.5*np.sum(abs(wh)**2))
        D=float(np.sum(k2* np.sum(abs(wh)**2,axis=0)))
        def p_of(H):
            # omega_i S_ij omega_j = omega_i (partial_j u_i) omega_j.
            sw=np.zeros_like(w)
            for j in range(3):
                sw+=ifft(1j*k[j]*H)*w[j]
            return float(np.mean(np.sum(w*sw,axis=0)))
        P=p_of(h)
        # Numerically compare vorticity stretching and energy balances with projected RHS.
        f=rhs(h)
        er=float(np.real(np.vdot(h,f)))
        zr=float(np.real(np.vdot(wh,curl(f))))
        splits=[]
        for K in (0,1,2,4,6):
            if K>Kmax: continue
            low=p_of(h*(kn<=K)) if K else 0.
            high=P-low
            C=np.sqrt((2*K+1)**3*K*(K+1))
            splits.append(dict(K=K,low=low,high=high,reserve=D-high,
                         signed_high=(high-D)/Z,positive_deficit=max(0.,high-D)/Z,
                         low_bound=2*C*np.sqrt(2*E)))
        q=(P-D)/Z
        return dict(t=t,E=E,Z=Z,P=P,D=D,q=q,energy_residual=er+2*Z,enstrophy_residual=zr-(P-D),splits=splits,
                    divergence_max=float(np.max(abs(np.sum(k*h,axis=0)))))
    steps=round(T/dt)
    assert abs(steps*dt-T)<1e-12
    every=max(1,round((1/128)/dt))
    rows=[sample(h,0.)]
    for i in range(steps):
        a=rhs(h); b=rhs(h+.5*dt*a); c=rhs(h+.5*dt*b); d=rhs(h+dt*c)
        h=project(h+dt/6*(a+2*b+2*c+d))
        if (i+1)%every==0 or i+1==steps:
            rows.append(sample(h,(i+1)*dt))
    t=np.array([r["t"] for r in rows])
    q=np.array([r["q"] for r in rows])
    z=np.array([r["Z"] for r in rows])
    e=np.array([r["E"] for r in rows])
    intq=float(np.trapezoid(q,t))
    logratio=float(np.log(z[-1]/z[0]))
    split_integrals=[]
    for j,s in enumerate(rows[0]["splits"]):
        vals=[r["splits"][j] for r in rows]
        integ=lambda key:float(np.trapezoid([v[key] for v in vals],t))
        split_integrals.append(dict(K=s["K"],signed_high=integ("signed_high"),
                      positive_deficit=integ("positive_deficit"),low_bound=integ("low_bound")))
    # This minimum uses only current observed states; not an a priori adaptive rule.
    adaptive=float(np.trapezoid([min(s["low_bound"]+s["positive_deficit"] for s in r["splits"]) for r in rows],t))
    report=dict(N=N,scale=scale,dt=dt,T=T,Kmax=Kmax,peak_Z=float(max(z)),peak_time=float(t[np.argmax(z)]),
                end_Z=float(z[-1]),end_E=float(e[-1]),initial_q=float(q[0]),peak_q=float(max(q)),
                integrated_q=intq,integrated_positive_q=float(np.trapezoid(np.maximum(q,0),t)),
                log_Z_ratio=logratio,log_quadrature_error=abs(intq-logratio),
                energy_integral_error=abs(float(e[-1]-e[0]+2*np.trapezoid(z,t))),
                maximum_energy_rate_residual=max(abs(r["energy_residual"]) for r in rows),
                maximum_enstrophy_rate_residual=max(abs(r["enstrophy_residual"]) for r in rows),
                maximum_divergence=max(r["divergence_max"] for r in rows),
                split_integrals=split_integrals,observed_adaptive_exponent=adaptive,
                status="NUMERICAL_RESEARCH_ONLY",global_regularity="UNKNOWN",rows=rows)
    if not np.isfinite(z).all() or not np.isfinite(e).all(): raise ValueError("nonfinite trajectory")
    if scale=="shear":
        exact=64*np.exp(-2*T)
        report["shear_exact_end_Z"]=float(exact)
        report["shear_error"]=abs(z[-1]-exact)
        assert report["shear_error"]<1e-5
    return report

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--N",type=int,required=True);p.add_argument("--scale",required=True)
    p.add_argument("--dt",type=float,required=True);p.add_argument("--T",type=float,default=.5)
    p.add_argument("--out",required=True)
    a=p.parse_args()
    r=run(a.N,a.scale,a.dt,a.T)
    Path(a.out).parent.mkdir(parents=True,exist_ok=True)
    Path(a.out).write_text(json.dumps(r,indent=2,allow_nan=False))
    print("NS_GLOBAL_SYSTEM_02 "+json.dumps({k:v for k,v in r.items() if k!="rows"},allow_nan=False),flush=True)
