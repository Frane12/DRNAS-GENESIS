#!/usr/bin/env python3
"""NS-OSC-01. Exact planar oscillator-chain identity and 3D numerical audit.
No universal regularity claim. The chain is an invariant planar 2D3C
subclass; the nonplanar perturbation is NOT governed by the chain alone.
"""
import json,argparse
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.integrate import solve_ivp
from scipy.fft import fftn,ifftn

def exact_controls():
    # u=(U sin y,0,sum a_n sin(x+n y)), U=16 exp(-t), nu=1.
    # a'_n=U/2 (a_{n+1}-a_{n-1})-(1+n^2)a_n.
    # For W=sum (1+n^2)a_n^2, (w_n-w_{n+1})^2 <= w_n*w_{n+1}
    # because the difference of the two sides is (n(n+1)-1)^2.
    for n in range(-100,101):
        w=1+n*n;v=1+(n+1)**2
        assert w*v-(w-v)**2==(n*(n+1)-1)**2
    a={0:F(16),1:F(-16)}
    adot={n:8*(a.get(n+1,0)-a.get(n-1,0))-(1+n*n)*a.get(n,0) for n in range(-1,3)}
    E0=sum(v*v for v in a.values())/4
    Edot=sum(a[n]*adot[n] for n in a)/2
    Zdot=sum((1+n*n)*a[n]*adot[n] for n in a)/2
    assert Edot==-384 and Zdot==384
    return dict(planar_scalar_energy=str(E0),scalar_energy_derivative=str(Edot),
                scalar_enstrophy_derivative=str(Zdot),
                weighted_bound="W(t)<=W(0) exp(16(1-exp(-t))-2t)",
                scope="Analytic chain only; exact nearest-neighbor skew transfer and viscous dissipation.")

def chain(M):
    n=np.arange(-M,M+1);a=np.zeros(len(n));a[M]=16;a[M+1]=-16
    def fun(t,a):
        p=np.pad(a,1)
        return -(1+n*n)*a+8*np.exp(-t)*(p[2:]-p[:-2])
    tt=np.linspace(0,1,1001)
    s=solve_ivp(fun,(0,1),a,t_eval=tt,rtol=1e-10,atol=1e-12)
    assert s.success
    a=s.y
    E=np.sum(a*a,axis=0)/4;Z=np.sum((1+n*n)[:,None]*a*a,axis=0)/4
    flux=4*np.exp(-tt)*a[M]*a[M+1]
    crossings=np.flatnonzero(flux[1:]*flux[:-1]<0)
    return dict(M=M,energy0=float(E[0]),energy1=float(E[-1]),Z0=float(Z[0]),
        Zpeak=float(Z.max()),tpeak=float(tt[Z.argmax()]),
        flux_initial=float(flux[0]),flux_cross=tt[crossings+1].tolist(),
        energy_increases=int(np.sum(np.diff(E)>1e-9)))

def full(N,dt,T,scale=1):
    x=np.arange(N)*2*np.pi/N;X,Y,Z=np.meshgrid(x,x,x,indexing="ij")
    k=np.rint(np.fft.fftfreq(N)*N).astype(int)
    K=np.array(np.meshgrid(k,k,k,indexing="ij"));k2=np.sum(K*K,axis=0)
    mask=np.max(abs(K),axis=0)<=((N-1)//3)
    inv=np.divide(1.,k2,out=np.zeros_like(k2,dtype=float),where=k2!=0)
    axes=(1,2,3)
    def proj(h):return (h-K*np.sum(K*h,axis=0)*inv)*mask
    h=proj(fftn(scale*np.array([16*np.sin(Y)+np.sin(Z),np.zeros_like(X),
                                16*np.sin(X)-16*np.sin(X+Y)]),axes=axes,norm="forward"))
    def nonlinear(h):
        u=ifftn(h,axes=axes,norm="forward").real
        w=ifftn(1j*np.cross(K,h,axisa=0,axisb=0,axisc=0),axes=axes,norm="forward").real
        return proj(fftn(np.cross(u,w,axisa=0,axisb=0,axisc=0),axes=axes,norm="forward"))
    def rhs(h):return nonlinear(h)-k2*h
    def measure(t,h):
        n=nonlinear(h);e=np.sum(abs(h)**2,axis=0)
        tr=np.real(np.sum(h.conj()*n,axis=0))
        D=np.sum(k2*k2*e);P=np.sum(k2*tr);low=np.sum(tr[k2<=1])
        return [t,np.sum(e)/2,np.sum(k2*e)/2,P,D,P-D,low,np.sum(tr)]
    steps=round(T/dt);dt=T/steps;rows=[measure(0,h)]
    for i in range(steps):
        a=rhs(h);b=rhs(h+dt*a/2);c=rhs(h+dt*b/2);d=rhs(h+dt*c)
        h=proj(h+dt*(a+2*b+2*c+d)/6)
        if (i+1)%max(1,steps//100)==0 or i+1==steps:
            rows.append(measure((i+1)*dt,h))
    r=np.array(rows)
    cross=np.flatnonzero(r[:-1,5]*r[1:,5]<0)
    fl=np.flatnonzero(r[:-1,6]*r[1:,6]<0)
    assert np.max(abs(r[:,7]))<1e-8*max(1,abs(r[0,3]))
    assert np.all(np.diff(r[:,1])<=1e-8)
    if scale==1:
        assert np.allclose(r[0,1:7],[192.25,256.25,1024,768.5,255.5,-1024],rtol=0,atol=1e-8)
    return r,dict(N=N,dt=dt,T=T,scale=scale,initial=r[0].tolist(),
        peak=r[r[:,2].argmax()].tolist(),end=r[-1].tolist(),
        net_cross=r[cross+1,0].tolist(),flux_cross=r[fl+1,0].tolist(),
        max_nonlinear_energy_defect=float(max(abs(r[:,7]))))

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True)
    p.add_argument("--case",choices=("chain","original","reversed","strong"),required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    report=dict(exact=exact_controls(),case=a.case,universal_regularity="UNKNOWN",
        registered_nhc_certificate=False,scope="Analytic invariant subclass and finite dealiased numerical 3D proxy.")
    if a.case=="chain":
        rows=[chain(M) for M in (12,24)]
        assert abs(rows[0]["Zpeak"]-rows[1]["Zpeak"])<1e-6
        assert rows[0]["flux_cross"]==rows[1]["flux_cross"]
        report["rows"]=rows
    else:
        scale={"original":1,"reversed":-1,"strong":2}[a.case]
        rows=[]
        for N,dt in ((24,1/256),(32,1/512),(48,1/1024)):
            r,s=full(N,dt,0.35,scale)
            np.savetxt(a.out/f"trajectory_{N}.csv",r,delimiter=",",comments="",
                header="t,E,Z,P,D,net,low_shell_transfer,nonlinear_energy_defect")
            rows.append(s);print("NS_OSC_01_ROW "+json.dumps(s),flush=True)
        report["rows"]=rows
        report["fine_end_Z_difference"]=abs(rows[-1]["end"][2]-rows[-2]["end"][2])
        report["fine_peak_Z_difference"]=abs(rows[-1]["peak"][2]-rows[-2]["peak"][2])
    (a.out/"summary.json").write_text(json.dumps(report,indent=2))
    print("NS_OSC_01_SUMMARY "+json.dumps(report),flush=True)
if __name__=="__main__":main()
