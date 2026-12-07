#!/usr/bin/env python3
"""Exploratory paired finite-box phase diagnostics; NOT a whole-space certificate."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from scipy.special import erf

def require(ok, message):
    if not ok:
        raise AssertionError(message)

class Solver:
    def __init__(self,n,half,amp):
        self.n,self.half,self.amp=n,half,amp
        self.dx=2*half/n
        self.dv=self.dx**3
        axis=np.arange(n)*self.dx-half
        x,y,z=np.meshgrid(axis,axis,axis,indexing="ij")
        self.x=np.stack([x,y,z])
        self.rad=np.sqrt(x*x+y*y+z*z)
        self.ball=self.rad<1.5
        self.unit=np.divide(self.x,self.rad,out=np.zeros_like(self.x),where=self.rad>0)
        self.bins=np.floor(self.rad[self.ball]/0.1).astype(int)
        self.count=np.bincount(self.bins,minlength=15)
        kx=2*np.pi*np.fft.fftfreq(n,d=self.dx)
        kz=2*np.pi*np.fft.rfftfreq(n,d=self.dx)
        self.k=np.stack(np.broadcast_arrays(kx[:,None,None],kx[None,:,None],kz[None,None,:]))
        self.k2=np.sum(self.k*self.k,axis=0)
        self.inv=np.divide(1.,self.k2,out=np.zeros_like(self.k2),where=self.k2>0)
        modes=np.stack(np.broadcast_arrays(np.fft.fftfreq(n)[:,None,None]*n,np.fft.fftfreq(n)[None,:,None]*n,np.fft.rfftfreq(n)[None,None,:]*n))
        self.mask=np.max(np.abs(modes),axis=0)<n/3
        q=self.rad**2
        b=np.maximum(1-q,0)**6
        db=-6*np.maximum(1-q,0)**5
        f=b+2*q*db/3
        g=-2*db/3
        ax=self.x*np.array([-.5,-.5,1.])[:,None,None,None]
        h=np.sum(ax*self.x,axis=0)
        self.v=self.project(self.fft(amp*(f*ax+g*h*self.x)))
    def fft(self,a):
        return np.fft.rfftn(a,axes=(-3,-2,-1))
    def ifft(self,a):
        return np.fft.irfftn(a,s=(self.n,)*3,axes=(-3,-2,-1))
    def project(self,h):
        h=h*self.mask
        return h-self.k*(np.sum(self.k*h,axis=0)*self.inv)
    def cross(self,v,w):
        return np.cross(v,w,axisa=0,axisb=0,axisc=0)
    def state(self,h):
        v=self.ifft(h)
        vort=self.ifft(1j*self.cross(self.k,h))
        raw=self.fft(self.cross(v,vort))*self.mask
        return v,raw
    def rhs(self,h):
        _,raw=self.state(h)
        return self.project(raw)
    def step(self,dt):
        # Strang splitting, exact heat half-steps and SSPRK3 projected nonlinearity.
        heat=np.exp(-dt*self.k2/2)
        a=self.v*heat
        b=a+dt*self.rhs(a)
        c=.75*a+.25*(b+dt*self.rhs(b))
        d=a/3+2*(c+dt*self.rhs(c))/3
        self.v=self.project(d*heat)
    def diagnostic(self,t):
        tau=1-t
        v,raw=self.state(self.v)
        # Rotational form: Delta B = div(u x omega), B=p+|u|^2/2, zero mean.
        divraw=1j*np.sum(self.k*raw,axis=0)
        bhat=-divraw*self.inv
        B=self.ifft(bhat)
        pressure_residual=float(np.linalg.norm(-self.k2*bhat-divraw)/(np.linalg.norm(divraw)+1e-300))
        div_rel=float(np.linalg.norm(np.sum(self.k*self.v,axis=0))/(np.linalg.norm(self.k*self.v)+1e-300))
        require(div_rel<1e-10 and pressure_residual<1e-10,"spectral divergence or pressure residual")
        vr=np.sum(v*self.unit,axis=0)[self.ball]
        speed2=np.sum(v*v,axis=0)
        Bball=B[self.ball]
        avg=np.divide(np.bincount(self.bins,weights=Bball,minlength=15),self.count,out=np.zeros(15),where=self.count>0)
        dev=Bball-avg[self.bins]
        r=self.rad[self.ball]/math.sqrt(tau)
        W1=np.divide(erf(r/2),r,out=np.full_like(r,1/math.sqrt(math.pi)),where=r>0)
        W2=1/(2+r*r)
        dW1=np.divide(r*np.exp(-r*r/4)/math.sqrt(math.pi)-erf(r/2),r*r,out=np.zeros_like(r),where=r>0)
        dW=dW1-2*r/(2+r*r)**2
        H2=.5*self.dv*np.sum(W2*speed2[self.ball])/math.sqrt(tau)
        R=self.dv*np.sum(W2*vr*vr)/math.sqrt(tau)
        A=self.dv*np.sum(dW*dW*dev*dev/W2)*math.sqrt(tau)
        F=self.dv*np.sum(dW*dev*vr)
        rawF=self.dv*np.sum(dW*Bball*vr)
        gamma=R/(2*H2) if H2>0 else 0
        chi=max(F,0)/math.sqrt(R*A) if R*A>0 else 0
        require(0<=gamma<=1+1e-12 and 0<=chi<=1+1e-12,"Cauchy bounds")
        require(F<=H2/4+2*gamma*chi*chi*A+1e-10*max(1,abs(F)),"Young bound")
        grad2=np.zeros_like(self.rad)
        for j in range(3):
            grad=self.ifft(1j*self.k[j]*self.v)
            grad2+=np.sum(grad*grad,axis=0)
        J=self.dv*np.sum((W1+W2)*grad2[self.ball])*math.sqrt(tau)
        energy=.5*self.dv*np.sum(speed2)
        return dict(t=t,s=-math.log(tau),energy=float(energy),H2=float(H2),J=float(J),
                    gamma=float(gamma),chi=float(chi),A=float(A),F=float(F),raw_F=float(rawF),
                    phase_budget=float(gamma*chi*chi*A),divergence_relative=div_rel,
                    pressure_poisson_relative=pressure_residual)
    def run(self,end):
        t=0.; series=[self.diagnostic(t)]
        steps=0
        for target in np.linspace(0,end,9)[1:]:
            while t<target-1e-14:
                vmax=float(np.sqrt(np.max(np.sum(self.ifft(self.v)**2,axis=0))))
                dt=min(.0005,.15*self.dx/max(vmax,1e-12),target-t)
                self.step(dt); t+=dt; steps+=1
                require(steps<10000,"bounded pilot step budget")
            series.append(self.diagnostic(float(target)))
        tseries=np.array([r["s"] for r in series])
        budget=float(np.trapezoid([r["phase_budget"] for r in series],tseries))
        flux=float(np.trapezoid([r["F"] for r in series],tseries))
        # Deliberately report, not certify, any numerical energy drift.
        return dict(scope="T3_FINITE_BOX_EMPIRICAL_ONLY",n=self.n,halfwidth=self.half,
                    dx=self.dx,amplitude=self.amp,nu=1,T_similarity=1,t_end=end,
                    steps=steps,phase_integral=budget,signed_flux_integral=flux,
                    max_energy_increase=max(0.,max(b["energy"]-a["energy"] for a,b in zip(series,series[1:]))),
                    series=series,universal_regularity="UNKNOWN")

def aggregate(root,out):
    rows=[json.loads(p.read_text()) for p in root.rglob("summary.json")]
    pairs={(r["amplitude"],r["n"],r["halfwidth"]):r for r in rows}
    expected={(a,n,h) for a in (-300,-100,100,300) for n,h in ((32,2),(48,2),(72,3))}
    require(set(pairs)==expected and len(rows)==len(expected),"complete distinct matrix")
    comparisons=[]
    for a in (-300,-100,100,300):
        b,c,d=(pairs[a,n,h] for n,h in ((32,2),(48,2),(72,3)))
        entry=dict(amplitude=a)
        for field in ("phase_integral","signed_flux_integral"):
            v=[x[field] for x in (b,c,d)]
            entry[field]=dict(values=v,resolution_difference=v[1]-v[0],matched_dx_box_difference=v[2]-v[1])
        entry["initial_F"]=[x["series"][0]["F"] for x in (b,c,d)]
        entry["final_chi"]=[x["series"][-1]["chi"] for x in (b,c,d)]
        comparisons.append(entry)
    result=dict(scope="T3_FINITE_BOX_EMPIRICAL_ONLY",cases=len(rows),comparisons=comparisons,
                statement="finite-time paired diagnostics, no continuum certification, no infinite-time inference",
                universal_regularity="UNKNOWN")
    out.mkdir(parents=True,exist_ok=False)
    (out/"aggregate.json").write_text(json.dumps(result,indent=2)+"\n")
    print("NS_PHASE_LOCK01_PAIRED",json.dumps(result,sort_keys=True))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--aggregate",type=Path)
    p.add_argument("--n",type=int,default=32)
    p.add_argument("--halfwidth",type=float,default=2)
    p.add_argument("--amplitude",type=int,default=-100)
    p.add_argument("--end",type=float,default=.01)
    a=p.parse_args()
    if a.aggregate:
        aggregate(a.aggregate,a.out);return
    require(a.n%2==0 and a.halfwidth>1.5 and 0<a.end<1,"pilot configuration")
    result=Solver(a.n,a.halfwidth,a.amplitude).run(a.end)
    a.out.mkdir(parents=True,exist_ok=False)
    (a.out/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print("NS_PHASE_LOCK01_EMPIRICAL",json.dumps({k:v for k,v in result.items() if k!="series"},sort_keys=True))

if __name__=="__main__":main()
