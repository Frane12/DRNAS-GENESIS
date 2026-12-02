#!/usr/bin/env python3
"""NS-FB: unforced periodic incompressible 3D Navier-Stokes, numerical only.
Fourier Galerkin (strict 2/3 cut), RK4, sampled grid maxima, no proof certificates.
"""
import argparse, json, math
from pathlib import Path
import numpy as np
from scipy.fft import rfftn, irfftn

AX=(-3,-2,-1)
def cross(a,b):
    return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def encode(x):
    if isinstance(x,np.generic): return x.item()
    raise TypeError(type(x).__name__)
def dump(path,x):
    path.write_text(json.dumps(x,default=encode,allow_nan=False,indent=2))
class NS:
    def __init__(self,n,nu):
        self.n=n; self.nu=nu
        k=np.rint(np.fft.fftfreq(n)*n)
        l=np.rint(np.fft.rfftfreq(n)*n)
        self.k=(k[:,None,None],k[None,:,None],l[None,None,:])
        self.a=sum(q*q for q in self.k)
        self.cut=(n-1)//3
        self.mask=np.logical_and.reduce([np.broadcast_to(abs(q)<=self.cut,self.a.shape) for q in self.k])
        self.tail=(np.maximum(np.maximum(abs(self.k[0]),abs(self.k[1])),abs(self.k[2]))>2*self.cut/3)&self.mask
        self.inv=np.divide(1.,self.a,out=np.zeros_like(self.a),where=self.a!=0)
        self.wt=np.ones(len(l));self.wt[1:]=2
        if n%2==0:self.wt[-1]=1
    def fft(self,x): return rfftn(x,axes=AX,norm="forward",workers=1)
    def real(self,h): return irfftn(h,s=(self.n,)*3,axes=AX,norm="forward",workers=1)
    def dot(self,a,b):return float(np.sum((a.conj()*b).real*self.wt))
    def proj(self,h):
        d=sum(q*h[j] for j,q in enumerate(self.k))*self.inv
        h=np.array([h[j]-q*d for j,q in enumerate(self.k)])*self.mask
        h[:,0,0,0]=0
        return h
    def curl(self,h):
        k=self.k
        return 1j*np.array([k[1]*h[2]-k[2]*h[1],k[2]*h[0]-k[0]*h[2],k[0]*h[1]-k[1]*h[0]])
    def initial(self,case,seed):
        x,y,z=np.meshgrid(*([2*np.pi*np.arange(self.n)/self.n]*3),indexing="ij")
        if case=="tg":u=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),np.zeros_like(x)])
        elif case=="cyclic":u=np.array([np.sin(z),np.sin(x),np.sin(y)])
        elif case=="shear":u=np.array([np.sin(y),np.zeros_like(x),np.zeros_like(x)])
        else:
            # Deterministic continuum trigonometric polynomial, same modes and seed at every N.
            rng=np.random.default_rng(seed)
            u=np.zeros((3,self.n,self.n,self.n))
            for i in range(24):
                k=rng.integers(-3,4,3)
                if not np.any(k):k[0]=1
                a=rng.normal(size=3);a-=k*np.dot(k,a)/np.dot(k,k)
                p=rng.uniform(0,2*np.pi)
                if case!="phase":p=0.
                u+=a[:,None,None,None]*np.sin(k[0]*x+k[1]*y+k[2]*z+p)
        h=self.proj(self.fft(u))
        # Phase and coherent ensembles have the same energy as TG.
        if case in ("phase","coherent"): h*=math.sqrt(.25/self.dot(h,h))
        return h
    def rhs(self,h):
        u=self.real(h);w=self.real(self.curl(h))
        b=self.proj(self.fft(cross(u,w)))
        E=.5*self.dot(h,h);Z=.5*self.dot(h,self.a*h)
        P=self.dot(self.a*h,b);D=self.nu*self.dot(self.a*h,self.a*h)
        return b-self.nu*self.a*h,np.array([2*self.nu*Z,P,D,self.dot(h,b)]),float(np.max(np.sqrt(np.sum(u*u,axis=0))))
    def diag(self,h,t):
        u=self.real(h);wh=self.curl(h);w=self.real(wh)
        w2=np.sum(w*w,axis=0);m2=float(w2.max())
        if m2<=0:raise ValueError("zero vorticity")
        # At grid maxima: include all numerically tied maxima, select highest net rate.
        ids=np.where(w2>=m2*(1-1e-10))
        ww=w[(slice(None),)+ids];uu=u[(slice(None),)+ids]
        v2=np.sum(ww*ww,axis=0)
        alpha=np.zeros_like(v2);dir2=np.zeros_like(v2);adv=np.zeros_like(v2)
        Pfield=np.zeros_like(w2)
        for j,k in enumerate(self.k):
            gu=self.real(1j*k*h)
            Pfield+=w[j]*np.sum(w*gu,axis=0)
            alpha+=ww[j]*np.sum(ww*gu[(slice(None),)+ids],axis=0)/v2
            gw=self.real(1j*k*wh)[(slice(None),)+ids]
            radial=np.sum(ww*gw,axis=0)
            dir2+=(np.sum(gw*gw,axis=0)-radial**2/v2)/v2
            adv-=uu[j]*radial/v2
        lap=self.real(-self.a*wh)[(slice(None),)+ids]
        kappa=-np.sum(ww*lap,axis=0)/v2
        g=alpha-self.nu*kappa
        i=int(np.argmax(g))
        E=.5*self.dot(h,h);Z=.5*self.dot(h,self.a*h)
        P=float(np.mean(Pfield));D=self.nu*self.dot(h,self.a*self.a*h)
        # Independent spectral production, using rotational form.
        _,b,_=self.rhs(h)
        # Orthonormal strain eigenvectors at the selected point.
        ij=tuple(int(a[i]) for a in ids)
        J=np.column_stack([self.real(1j*k*h)[(slice(None),)+ij] for k in self.k])
        eig,V=np.linalg.eigh((J+J.T)/2)
        alignment=(V.T@ww[:,i]/math.sqrt(v2[i]))**2
        return dict(t=t,M=math.sqrt(m2),E=E,Z=Z,P=P,Pplus=float(np.maximum(Pfield,0).mean()),
          Pminus=float(np.maximum(-Pfield,0).mean()),D=D,
          production_error=abs(P-b[1])/max(1.,abs(P),D),
          tail=self.dot(h,self.a*h*self.tail)/(2*Z),
          div_relative=math.sqrt(self.dot(sum(k*h[j] for j,k in enumerate(self.k)),sum(k*h[j] for j,k in enumerate(self.k)))/(2*Z)),
          alpha=float(alpha[i]),kappa2=float(kappa[i]),curvature=float(kappa[i]-dir2[i]),
          direction2=float(dir2[i]),g=float(g[i]),grid_advective_rate=float(adv[i]),
          grid_tied_maxima=len(v2),strain_eigenvalues=eig.tolist(),alignment=alignment.tolist())
def integrate(n,nu,case,seed,amp,T,dtmax):
    s=NS(n,nu);h=s.initial(case,seed)*amp
    t=0.;steps=0;budget=np.zeros(4);rows=[s.diag(h,0.)]
    q0=rows[0];errE=errZ=0.
    # Uniform diagnostic times; CFL and diffusion stable caps.
    for target in np.linspace(0,T,round(T/.125)+1)[1:]:
        while t<target-1e-12:
            a,ba,u=s.rhs(h)
            dt=min(dtmax,target-t,.5/(nu*max(1,3*s.cut*s.cut)),.35/(max(u,1e-12)*math.sqrt(3)*s.cut))
            if dt<=0 or steps>40000:raise RuntimeError("step budget")
            b,bb,_=s.rhs(h+dt*a/2);c,bc,_=s.rhs(h+dt*b/2);d,bd,_=s.rhs(h+dt*c)
            h=s.proj(h+dt*(a+2*b+2*c+d)/6)
            budget+=dt*(ba+2*bb+2*bc+bd)/6;t+=dt;steps+=1
        q=s.diag(h,float(target))
        if not all(math.isfinite(q[k]) for k in ("M","E","Z","g","kappa2")):raise RuntimeError("nonfinite")
        errE=max(errE,abs(q["E"]-q0["E"]+budget[0])/q0["E"])
        errZ=max(errZ,abs(q["Z"]-q0["Z"]-budget[1]+budget[2])/max(q0["Z"],q["Z"]))
        rows.append(q)
    ts=np.array([r["t"] for r in rows]);gs=np.array([r["g"] for r in rows]);ms=np.array([r["M"] for r in rows])
    pos=float(np.trapezoid(np.maximum(gs,0),ts));neg=float(np.trapezoid(np.maximum(-gs,0),ts))
    summary=dict(N=n,nu=nu,case=case,seed=seed,amp=amp,T=T,dtmax=dtmax,steps=steps,
      peak_M=float(ms.max()),end_M=float(ms[-1]),BKM_sampled=float(np.trapezoid(ms,ts)),
      g_positive_sampled=pos,g_negative_sampled=neg,log_M_residual_sampled=float(np.log(ms[-1]/ms[0])-pos+neg),
      min_g=float(gs.min()),max_g=float(gs.max()),post_growth_negative=bool(any(gs[i]<0 and np.any(gs[:i]>0) for i in range(len(gs)))),
      max_tail=max(r["tail"] for r in rows),max_grid_advection=max(abs(r["grid_advective_rate"]) for r in rows),
      E_balance=errE,Z_balance=errZ,production_error=max(r["production_error"] for r in rows),
      divergence=max(r["div_relative"] for r in rows),
      status="NUMERICAL_ONLY",universal_regularity="UNKNOWN")
    summary["audit_pass"]=bool(errE<1e-3 and errZ<1e-3 and summary["production_error"]<1e-8 and summary["divergence"]<1e-10)
    return dict(summary=summary,trace=rows)
def compare(a,b):
    keys=("peak_M","end_M","BKM_sampled","g_positive_sampled","g_negative_sampled")
    r={k:abs(a["summary"][k]-b["summary"][k])/max(abs(b["summary"][k]),1e-6) for k in keys}
    am=np.array([q["M"] for q in a["trace"]]);bm=np.array([q["M"] for q in b["trace"]])
    ag=np.array([q["g"] for q in a["trace"]]);bg=np.array([q["g"] for q in b["trace"]])
    r["M_trace"]=float(np.max(abs(am-bm))/max(bm.max(),1e-6))
    r["g_trace"]=float(np.max(abs(ag-bg))/max(abs(bg).max(),1.))
    return r
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",choices=("tg","cyclic","phase","coherent"),required=True)
    p.add_argument("--nu",type=float,required=True);p.add_argument("--seed",type=int,default=17)
    p.add_argument("--amp",type=float,default=1);p.add_argument("--T",type=float,default=4)
    p.add_argument("--grids",default="32,48,64");p.add_argument("--dt",type=float,default=.025)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    control=integrate(12,.1,"shear",17,1,.25,.0125)
    assert abs(control["summary"]["end_M"]-math.exp(-.025))<1e-8 and control["summary"]["audit_pass"]
    exact=NS(12,a.nu);q=exact.diag(exact.initial("cyclic",17)*a.amp,0.)
    assert abs(q["M"]-math.sqrt(3)*a.amp)<1e-10
    assert abs(q["g"]-(a.amp-a.nu))<1e-10
    dump(a.out/"controls.json",dict(shear=control,cyclic_initial=q))
    rows=[];grids=[int(n) for n in a.grids.split(",")]
    for n in grids:
        r=integrate(n,a.nu,a.case,a.seed,a.amp,a.T,a.dt)
        dump(a.out/f"n{n}.json",r);rows.append(r)
        print("NS_FB_ROW",json.dumps(r["summary"],default=encode,allow_nan=False),flush=True)
    fine=integrate(grids[-1],a.nu,a.case,a.seed,a.amp,a.T,a.dt/2)
    dump(a.out/f"n{grids[-1]}_halfdt.json",fine)
    space=compare(rows[-2],rows[-1]);time=compare(rows[-1],fine)
    audits=all(r["summary"]["audit_pass"] for r in [*rows,fine])
    resolved=bool(audits and max(space.values())<=.02 and max(time.values())<=.02 and fine["summary"]["max_tail"]<=.01)
    report=dict(case=a.case,nu=a.nu,seed=a.seed,amp=a.amp,space=space,time=time,audit_pass=audits,
      convergence_status="NUMERICALLY_RESOLVED_ON_TESTED_GRIDS" if resolved else "UNKNOWN_REFINEMENT_REQUIRED",
      fine=fine["summary"],universal_regularity="UNKNOWN",registered_nhc_certificate=False,
      scope="Periodic unforced truncated flow; sampled grid maxima, not continuum upper bounds.")
    dump(a.out/"summary.json",report);print("NS_FB_SUMMARY",json.dumps(report,default=encode,allow_nan=False),flush=True)
    if not audits:raise SystemExit("Numerical balance audit failed")
if __name__=="__main__":main()
