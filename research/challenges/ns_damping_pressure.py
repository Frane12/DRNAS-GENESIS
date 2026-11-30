#!/usr/bin/env python3
"""NS-DSP: material strain-rate budget with full quadratic pressure spectrum.
All evidence is finite numerical evidence; no new term is added to the NS dynamics.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
from ns_fb_unified import NS,cross,dump,encode

class Padded:
    def __init__(self,s):
        self.s=s;self.p=NS(2*s.n,s.nu)
        c=s.cut
        k=np.arange(-c,c+1)
        z=np.arange(c+1)
        self.old=np.ix_(k%s.n,k%s.n,z)
        self.new=np.ix_(k%self.p.n,k%self.p.n,z)
    def embed(self,h):
        f=np.zeros((3,*self.p.a.shape),dtype=complex)
        f[(slice(None),)+self.new]=h[(slice(None),)+self.old]
        return f
    def terms(self,h,b,ids,xi,rr,v):
        p=self.p; hp=self.embed(h); ids2=tuple(2*i for i in ids)
        # 2N padding resolves every quadratic product of retained Fourier modes.
        A=np.stack([p.real(1j*k*hp) for k in p.k],axis=1)
        trAA=np.einsum("ij...,ji...->...",A,A)
        del A
        ph=p.fft(trAA)*p.inv
        del trAA
        pressure=np.zeros_like(rr)
        for j,k in enumerate(p.k):
            for l in range(j,3):
                pressure+=(1 if j==l else 2)*xi[:,j]*xi[:,l]*p.real(k*p.k[l]*ph)[ids2]
        del ph
        u=p.real(hp);w=p.real(p.curl(hp))
        full=p.proj(p.fft(cross(u,w)))
        del u,w,hp
        # Independently calculate the effect of Fourier projection on material alpha.
        retained=self.embed(b)
        err=float(np.max(abs(full[(slice(None),)+self.new]-retained[(slice(None),)+self.new])))
        delta=retained-full
        del retained,full
        correction=2*np.sum(v*p.real(p.curl(delta))[(slice(None),)+ids2].T,axis=1)/rr
        for j,k in enumerate(p.k):
            correction+=xi[:,j]*np.sum(xi*p.real(1j*k*delta)[(slice(None),)+ids2].T,axis=1)
        return pressure,correction,err

def diag(s,pad,h,t):
    u=s.real(h);wh=s.curl(h);w=s.real(wh)
    r=np.sqrt(np.sum(w*w,axis=0));M=float(r.max())
    if M<=0:raise ValueError("zero vorticity")
    ids=np.where(r>=.9*M);rr=r[ids];x=w[(slice(None),)+ids].T/rr[:,None]
    uu=u[(slice(None),)+ids].T
    A=np.stack([s.real(1j*k*h) for k in s.k],axis=1)
    ph=s.fft(np.einsum("ij...,ji...->...",A,A))*s.inv*s.mask
    a=A[(slice(None),slice(None))+ids].transpose(2,0,1);del A
    S=(a+a.transpose(0,2,1))/2;sx=np.einsum("nij,nj->ni",S,x)
    alpha=np.sum(x*sx,axis=1);v=sx-alpha[:,None]*x
    lapw=s.real(-s.a*wh)[(slice(None),)+ids].T
    gamma=-s.nu*np.sum(x*lapw,axis=1)/rr
    viscdir=2*s.nu*np.sum(v*lapw,axis=1)/rr
    viscS=np.zeros_like(rr);pressure_low=np.zeros_like(rr)
    hd,budget,_=s.rhs(h);at=np.empty_like(a);adv=np.zeros_like(a);gw=np.empty_like(a)
    for j,k in enumerate(s.k):
        viscS+=s.nu*x[:,j]*np.sum(x*s.real(-s.a*1j*k*h)[(slice(None),)+ids].T,axis=1)
        at[:,:,j]=s.real(1j*k*hd)[(slice(None),)+ids].T
        gw[:,:,j]=s.real(1j*k*wh)[(slice(None),)+ids].T
        for l,kl in enumerate(s.k):
            pressure_low+=x[:,j]*x[:,l]*s.real(k*kl*ph)[ids]
            adv[:,:,j]+=uu[:,l,None]*s.real(-k*kl*h)[(slice(None),)+ids].T
    da=at+adv;ds=(da+da.transpose(0,2,1))/2
    dw=s.real(s.curl(hd))[(slice(None),)+ids].T+np.einsum("nij,nj->ni",gw,uu)
    dxi=(dw-x*np.sum(x*dw,axis=1)[:,None])/rr[:,None]
    direct=np.einsum("ni,nij,nj->n",x,ds,x)+2*np.sum(dxi*sx,axis=1)
    pressure,correction,retained_error=pad.terms(h,hd+s.nu*s.a*h,ids,x,rr,v)
    selfterm=-alpha**2;geom=np.sum(v*v,axis=1);visc=viscS+viscdir
    pred=selfterm+geom+pressure+visc
    err=direct-pred-correction
    radial=np.einsum("ni,nij->nj",x,gw)
    direction=np.maximum(0,(np.sum(gw*gw,axis=(1,2))-np.sum(radial**2,axis=1))/rr**2)
    kappa2=gamma/s.nu
    fields=dict(alpha=alpha,gamma=gamma,g=alpha-gamma,selfterm=selfterm,geometry=geom,
        pressure=pressure,pressure_low=pressure_low,viscous=visc,viscous_strain=viscS,
        viscous_direction=viscdir,curvature=kappa2-direction,direction2=direction,
        predicted=pred,direct=direct,projection=correction,residual=err)
    weight=rr**2
    # Max-grid diagnostic is not an enclosed continuous maximum; report region separately.
    i=int(rr.argmax())
    region={k:float(np.average(val,weights=weight)) for k,val in fields.items()}
    for k in ("pressure","g","predicted","direct"):
        region[k+"_negative_fraction"]=float(np.average(fields[k]<0,weights=weight))
    z=s.dot(h,s.a*h)
    divergence=sum(k*h[j] for j,k in enumerate(s.k))
    return dict(t=t,M=M,count=len(rr),tail=s.dot(h,s.a*h*s.tail)/z,E=.5*s.dot(h,h),Z=.5*z,
      div_relative=math.sqrt(s.dot(divergence,divergence)/z),
      point={k:float(val[i]) for k,val in fields.items()},region=region,
      identity_error=float(np.max(abs(err))/max(1.,np.max(abs(direct)),np.max(abs(pred)),np.max(abs(correction)))),
      retained_nonlinear_error=retained_error,
      region_projection_rms=float(np.sqrt(np.average(correction**2,weights=weight))))

def controls():
    out={}
    for case in ("cyclic","shear","tg"):
        s=NS(16,.02);q=diag(s,Padded(s),s.initial(case,17),0.)
        assert q["identity_error"]<1e-10
        assert q["retained_nonlinear_error"]<1e-10
        a=q["point"]
        if case=="cyclic":
            assert abs(a["alpha"]-1)<1e-10 and abs(a["gamma"]-.02)<1e-10
            assert abs(a["direct"]+1.02)<1e-10 and abs(a["pressure"])<1e-10
        if case=="shear":
            assert abs(a["alpha"])<1e-10 and abs(a["direct"])<1e-10
        if case=="tg":
            assert abs(a["pressure"]+.5)<1e-10 and abs(a["direct"]+.5)<1e-10
        out[case]=q
    return out

def run(n,nu,case,T,amp,seed,factor):
    s=NS(n,nu);pad=Padded(s);h=s.initial(case,seed)*amp
    rows=[diag(s,pad,h,0.)];q0=rows[0];budget=np.zeros(4);t=0.;steps=0;errE=errZ=0.;maxdt=0.
    for target in np.linspace(0,T,round(T/.25)+1)[1:]:
        while t<target-1e-12:
            a,ba,u=s.rhs(h)
            dt=min(target-t,factor*min(.025,.5/(nu*max(1,3*s.cut*s.cut)),.35/(max(u,1e-12)*math.sqrt(3)*s.cut)))
            if steps>=60000 or dt<=0:raise RuntimeError("step budget")
            b,bb,_=s.rhs(h+dt*a/2);c,bc,_=s.rhs(h+dt*b/2);d,bd,_=s.rhs(h+dt*c)
            h=s.proj(h+dt*(a+2*b+2*c+d)/6)
            budget+=dt*(ba+2*bb+2*bc+bd)/6;t+=dt;steps+=1;maxdt=max(maxdt,dt)
        q=diag(s,pad,h,float(target));rows.append(q)
        errE=max(errE,abs(q["E"]-q0["E"]+budget[0])/q0["E"])
        errZ=max(errZ,abs(q["Z"]-q0["Z"]-budget[1]+budget[2])/max(q0["Z"],q["Z"]))
        if round(target/.25)%4==0:
            print("NS_DSP_PROGRESS",json.dumps(dict(t=q["t"],M=q["M"],region=q["region"],tail=q["tail"],
                projection=q["region_projection_rms"],identity=q["identity_error"]),default=encode,allow_nan=False),flush=True)
    ts=np.array([q["t"] for q in rows]);ms=np.array([q["M"] for q in rows]);i=int(ms.argmax())
    keys=("selfterm","geometry","pressure","viscous","projection","direct","predicted")
    integrals={k:float(np.trapezoid([q["region"][k] for q in rows],ts)) for k in keys}
    summary=dict(N=n,case=case,nu=nu,seed=seed,amp=amp,T=T,factor=factor,steps=steps,maxdt=maxdt,
      peak_M=float(ms[i]),peak_t=float(ts[i]),end_M=float(ms[-1]),BKM_sampled=float(np.trapezoid(ms,ts)),
      region_integrals=integrals,max_tail=max(q["tail"] for q in rows),
      max_identity_error=max(q["identity_error"] for q in rows),
      max_retained_error=max(q["retained_nonlinear_error"] for q in rows),
      max_projection_rms=max(q["region_projection_rms"] for q in rows),
      max_div_relative=max(q["div_relative"] for q in rows),E_balance=errE,Z_balance=errZ,
      universal_regularity="UNKNOWN",registered_nhc_certificate=False,
      scope="Finite Galerkin flow. Regional weighted material rates are not derivatives of the moving regional mean.")
    summary["audit_pass"]=bool(errE<1e-3 and errZ<1e-3 and summary["max_identity_error"]<1e-8
        and summary["max_retained_error"]<1e-8 and summary["max_div_relative"]<1e-10)
    return dict(summary=summary,trace=rows)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",choices=("cyclic","tg","phase","coherent"),required=True)
    p.add_argument("--N",type=int,required=True);p.add_argument("--nu",type=float,required=True)
    p.add_argument("--T",type=float,required=True);p.add_argument("--amp",type=float,default=1)
    p.add_argument("--seed",type=int,default=17);p.add_argument("--factor",type=float,default=1)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    dump(a.out/"controls.json",controls())
    r=run(a.N,a.nu,a.case,a.T,a.amp,a.seed,a.factor)
    dump(a.out/"summary.json",r["summary"]);dump(a.out/"trace.json",r["trace"])
    print("NS_DSP_SUMMARY",json.dumps(r["summary"],default=encode,allow_nan=False),flush=True)
    if not r["summary"]["audit_pass"]:raise SystemExit("Numerical identity/balance audit failed")
if __name__=="__main__":main()
