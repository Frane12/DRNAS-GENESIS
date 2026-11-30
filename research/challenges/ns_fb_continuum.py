#!/usr/bin/env python3
"""NS-FB-C: extended periodic 3D NS with off-grid extrema and spectral transfer.
Finite Galerkin experiments only. Candidate maxima are not certified global maxima.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.optimize import minimize
from ns_fb_unified import NS,dump,encode

class PointEval:
    """Evaluate the retained trigonometric polynomial and its exact spatial derivatives."""
    def __init__(self,s):
        c=s.cut
        self.n=s.n
        self.ix=np.r_[np.arange(c+1),np.arange(s.n-c,s.n)]
        self.k=np.r_[np.arange(c+1),np.arange(-c,0)]
        self.z=np.arange(c+1)
        self.w=np.ones(c+1);self.w[1:]=2
    def crop(self,h):
        return np.ascontiguousarray(np.take(np.take(h,self.ix,axis=-3),self.ix,axis=-2)[...,:len(self.z)])
    def valgrad(self,c,p,grad=True):
        x,y,z=p
        ex=np.exp(1j*self.k*x);ey=np.exp(1j*self.k*y)
        ez=self.w*np.exp(1j*self.z*z)
        a=np.einsum("i,cijk->cjk",ex,c,optimize=True)
        b=np.einsum("j,cjk->ck",ey,a,optimize=True)
        v=(b@ez).real
        if not grad:return v
        ax=np.einsum("i,cijk->cjk",1j*self.k*ex,c,optimize=True)
        bx=np.einsum("j,cjk->ck",ey,ax,optimize=True)
        by=np.einsum("j,cjk->ck",1j*self.k*ey,a,optimize=True)
        G=np.column_stack(((bx@ez).real,(by@ez).real,(b@(1j*self.z*ez)).real))
        return v,G

def diagnostic(s,e,h,t,nseeds):
    wh=s.curl(h); w=s.real(wh)
    w2=np.sum(w*w,axis=0); grid2=float(w2.max())
    if grid2<=0:raise ValueError("zero vorticity")
    dx=2*np.pi/s.n
    # Search all sampled local peaks, but refine only the strongest nseeds.
    ids=np.argwhere(w2==maximum_filter(w2,size=3,mode="wrap"))
    vals=w2[tuple(ids.T)]
    order=np.argsort(-vals,kind="stable")
    near=int(np.count_nonzero(vals>=.98*grid2))
    ids=ids[order[:nseeds]]
    cw=e.crop(wh)
    opt=[]
    for ij in ids:
        base=dx*ij
        def objective(q):
            v,J=e.valgrad(cw,base+dx*q)
            return -float(v@v)/grid2,-2*dx*(v@J)/grid2
        r=minimize(objective,np.zeros(3),jac=True,method="L-BFGS-B",
                   bounds=[(-1.25,1.25)]*3,options=dict(ftol=1e-13,gtol=1e-10,maxiter=45))
        p=(base+dx*r.x)%(2*np.pi)
        v,G=e.valgrad(cw,p);m2=float(v@v)
        opt.append((m2,p,v,G,bool(r.success),bool(np.max(abs(r.x))<1.249)))
    peak2=max(grid2,max(v[0] for v in opt))
    # The grid peak is always an available lower bound. Keep it if all optimizations fail.
    if max(v[0] for v in opt)<grid2:
        ij=np.array(np.unravel_index(w2.argmax(),w2.shape));p=dx*ij
        v,G=e.valgrad(cw,p);opt.append((float(v@v),p,v,G,False,False))
    rhs,b,_=s.rhs(h)
    ch=e.crop(h);clap=e.crop(-s.a*wh);cdot=e.crop(s.curl(rhs))
    local=[]
    for m2,p,v,G,success,interior in opt:
        if m2<peak2*(1-1e-8):continue
        u,J=e.valgrad(ch,p)
        lap=e.valgrad(clap,p,False);wdot=e.valgrad(cdot,p,False)
        S=(J+J.T)/2
        alpha=float(v@S@v/m2); kappa=-float(v@lap/m2)
        direction=float((np.sum(G*G)-np.sum((v@G)**2)/m2)/m2)
        adv=-float(u@(v@G)/m2)
        g=alpha-s.nu*kappa
        gal=float(v@wdot/m2)
        eig,V=np.linalg.eigh(S)
        local.append(dict(M=math.sqrt(m2),x=p.tolist(),alpha=alpha,kappa2=kappa,
            curvature=kappa-direction,direction2=direction,g_pde_stationary=g,
            g_galerkin=gal,advection=adv,projection_residual=gal-g-adv,
            relative_grad=float(np.linalg.norm(v@G)/m2),
            optimizer_success=success,optimizer_interior=interior,
            eig=eig.tolist(),alignment=((V.T@v)**2/m2).tolist()))
    if not local:raise RuntimeError("no maximum candidate")
    # At ties the largest instantaneous rate is relevant to the max envelope.
    q=max(local,key=lambda a:a["g_galerkin"])
    B=rhs+s.nu*s.a*h
    modeE=.5*np.sum(abs(h)**2,axis=0)*s.wt
    modeT=np.sum((h.conj()*B).real,axis=0)*s.wt
    km=np.sqrt(s.a); shells={}
    for name,mask in (("low",km<=4),("mid",(km>4)&(km<=8)),("high",km>8)):
        shells[name]=dict(E=float(np.sum(modeE[mask])),Z=float(np.sum((s.a*modeE)[mask])),
            transfer_E=float(np.sum(modeT[mask])),transfer_Z=float(np.sum((s.a*modeT)[mask])),
            viscous_E=float(np.sum((2*s.nu*s.a*modeE)[mask])))
    E=.5*s.dot(h,h); Z=.5*s.dot(h,s.a*h)
    divergence=sum(k*h[j] for j,k in enumerate(s.k))
    q.update(t=t,M_refined=math.sqrt(peak2),M_grid=math.sqrt(grid2),
             candidate_count=len(ids),grid_local_peaks=len(vals),near_grid_peaks=near,
             near_candidates_truncated=near>nseeds,tied_refined=len(local),
             E=E,Z=Z,P=float(b[1]),D=float(b[2]),transfer_sum=float(modeT.sum()),
             flux4=-shells["low"]["transfer_E"],
             flux8=-shells["low"]["transfer_E"]-shells["mid"]["transfer_E"],
             shells=shells,tail=s.dot(h,s.a*h*s.tail)/(2*Z),
             div_relative=math.sqrt(s.dot(divergence,divergence)/(2*Z)))
    return q

def run(n,nu,case,T,factor,nseeds,dtcap=.025):
    s=NS(n,nu);e=PointEval(s);h=s.initial(case,17)
    q0=diagnostic(s,e,h,0.,nseeds);rows=[q0]
    t=0.;steps=0;budget=np.zeros(4);maxdt=0.;errE=errZ=0.
    for target in np.linspace(0,T,round(T/.125)+1)[1:]:
        while t<target-1e-12:
            a,ba,u=s.rhs(h)
            # Scale *all* stability caps, not just the nominal time step.
            dt=min(target-t,factor*min(dtcap,.5/(nu*max(1,3*s.cut*s.cut)),
                  .35/(max(u,1e-12)*math.sqrt(3)*s.cut)))
            if dt<=0 or steps>=60000:raise RuntimeError("step budget")
            b,bb,_=s.rhs(h+dt*a/2);c,bc,_=s.rhs(h+dt*b/2);d,bd,_=s.rhs(h+dt*c)
            h=s.proj(h+dt*(a+2*b+2*c+d)/6)
            budget+=dt*(ba+2*bb+2*bc+bd)/6;t+=dt;steps+=1;maxdt=max(maxdt,dt)
        q=diagnostic(s,e,h,float(target),nseeds)
        errE=max(errE,abs(q["E"]-q0["E"]+budget[0])/q0["E"])
        errZ=max(errZ,abs(q["Z"]-q0["Z"]-budget[1]+budget[2])/max(q0["Z"],q["Z"]))
        rows.append(q)
        if round(target/.125)%8==0:
            print("NS_FBC_PROGRESS",json.dumps(dict(N=n,t=float(target),M=q["M_refined"],g=q["g_galerkin"],
                g_pde=q["g_pde_stationary"],tail=q["tail"],flux8=q["flux8"],steps=steps),allow_nan=False),flush=True)
    ts=np.array([r["t"] for r in rows]);ms=np.array([r["M_refined"] for r in rows])
    g=np.array([r["g_galerkin"] for r in rows]);gp=np.array([r["g_pde_stationary"] for r in rows])
    peak=int(ms.argmax());pos=float(np.trapezoid(np.maximum(g,0),ts));neg=float(np.trapezoid(np.maximum(-g,0),ts))
    summary=dict(N=n,case=case,nu=nu,T=T,factor=factor,nseeds=nseeds,steps=steps,maxdt=maxdt,
        peak_M=float(ms[peak]),peak_t=float(ts[peak]),end_M=float(ms[-1]),
        BKM_sampled=float(np.trapezoid(ms,ts)),positive_g=pos,negative_g=neg,
        positive_g_pde=float(np.trapezoid(np.maximum(gp,0),ts)),
        negative_g_pde=float(np.trapezoid(np.maximum(-gp,0),ts)),
        log_M_residual=float(np.log(ms[-1]/ms[0])-pos+neg),
        post_growth_negative=bool(any(g[i]<0 and np.any(g[:i]>0) for i in range(len(g)))),
        min_g=float(g.min()),max_g=float(g.max()),
        max_tail=max(r["tail"] for r in rows),
        max_offgrid_lift=max(r["M_refined"]/r["M_grid"]-1 for r in rows),
        max_grad=max(r["relative_grad"] for r in rows),
        max_advection=max(abs(r["advection"]) for r in rows),
        max_projection_residual=max(abs(r["projection_residual"]) for r in rows),
        optimizer_failures=sum(not(r["optimizer_success"] and r["optimizer_interior"]) for r in rows),
        capped_near_seed_samples=sum(r["near_candidates_truncated"] for r in rows),
        E_balance=errE,Z_balance=errZ,max_transfer_sum=max(abs(r["transfer_sum"]) for r in rows),
        max_divergence=max(r["div_relative"] for r in rows),
        flux4_sampled=float(np.trapezoid([r["flux4"] for r in rows],ts)),
        flux8_sampled=float(np.trapezoid([r["flux8"] for r in rows],ts)),
        universal_regularity="UNKNOWN",registered_nhc_certificate=False,
        scope="Candidate maxima of finite Galerkin polynomial; sampled diagnostics, not verified continuum bounds.")
    summary["audit_pass"]=bool(errE<1e-3 and errZ<1e-3 and summary["max_transfer_sum"]<1e-8 and summary["max_divergence"]<1e-10)
    return dict(summary=summary,trace=rows)

def control():
    s=NS(16,.1);e=PointEval(s)
    h=s.initial("shear",17)*np.exp(1j*s.k[1]*(.37*2*np.pi/s.n))
    q=diagnostic(s,e,h,0.,8)
    # Exact shifted shear has M=1 between mesh points and g=-nu.
    assert abs(q["M_refined"]-1)<1e-9 and q["M_grid"]<.999
    assert abs(q["g_galerkin"]+.1)<1e-9 and abs(q["g_pde_stationary"]+.1)<1e-9
    assert q["relative_grad"]<1e-6 and abs(q["projection_residual"])<1e-9
    # Independent FFT-grid value and derivative checks.
    h=s.initial("cyclic",17);w=s.curl(h);c=e.crop(w)
    ij=(2,3,4);p=np.array(ij)*2*np.pi/s.n
    v,G=e.valgrad(c,p)
    assert np.max(abs(v-s.real(w)[(slice(None),)+ij]))<1e-10
    for j,k in enumerate(s.k):
        assert np.max(abs(G[:,j]-s.real(1j*k*w)[(slice(None),)+ij]))<1e-10
    return q
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",choices=("tg","cyclic"),required=True)
    p.add_argument("--nu",type=float,required=True);p.add_argument("--N",type=int,required=True)
    p.add_argument("--T",type=float,required=True);p.add_argument("--factor",type=float,default=1)
    p.add_argument("--seeds",type=int,default=12);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    dump(a.out/"control.json",control())
    r=run(a.N,a.nu,a.case,a.T,a.factor,a.seeds)
    dump(a.out/"summary.json",r["summary"]);dump(a.out/"trace.json",r["trace"])
    print("NS_FBC_SUMMARY",json.dumps(r["summary"],default=encode,allow_nan=False),flush=True)
    if not r["summary"]["audit_pass"]:raise SystemExit("Numerical balance audit failed")
if __name__=="__main__":main()
