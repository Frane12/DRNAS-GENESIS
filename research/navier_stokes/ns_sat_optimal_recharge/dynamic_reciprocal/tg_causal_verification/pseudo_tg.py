#!/usr/bin/env python3
"""Unforced 3D periodic Taylor-Green. Fourier Galerkin, RK4, strict 2/3 cut.
All integral quantities use normalized torus measure; Z=||omega||², H=P-D.
Snapshots store normalized full complex Fourier velocity, reconstructed exactly from rFFT conjugate symmetry."""
import argparse, csv, hashlib, json, math, os, sys, tempfile
from pathlib import Path
import numpy as np
from scipy import fft
WORKERS=int(os.environ.get("FFT_WORKERS","2"))

def fftn(x):
    return fft.rfftn(x,axes=(-3,-2,-1),norm="forward",workers=WORKERS)
def ifftn(x,n):
    return fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),norm="forward",workers=WORKERS)
def cross(a,b):
    return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))
def dot(a,b):
    return np.sum(a*b,axis=0)

class Grid:
    def __init__(self,n):
        self.n=n; self.K=(n-1)//3
        self.kx=fft.fftfreq(n,1/n).round()[:,None,None]
        self.ky=fft.fftfreq(n,1/n).round()[None,:,None]
        self.kz=fft.rfftfreq(n,1/n).round()[None,None,:]
        self.k=(self.kx,self.ky,self.kz)
        self.k2=self.kx**2+self.ky**2+self.kz**2
        self.ik2=np.divide(1.,self.k2,out=np.zeros_like(self.k2),where=self.k2>0)
        self.mask=(np.abs(self.kx)<=self.K)&(np.abs(self.ky)<=self.K)&(self.kz<=self.K)
        self.tailmask=(np.maximum(np.maximum(np.abs(self.kx),np.abs(self.ky)),self.kz)>=.8*self.K)
        self.wt=np.ones((1,1,n//2+1)); self.wt[...,1:]=2
        if n%2==0: self.wt[...,-1]=1
    def ip(self,a,b):
        return float(np.sum(self.wt*np.sum((a.conj()*b).real,axis=0)))
    def norm2(self,a):
        return self.ip(a,a)
    def project(self,a):
        c=(self.kx*a[0]+self.ky*a[1]+self.kz*a[2])*self.ik2
        return np.stack((a[0]-self.kx*c,a[1]-self.ky*c,a[2]-self.kz*c))
    def curl(self,a):
        return 1j*np.stack((self.ky*a[2]-self.kz*a[1],self.kz*a[0]-self.kx*a[2],self.kx*a[1]-self.ky*a[0]))
    def grad(self,a,j):
        return ifftn(1j*self.k[j]*a,self.n)
    def nonlinear(self,a,restrict=True):
        u=ifftn(a,self.n); om=ifftn(self.curl(a),self.n)
        b=self.project(fftn(cross(u,om)))
        if restrict: b*=self.mask
        return b,u,om
    def tangent_nl(self,a,w,u,om,restrict=True):
        ww=ifftn(w,self.n); wom=ifftn(self.curl(w),self.n)
        bprime=self.project(fftn(cross(ww,om)+cross(u,wom)))
        if restrict: bprime*=self.mask
        return bprime
    def stats(self,U,nu):
        density=self.wt*np.sum(abs(U)**2,axis=0)
        E=.5*np.sum(density); Z=np.sum(self.k2*density); D=nu*np.sum(self.k2**2*density)
        return float(E),float(Z),float(D),float(np.sum(self.k2*density*self.tailmask)/max(Z,1e-300)),float(nu*np.sum(self.k2**2*density*self.tailmask)/max(D,1e-300))
    def rhs(self,U,nu):
        b,u,om=self.nonlinear(U)
        return b-nu*self.k2*U, float(self.K*np.sum(np.max(abs(u),axis=(1,2,3))))
    def diagnostic(self,U,nu,dt):
        E,Z,D,tailZ,tailD=self.stats(U,nu)
        b,u,om=self.nonlinear(U)
        a=self.k2*U; w=b-nu*a
        P=self.ip(a,b); H=P-D
        bp=self.tangent_nl(U,w,u,om)
        Pdot=self.ip(self.k2*w,b)+self.ip(a,bp)
        Ddot=2*nu*self.ip(a,self.k2*w)
        eprime=self.ip(U,w); zprime=2*self.ip(a,w)
        div=self.kx*U[0]+self.ky*U[1]+self.kz*U[2]
        return dict(E=E,Z=Z,P=P,D=D,H=H,PdotGalerkin=Pdot,DdotGalerkin=Ddot,HdotGalerkin=Pdot-Ddot,
                    energy_residual=eprime+nu*Z,enstrophy_residual=zprime-2*H,
                    NL_energy_transfer=self.ip(U,b),divmax=float(np.max(abs(div))),
                    tailZ=tailZ,tailD=tailD,CFL=dt*self.K*float(np.sum(np.max(abs(u),axis=(1,2,3)))),
                    Jprime=max(H,0.)**2/Z**3 if Z>0 else 0.)

def pad_state(U,g,m):
    """Embed exact retained spectral modes. No interpolation or renormalization."""
    K=g.K; ids=np.arange(-K,K+1); a=ids%g.n; b=ids%m; z=np.arange(K+1)
    out=np.zeros((3,m,m,m//2+1),complex)
    out[:,b[:,None,None],b[None,:,None],z[None,None,:]]=U[:,a[:,None,None],a[None,:,None],z[None,None,:]]
    return out

def full_diagnostic(U,g,nu):
    # >5K to de-alias quintic storage budget; all generated modes included.
    K=g.K; m=fft.next_fast_len(5*K+2)
    if m%2: m=fft.next_fast_len(m+1)
    h=Grid(m); V=pad_state(U,g,m); a=h.k2*V
    b,u,om=h.nonlinear(V,False); w=b-nu*a
    bp=h.tangent_nl(V,w,u,om,False)
    Pdot=h.ip(h.k2*w,b)+h.ip(a,bp); Ddot=2*nu*h.ip(a,h.k2*w)
    grad=np.stack([h.grad(V,j) for j in range(3)],axis=1) # i,j
    S=.5*(grad+grad.swapaxes(0,1))
    vS=np.einsum("ijxyz,jxyz->ixyz",S,om,optimize=True)
    stretch=float(np.mean(dot(vS,vS)))
    q=np.einsum("ijxyz,jixyz->xyz",grad,grad,optimize=True)
    phat=fftn(q)*h.ik2
    pres=0.
    for i in range(3):
        for j in range(3):
            kij=ifftn(-h.k[i]*h.k[j]*phat,m)
            pres-=float(np.mean(om[i]*om[j]*kij))
    lap_om=ifftn(-h.k2*h.curl(V),m)
    visc_omega=2*nu*float(np.mean(dot(lap_om,vS)))
    # Exact full NS viscous deformation Laplacian integral should vanish.
    visc_strain=0.
    for i in range(3):
        for j in range(3):
            laps=ifftn(-.5j*h.k2*(h.k[j]*V[i]+h.k[i]*V[j]),m)
            visc_strain+=nu*float(np.mean(om[i]*om[j]*laps))
    # Poisson pressure projection via q, independent directional contraction.
    pressure_grad=np.stack([ifftn(1j*k*phat,m) for k in h.k])
    adv=np.einsum("ijxyz,jxyz->ixyz",grad,u,optimize=True)
    bp_check=fftn(-adv-pressure_grad)
    projection_error=h.norm2(bp_check-b)**.5/max(h.norm2(b)**.5,1e-300)
    # Nonlinear-output Gram and signed mixed heat from full b'=N'[u]w.
    curlV=h.curl(V); kabs=np.sqrt(h.k2)
    ik=np.divide(1.,kabs,out=np.zeros_like(kabs),where=kabs>0)
    up=.5*(V+curlV*ik); um=.5*(V-curlV*ik)
    pp=ifftn(up,m); pm=ifftn(um,m); op=ifftn(h.curl(up),m); omm=ifftn(h.curl(um),m)
    bpp=h.project(fftn(cross(pp,op)))
    bmm=h.project(fftn(cross(pm,omm)))
    bpm=h.project(fftn(cross(pp,omm)+cross(pm,op)))
    bs=(bpp,bmm,bpm)
    gram=[h.ip(bs[i],bs[j]) for i in range(3) for j in range(i,3)]
    bv=ifftn(b,m)
    bs_strain=float(np.mean(np.einsum("ixyz,ijxyz,jxyz->xyz",bv,S,bv,optimize=True)))
    mixvec=np.zeros_like(u)
    for j in range(3):
        mixvec+=cross(grad[:,j],h.grad(curlV,j))
    mix=h.project(fftn(mixvec)); heat=-2*nu*h.ip(b,mix); diffusion=-nu*h.ip(b,h.k2*b)
    Wbprime=h.ip(b,bp)
    return dict(pad_n=m,pad_gt_5K=m>5*K,continuum_Pdot=Pdot,continuum_Ddot=Ddot,
                continuum_Hdot=Pdot-Ddot,stretch2=stretch,pressure_signed=pres,
                visc_omega=visc_omega,visc_strain=visc_strain,
                Pdot_continuum_residual=Pdot-stretch-pres-visc_omega-visc_strain,
                pressure_projection_relerr=projection_error,gram_pp_pp=gram[0],gram_pp_mm=gram[1],
                gram_pp_pm=gram[2],gram_mm_mm=gram[3],gram_mm_pm=gram[4],gram_pm_pm=gram[5],
                gram_reconstruction_relerr=h.norm2(b-bpp-bmm-bpm)**.5/max(h.norm2(b)**.5,1e-300),
                Wbprime=Wbprime,Wb_deformation=-bs_strain,Wb_diffusion=diffusion,
                Wb_mixed_heat=heat,Wb_residual=Wbprime+bs_strain-diffusion-heat)

def atomic_json(path,obj):
    tmp=path.with_name(path.name+".tmp"); tmp.write_text(json.dumps(obj,indent=2,sort_keys=True)); os.replace(tmp,path)
def snapshot(path,U,meta):
    tmp=path.with_name(path.name+".tmp")
    n=meta["n"]; full=np.zeros((3,n,n,n),complex);full[...,:n//2+1]=U
    neg=(-np.arange(n))%n
    for z in range(1,(n+1)//2): full[...,n-z]=U[:,neg[:,None],neg[None,:],z].conj()
    with open(tmp,"wb") as f: np.savez_compressed(f,u=full,t=np.float64(meta["t"]),step=np.int64(meta["step"]),nu=np.float64(meta["nu"]),n=np.int64(n),cut=np.int64(meta["K"]),M=np.float64(meta["M"]),J=np.float64(meta["J"]),Jr=np.float64(meta["Jr"]))
    os.replace(tmp,path)
    sha=hashlib.sha256()
    with open(path,"rb") as f:
        for chunk in iter(lambda:f.read(1024**2),b""): sha.update(chunk)
    atomic_json(path.with_suffix(".json"),dict(meta,sha256=sha.hexdigest(),bytes=path.stat().st_size))

def initial(g):
    x=np.arange(g.n)*2*np.pi/g.n
    a,b,c=np.meshgrid(x,x,x,indexing="ij")
    U=fftn(np.stack((np.sin(a)*np.cos(b)*np.cos(c),-np.cos(a)*np.sin(b)*np.cos(c),np.zeros_like(a))))
    return g.project(U)*g.mask

def run(args):
    g=Grid(args.n); U=initial(g); nu=args.nu; dt=args.dt
    assert args.n in (16,24,32,48,64,96,128),args.n
    assert abs(round(args.T/dt)*dt-args.T)<1e-11
    stride=round(args.diag/dt); save_stride=round(args.snap/dt)
    assert abs(stride*dt-args.diag)<1e-11 and abs(save_stride*dt-args.snap)<1e-11
    steps=round(args.T/dt); assert dt*nu*3*g.K*g.K<2.5 # explicit RK4 diffusion stability
    out=Path(args.out); sm=args.smoke
    if not sm: out.mkdir(parents=True,exist_ok=True)
    E0,Z0,D0,_,_=g.stats(U,nu)
    assert abs(E0-.125)<1e-13 and abs(Z0-.75)<1e-13
    accepted=0; J=Jr=0.; M=Z0; E_prev=E0; max_cfl=0.; diagnostics=[]; detailed=[]; br=[]; reason="complete"; reject=None; prev=None; prev_state=None; saved=set()
    f=None
    if not sm: f=open(out/"trajectory.csv","w",newline="",buffering=1)
    cw=None
    def save(row,state=None):
        nonlocal detailed
        if row["step"] in saved:return
        state=U if state is None else state
        d=full_diagnostic(state,g,nu); d.update({k:row[k] for k in ("step","t","E","Z","P","D","H","HdotGalerkin","M","J","Jr")})
        d["continuum_minus_Galerkin_Hdot"]=d["continuum_Hdot"]-d["HdotGalerkin"]
        detailed.append(d); saved.add(row["step"])
        if not sm:
            snapshot(out/("field_%06d.npz"%row["step"]),state,dict(row,n=args.n,K=g.K,nu=nu,dt=dt))
            atomic_json(out/"signed_diagnostics.json",detailed)
    def log(step):
        nonlocal prev,prev_state,cw,br,diagnostics
        row=g.diagnostic(U,nu,dt); row.update(step=step,t=step*dt,dt=dt,M=M,J=J,J_segment=J,Jr=Jr,max_CFL=max_cfl)
        signchange=prev is not None and (prev["H"]>0)!=(row["H"]>0)
        diagnostics.append(row)
        if f:
            if cw is None: cw=csv.DictWriter(f,fieldnames=list(row)); cw.writeheader()
            cw.writerow(row); f.flush(); os.fsync(f.fileno())
        if signchange:
            br.append(dict(t_left=prev["t"],H_left=prev["H"],t_right=row["t"],H_right=row["H"]))
            save(prev,prev_state)
        if step==0 or step%save_stride==0 or signchange or (4.8<=row["t"]<=6.2 and step%(5*stride)==0) or step==steps:
            save(row)
        if step%(25*stride)==0 or signchange: print("step",step,"t",row["t"],"H",row["H"],"tailD",row["tailD"],"J",J,flush=True)
        prev=row; prev_state=U.copy(); return row
    row=log(0); prevJprime=row["Jprime"]; energy_used=0.; previousZ=Z0
    for step in range(1,steps+1):
        # Actual h=dt exactly until a guard failure; matched h/2 by construction.
        k1,c1=g.rhs(U,nu); k2,c2=g.rhs(U+.5*dt*k1,nu); k3,c3=g.rhs(U+.5*dt*k2,nu); k4,c4=g.rhs(U+dt*k3,nu)
        cand=g.project(U+(dt/6)*(k1+2*k2+2*k3+k4))*g.mask
        cfl=dt*max(c1,c2,c3,c4)
        e,z,d,tz,td=g.stats(cand,nu)
        if not np.isfinite([e,z,d,tz,td,cfl]).all() or cfl>args.cfl or td>args.tail or e>E_prev+1e-11*E0:
            reason="guard_stop"; reject=dict(attempted_step=step,t=step*dt,E=e,Z=z,D=d,tailZ=tz,tailD=td,CFL=cfl,energy_increase=e-E_prev);break
        Uold=U; U=cand; accepted=step; max_cfl=max(max_cfl,cfl);E_prev=e
        # exact stagewise quadrature of the positive-action integrand (from the RK4
        # stage tangent and stage fields); record-only Jr is a separately sampled monitor.
        ys=(Uold,Uold+.5*dt*k1,Uold+.5*dt*k2,Uold+dt*k3)
        fJ=[]; hr=[]
        for yy,kk in zip(ys,(k1,k2,k3,k4)):
            zz=g.ip(yy,g.k2*yy); hh=g.ip(g.k2*yy,kk)
            fJ.append(max(hh,0.)**2/zz**3);hr.append(hh/(2*zz**2))
        J+=dt/6*(fJ[0]+2*fJ[1]+2*fJ[2]+fJ[3])
        if z>M:
            Jr+=max(0.,.5*(hr[0]+hr[3]))*math.log(z/M);M=z
        energy_used+=.5*dt*nu*(previousZ+z);previousZ=z
        if step%stride==0 or step==steps:
            row=log(step)
    # Retain exact last accepted state; no fabricated continuation to requested T.
    if row["step"]!=accepted: row=log(accepted)
    save(row)
    summary=dict(method="Fourier-Leray dealiased cubic Galerkin RK4; normalized torus measure",
                 n=args.n,K=g.K,nu=nu,dt=dt,T_requested=args.T,T_accepted=accepted*dt,steps_accepted=accepted,
                 reason=reason,rejected_attempt=reject,guard_tailD=args.tail,guard_CFL=args.cfl,max_CFL=max_cfl,
                 initial_E=E0,initial_Z=Z0,final=row,crossings=br,
                 energy_time_quadrature_residual=row["E"]-E0+energy_used,diagnostic_rows=len(diagnostics),
                 full_fields=len(saved),notes="J uses RK4 stage quadrature of H_+²/Z³; Jr is separately sampled record-clock estimate, not certified. Pressure/Gram audit padded >5K with complete continuum tangent at resolved trigonometric polynomial.")
    if f:f.close()
    if not sm: atomic_json(out/"summary.json",summary)
    print(json.dumps(summary,indent=2),flush=True)
    if sm:
        assert abs(row["energy_residual"])<1e-12
        assert all(abs(d["Pdot_continuum_residual"])<1e-11 for d in detailed)
        assert all(abs(d["Wb_residual"])<1e-11 for d in detailed)
        assert all(d["pressure_projection_relerr"]<1e-12 for d in detailed)
        assert all(d["gram_reconstruction_relerr"]<1e-12 for d in detailed)
    return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--n",type=int,required=True);p.add_argument("--dt",type=float,required=True)
    p.add_argument("--nu",type=float,default=.01);p.add_argument("--T",type=float,default=8)
    p.add_argument("--diag",type=float,default=.02);p.add_argument("--snap",type=float,default=.5)
    p.add_argument("--tail",type=float,default=1e-4);p.add_argument("--cfl",type=float,default=.45)
    p.add_argument("--out",required=True);p.add_argument("--smoke",action="store_true")
    run(p.parse_args())
