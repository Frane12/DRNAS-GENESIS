"""ANISOTROPY01: signed dyadic physical-space pressure shells and unresolved core.
Unforced periodic Galerkin evolution; sampled research only.
"""
import argparse
import json
import math
import sys
from pathlib import Path
import numpy as np
from scipy.special import spherical_jn
from scipy.integrate import quad
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'ns_research'/'engine'))
from common import require, save
from capture_run import compute, analyse
import autoflag

ALPHAS=(.75,)
EPS_FRACTIONS=(.01,.001)
RADII=(.75,1.5)
VOL=(2*np.pi)**3
SHELL_RADII=1.5*2.**(-np.arange(13))
_SHELL_CACHE={}

def radial_g(x):
    # Stable integral of j2(y)/y from 0 to x, including sub-grid radii.
    x=np.asarray(x,float)
    x2=x*x
    series=x2*(1/30-x2*(1/840-x2*(1/45360-x2/3991680)))
    j=np.divide(spherical_jn(1,x),x,out=np.full_like(x,1/3),where=x!=0)
    return np.where(abs(x)<.1,series,1/3-j)

def shell_setup(k,q,mask):
    # Cache only the geometry of the retained 2pi-periodic Fourier lattice.
    key=q.shape
    if key not in _SHELL_CACHE:
        sel=np.flatnonzero((mask & (q>0)).ravel())
        kk=k.reshape(3,-1)[:,sel].astype(float)
        qq=q.ravel()[sel]
        g=radial_g(SHELL_RADII[:,None]*np.sqrt(qq)[None,:])
        W=np.vstack((g[:-1]-g[1:],g[-1:]))
        _SHELL_CACHE[key]=(sel,kk,qq,W)
    return _SHELL_CACHE[key]

def shell_at(chosen,w,fac,shat,geom,Zphys):
    sel,kk,qq,W=geom
    coeff=shat.ravel()[sel]
    # Parseval L1 upper bound for retained source; not the unprojected 2Z bound.
    l1=VOL*float(np.sqrt(np.sum(abs(coeff)**2)))
    hess=float(np.dot(qq,abs(coeff)))
    if chosen is None:
        return np.zeros(13),np.zeros(13),0.,0.,l1,hess
    ix=np.unravel_index(chosen,shat.shape)
    x=2*np.pi*np.array(ix)/np.array(shat.shape)
    om=w.reshape(3,-1)[:,chosen]
    rr=float(om@om)
    weight=float(fac.ravel()[chosen])*rr
    if rr==0:
        return np.zeros(13),np.zeros(13),0.,0.,l1,hess
    xi=om/np.sqrt(rr)
    phase=np.exp(1j*(x@kk))
    direction=3*(xi@kk)**2/qq-1
    signed=-weight*(W@(direction*coeff*phase).real)
    outer=SHELL_RADII[:-1]; inner=SHELL_RADII[1:]
    # For retained trigonometric polynomial, both are exact analytical
    # upper bounds apart from floating point evaluation of their constants.
    energy_bound=weight*l1/(2*np.pi*inner**3)
    curvature_bound=weight*.5*hess*(outer**2-inner**2)
    upper=np.r_[np.minimum(energy_bound,curvature_bound),
                weight*.5*hess*SHELL_RADII[-1]**2]
    error=float(np.max(np.maximum(abs(signed)-upper,0)/(1+upper)))
    require(error<1e-10,'shell analytical bound on retained field')
    # Raw full-source R3/T3 local shell energy estimate only diagnostic here.
    raw_energy_bound=weight*Zphys/(np.pi*inner**3)
    raw_excess=float(np.max(np.maximum(abs(signed[:-1])-raw_energy_bound,0)/(1+raw_energy_bound)))
    return signed,upper,error,raw_excess,l1,hess


def dot(x,y):
    return np.einsum('i...,i...->...',x,y)
def mv(S,w):
    return np.einsum('ij...,j...->i...',S,w)
def posmax(x,where=None):
    if where is not None: x=x[where]
    return float(max(0.,np.max(x))) if x.size else 0.

def audit(ah,u,w,lap,k,mask,q,nu,Rprev,M0):
    fft=lambda a: np.fft.fftn(a,axes=(-3,-2,-1),norm='forward')
    inv=lambda a: np.fft.ifftn(a,axes=(-3,-2,-1),norm='forward').real
    cross=lambda a,b: np.cross(a,b,axisa=0,axisb=0,axisc=0)
    r2=dot(w,w); r=np.sqrt(r2); M=float(r.max())
    require(M>0 and math.isfinite(M),'zero/invalid vorticity')
    if M0 is None: M0=M
    R=max(Rprev,M)
    safe=np.where(q,q,1)
    raw=fft(cross(u,w)); divraw=np.sum(k*raw,axis=0)
    p=(-1j*divraw/safe-fft(.5*dot(u,u)))*mask
    p[0,0,0]=0
    rhs=(raw-k*divraw/safe)*mask-nu*q*ah
    del raw,divraw
    wh=1j*cross(k,ah)
    wt=inv(1j*cross(k,rhs))
    shape=(3,3,*r.shape)
    S=np.empty(shape); St=np.empty(shape); LS=np.empty(shape); HP=np.empty(shape)
    for i in range(3):
        for j in range(i,3):
            sh=.5j*(k[j]*ah[i]+k[i]*ah[j])
            S[i,j]=S[j,i]=inv(sh)
            St[i,j]=St[j,i]=inv(.5j*(k[j]*rhs[i]+k[i]*rhs[j]))
            LS[i,j]=LS[j,i]=inv(-q*sh)
            HP[i,j]=HP[j,i]=inv(-k[i]*k[j]*p)
    # Exact spherical near/far Fourier split of the RETAINED Poisson source.
    # J_delta multiplier: -(3 (xi.khat)^2-1)(1/3-j1(delta |k|)/(delta |k|)).
    # The complementary Hessian has multiplier (3 k_i k_j/|k|^2-delta_ij) j1(x)/x.
    # Periodic images are included in this complement, not discarded.
    shat=-q*p
    direct=fft(.5*r2-np.sum(S*S,axis=(0,1)))*mask
    poisson_error=float(np.max(abs(direct-shat))/max(1.,np.max(abs(shat))))
    require(poisson_error<1e-9,'retained Poisson source identity')
    sret=inv(shat)
    far={}
    for delta in RADII:
        x=delta*np.sqrt(q)
        j=np.divide(spherical_jn(1,x),x,out=np.full_like(x,1/3,dtype=float),where=x>0)
        contraction=np.zeros_like(r2)
        for i in range(3):
            for l in range(i,3):
                h=inv((3*k[i]*k[l]/safe-(1 if i==l else 0))*j*shat)
                contraction+=(1 if i==l else 2)*w[i]*w[l]*h
        far[delta]=contraction
    del rhs,p,direct
    shell_geom=shell_setup(k,q,mask)
    Zphys=.5*float(np.mean(r2))*VOL
    require(Zphys>0,'nonpositive enstrophy')
    sw=mv(S,w); f=dot(w,sw); sw2=dot(sw,sw); hpw=dot(w,mv(HP,w))
    visc_f=2*dot(lap,sw)+dot(w,mv(LS,w))
    visc_m=2*dot(w,lap)
    ft=2*dot(wt,sw)+dot(w,mv(St,w))
    mt=2*dot(w,wt)
    del St,HP
    gm=np.empty_like(w); gf=np.empty_like(w)
    gradw2=np.zeros_like(r); crosssum=np.zeros_like(r)
    for j in range(3):
        dw=inv(1j*k[j]*wh)
        gradw2+=dot(dw,dw)
        dS=np.empty_like(S)
        for i in range(3):
            for l in range(i,3):
                dS[i,l]=dS[l,i]=inv(-.5*k[j]*(k[l]*ah[i]+k[i]*ah[l]))
        ds_w=mv(dS,w)
        gm[j]=2*dot(w,dw)
        gf[j]=2*dot(dw,sw)+dot(w,ds_w)
        crosssum+=dot(dw,mv(S,dw))+2*dot(dw,ds_w)
        del dw,dS,ds_w
    gm2=dot(gm,gm); gfm=dot(gf,gm)
    advm=dot(u,gm); advf=dot(u,gf)
    lapm=visc_m+2*gradw2
    lapf=visc_f+2*crosssum
    # Residuals of material continuum identities on the retained field.
    Pf=ft+advf-(sw2-hpw+nu*visc_f)
    Pm=mt+advm-(2*f+nu*visc_m)
    rt=np.divide(mt,2*r,out=np.zeros_like(r),where=r>0)
    Mdot=float(np.max(rt[r==M]))
    Rdot=max(0.,Mdot) if M==R else 0.
    # CLOCK01 calculated from the same derivatives and same trajectory.
    sel=r>=.75*M
    rr=r[sel]; rr2=r2[sel]; aa=f[sel]/rr2
    drr=(mt[sel]+advm[sel])/(2*rr)
    zr=np.clip((rr/M-.75)/.15,0.,1.)
    psi=zr*zr*(3-2*zr); psip=6*zr*(1-zr)/.15
    dpsi=psip*(drr/M-rr*Mdot/M**2)
    tpsi=psip*(rt[sel]/M-rr*Mdot/M**2)
    chi2=sw2[sel]/rr2-aa*aa
    # V=nu xi.Lap(S).xi + 2nu chi.Lap(omega)/r
    V=nu*(visc_f[sel]-aa*visc_m[sel])/rr2
    K=hpw[sel]/rr2-chi2-V
    at=(ft[sel]-aa*mt[sel])/rr2
    Q1=posmax(2*np.maximum(dpsi,0.)**2-psi*psi*K)
    Q1grid=posmax(2*np.maximum(tpsi,0.)**2+psi*psi*(at+aa*aa))
    out=dict(omega=M,Mdot=Mdot,record=R,record_rate=Rdot,
             Q1_material=Q1,Q1_grid=Q1grid,Q1_entry=posmax(2*np.maximum(dpsi,0.)**2),
             Q1_A=posmax(psi*psi*aa),poisson_error=poisson_error,Z_physical=Zphys,variants={})
    # b=(m/D)^beta f/m, m=r^2+eps^2, D=R^2+eps^2.
    # L b + 2 nu lambda grad(log m).grad b
    #   +(1-alpha) wgt (f/m)^2 = Fphys + Fprojection.
    # lambda=beta-1. Retain all signed terms and the nonpositive record charge.
    for epsfrac in EPS_FRACTIONS:
        eps=epsfrac*M0
        m=r2+eps*eps; D=R*R+eps*eps
        ae=f/m; gap=sw2/m-ae*ae
        require(float(gap.min())>=-1e-10*max(1.,float((sw2/m).max())),'Cauchy gap')
        for alpha in ALPHAS:
            beta=alpha/2; lam=beta-1; damp=1-alpha
            wgt=(m/D)**beta; fac=wgt/m; b=wgt*ae
            record=-beta*(2*R*Rdot/D)*b
            P=fac*Pf+lam*b*Pm/m
            # Signed parabolic source (no artificial moving cutoff).
            hp=-fac*hpw; align=wgt*gap
            visc_grad=-2*nu*fac*crosssum-2*nu*lam*b*gradw2/m+nu*lam*beta*b*gm2/m**2
            F=hp+align+visc_grad+record
            # Also compare pure material source, like CLOCK01.
            visc_material=nu*fac*visc_f+nu*lam*b*visc_m/m
            Fmat=hp+align+visc_material+record
            bt=fac*ft+lam*b*mt/m+record
            Db=fac*(ft+advf)+lam*b*(mt+advm)/m+record
            gradb=fac*gf+lam*(b/m)*gm
            lapb=fac*lapf+lam*b*lapm/m+lam*(lam-1)*b*gm2/m**2+2*lam*fac*gfm/m
            drift=2*nu*lam*dot(gm,gradb)/m
            lhs=Db-nu*lapb+drift+damp*wgt*ae*ae
            err=float(np.max(abs(lhs-F-P)/(1+abs(lhs)+abs(F)+abs(P))))
            emat=float(np.max(abs(Db+damp*wgt*ae*ae-Fmat-P)/(1+abs(Db)+abs(Fmat)+abs(P)+damp*wgt*ae*ae)))
            require(max(err,emat)<1e-9,'weighted identity')
            A=posmax(b); active=b>=0
            key=f'a{alpha:g}_eps{epsfrac:g}'
            Qgrid=posmax(bt+damp*b*b,active)
            Qphys=posmax(F,active); Qprojected=posmax(F+P,active)
            Qmat=posmax(Fmat,active); Qmat_projected=posmax(Fmat+P,active)
            # Finite-grid maximum: independent Eulerian derivative, no
            # continuum gradient cancellation presumed at grid maxima.
            Adot=float(np.max(bt[b==A])) if A>0 else posmax(bt,b==0)
            excess=max(0.,Adot+damp*A*A-Qgrid)/(1+Qgrid+damp*A*A)
            require(excess<1e-10,'grid max inequality')
            # Audit the signed cancellation BEFORE taking separate maxima:
            # visc_material = visc_grad + nu*lapb - drift.
            diffusion=nu*lapb
            vnet=visc_grad+diffusion-drift
            vcheck=float(np.max(abs(vnet-visc_material)/(1+abs(visc_grad)+abs(diffusion)+abs(drift)+abs(visc_material))))
            require(vcheck<1e-9,'signed viscous cancellation identity')
            # Follow the active maximizer of b_+, selecting the largest bt
            # on ties (right derivative of the finite-grid max).
            candidates=np.flatnonzero(b.ravel()==A)
            chosen=None
            if candidates.size:
                j=int(candidates[np.argmax(bt.ravel()[candidates])])
                if A>0 or bt.ravel()[j]>0:
                    chosen=j
            def take(x):
                return float(x.ravel()[chosen]) if chosen is not None else 0.
            advb=dot(u,gradb)
            extra=damp*(wgt*ae*ae-b*b)
            parts=dict(active_pressure=take(hp),active_alignment=take(align),
                       active_visc_gradient=take(visc_grad),active_visc_diffusion=take(diffusion),
                       active_visc_drift=take(-drift),active_visc_net=take(visc_material),
                       active_record=take(record),active_projection=take(P),
                       active_transport=take(-advb),active_extra_damping=take(-extra))
            qphys=parts['active_pressure']+parts['active_alignment']+parts['active_visc_net']+parts['active_record']
            qexact=qphys+parts['active_projection']+parts['active_transport']+parts['active_extra_damping']
            qder=Adot+damp*A*A
            maxcheck=abs(qexact-qder)/(1+abs(qder)+sum(abs(x) for x in parts.values()))
            require(maxcheck<1e-9,'active maximum signed ledger')
            visc_abs=abs(parts['active_visc_gradient'])+abs(parts['active_visc_diffusion'])+abs(parts['active_visc_drift'])
            # Locate the point responsible for the original broad parabolic supremum.
            # Do not silently drop low-vorticity or low-b regions.
            ip=int(np.argmax(np.where(active,F,-np.inf))) if np.any(active) else 0
            src_r=float(r.ravel()[ip]/M) if Qphys>0 else 0.
            src_b=float(max(0.,b.ravel()[ip])/A) if A>0 and Qphys>0 else 0.
            near=active & (b>=.9*A) if A>0 else active
            nearQ=posmax(F,near)
            nearMat=posmax(Fmat,near)
            signed=dict(**parts,active_physical_signed=qphys,active_grid_signed=qexact,
                        active_physical_positive=max(qphys,0.),active_grid_positive=max(qexact,0.),
                        active_visc_abs_sum=visc_abs,active_visc_net_abs=abs(parts['active_visc_net']),
                        active_r_over_M=take(r)/M,active_grad_b_norm=take(np.sqrt(dot(gradb,gradb))),
                        broad_source_r_over_M=src_r,broad_source_b_over_A=src_b,
                        broad_low_r_source=Qphys if src_r<.1 else 0.,
                        broad_low_b_source=Qphys if src_b<.1 else 0.,
                        nearmax_parabolic_Q=nearQ,nearmax_material_Q=nearMat,
                        visc_cancellation_relative_error=vcheck,active_ledger_relative_error=maxcheck)
            # Local source WITHOUT record damping: F_local + F_far = F_material - record.
            # Use the largest local source across exact ties, not just the selected point.
            L=.5*math.log(D/(M0*M0+eps*eps)); ell=R*Rdot/D
            require(L>=-1e-12 and ell>=0,'record clock')
            norm=1+L*L
            ftotal=hp+align+visc_material
            iso=-fac*r2*sret/3
            # Defect needed because a finite-grid maximum need not satisfy the
            # continuum inequality ell<=A. Record identity uses the actual grid RHS.
            rec_def=max(0.,ell*ell-damp*A*A-alpha*ell*A)
            projection_abs=float(np.max(abs(P.ravel()[candidates]))) if candidates.size else 0.
            transport_abs=float(np.max(abs(advb.ravel()[candidates]))) if candidates.size else 0.
            signed.update(record_L=L,record_ell=ell,record_ell2=ell*ell,
                          record_grid_defect=rec_def,source_projection_abs=projection_abs,
                          source_transport_abs=transport_abs)
            for delta in RADII:
                tag='d'+str(delta).replace('.','p')
                ffar=-fac*far[delta]
                floc=ftotal-ffar
                faniso=hp-ffar-iso
                Fmax=max(0.,float(np.max(floc.ravel()[candidates]))) if candidates.size else 0.
                farabs=float(np.max(abs(ffar.ravel()[candidates]))) if candidates.size else 0.
                local_signed=take(floc)
                source_reconstruction=take(iso)+take(faniso)+take(align)+take(visc_material)
                spliterr=abs(source_reconstruction-local_signed)/(1+abs(local_signed)+abs(source_reconstruction))
                require(spliterr<1e-10,'local pressure split')
                grid_upper=Fmax+farabs+projection_abs+transport_abs+rec_def
                grid_excess=max(0.,Adot+ell*ell-grid_upper)/(1+abs(Adot)+ell*ell+grid_upper)
                require(grid_excess<1e-9,'record payment grid audit')
                # R^3 proof target uses physical (un-normalized) enstrophy.
                # This T^3 retained-source diagnostic is not the R^3 proof.
                signed.update({tag+'_local_signed':local_signed,
                               tag+'_local_positive_max':Fmax,
                               tag+'_far_signed':take(ffar),
                               tag+'_far_abs_max':farabs,
                               tag+'_isotropic_signed':take(iso),
                               tag+'_anisotropic_signed':take(faniso),
                               tag+'_ratio':delta**3*Fmax/(Zphys*norm),
                               tag+'_normalized_deficit':Fmax/norm,
                               tag+'_far_ratio':delta**3*farabs/Zphys,
                               tag+'_grid_upper':grid_upper,
                               tag+'_grid_normalized_deficit':grid_upper/norm,
                               tag+'_split_error':spliterr,
                               tag+'_record_inequality_error':grid_excess})
            # Twelve physical-space shells, plus the complete inner ball.
            # All terms use one and the same active grid maximizer.
            shell,upper,berr,rawex,l1,hess=shell_at(chosen,w,fac,shat,shell_geom,Zphys)
            full15=signed['d1p5_anisotropic_signed']
            full075=signed['d0p75_anisotropic_signed']
            reconstruction=max(abs(float(shell.sum())-full15)/(1+abs(full15)+float(np.sum(abs(shell)))),
                abs(float(shell[1:].sum())-full075)/(1+abs(full075)+float(np.sum(abs(shell[1:])))))
            require(reconstruction<1e-9,'dyadic reconstruction against independent far Hessian')
            signed.update(shell_reconstruction_error=reconstruction,shell_bound_error=berr,
                full_source_energy_bound_diagnostic_excess=rawex,
                retained_source_l1_upper=l1,retained_source_hessian_upper=hess,
                shell_core_signed=float(shell[-1]),shell_core_upper=float(upper[-1]))
            for ii in range(12):
                signed[f'shell_{ii:02d}_signed']=float(shell[ii])
                signed[f'shell_{ii:02d}_upper']=float(upper[ii])
            # At a new record b=ae at a max point. Grid correction is measured.
            rec_log_defect=max(0.,R*Rdot/D-A)
            out['variants'][key]=dict(alpha=alpha,eps_fraction=epsfrac,A=A,A2=A*A,
                A_right_rate=Adot,Q_physical=Qphys,Q_projected=Qprojected,
                Q_material=Qmat,Q_material_projected=Qmat_projected,Q_grid=Qgrid,
                Q_pressure_positive=posmax(hp,active),Q_alignment=posmax(align,active),
                Q_visc_gradient=posmax(visc_grad,active),Q_projection=posmax(P,active),
                Q_physical_normalized=Qphys/(M*M),record_log_defect=rec_log_defect,
                identity_relative_error=err,material_identity_relative_error=emat,
                grid_inequality_relative_error=excess,**signed)
    require(all(math.isfinite(x) for key,v in out.items() if key!='variants' for x in [v]),'nonfinite base')
    for v in out['variants'].values(): require(all(math.isfinite(x) for x in v.values()),'nonfinite variant')
    return out,M0,R

def selftest():
    n=24
    k=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(n,1/n))]*3,indexing='ij'))
    q=np.sum(k*k,axis=0); mask=np.max(abs(k),axis=0)<n/3
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    fft=lambda a: np.fft.fftn(a,axes=(-3,-2,-1),norm='forward')
    inv=lambda a: np.fft.ifftn(a,axes=(-3,-2,-1),norm='forward').real
    fields=(np.array([np.sin(y)+.5*np.sin(3*y),0*y,0*y]),
            np.array([np.sin(z),np.cos(z),0*z]),
            np.array([np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)]),
            np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),0*z]))
    for i,u in enumerate(fields):
        ah=fft(u)*mask; wh=1j*np.cross(k,ah,axisa=0,axisb=0,axisc=0)
        row,_,_=audit(ah,inv(ah),inv(wh),inv(-q*wh),k,mask,q,.01,0.,None)
        if i<2:
            for a in row['variants'].values():
                require(a['A']<1e-9 and a['Q_physical']<1e-8 and a['Q_grid']<1e-8,'zero-stretch analytic control')
    # Check the radial multiplier against independent quadrature of j2(x)/x.
    for x in (.1,1.,5.,30.):
        observed=quad(lambda y:spherical_jn(2,y)/y if y else 0.,0.,x,epsabs=1e-13)[0]
        require(abs(observed-(1/3-spherical_jn(1,x)/x))<1e-12,'spherical multiplier')
    for x in (1e-5,1e-3,.07,.2,1.,30.):
        observed=quad(lambda y:spherical_jn(2,y)/y if y else 0.,0.,x,epsabs=1e-14)[0]
        require(abs(observed-float(radial_g(x)))<1e-12,'stable shell multiplier')
    # Independent one-mode test: s=cos(k.x), k=(1,0,0), xi=(1,0,0).
    # At origin the entire near-ball source is -2*g(radius).
    shat=np.zeros(q.shape,complex); shat[1,0,0]=shat[-1,0,0]=.5
    om=np.zeros((3,*q.shape)); om[0]=1.
    shell,upper,err,_,_,_=shell_at(0,om,np.ones(q.shape),shat,shell_setup(k,q,mask),VOL)
    for i,rad in enumerate(SHELL_RADII):
        expected=-2*quad(lambda y:spherical_jn(2,y)/y if y else 0.,0.,rad,epsabs=1e-14)[0]
        require(abs(shell[i:].sum()-expected)<1e-12,'independent one-mode cumulative shell test')
    print('ANISOTROPY01_SELFTEST_PASS',flush=True)

def summarize(rows,report):
    t=np.array([r['t'] for r in rows])
    def dose(seq): return float(np.trapezoid(seq,t))
    q1=dose([r['Q1_material'] for r in rows]); q1grid=dose([r['Q1_grid'] for r in rows])
    variants={}
    for key in rows[0]['variants']:
        a=[r['variants'][key] for r in rows]
        doses={field:dose([v[field] for v in a]) for field in
               ('A','A2','Q_physical','Q_projected','Q_material','Q_material_projected','Q_grid',
                'Q_pressure_positive','Q_alignment','Q_visc_gradient','Q_projection',
                'Q_physical_normalized','record_log_defect')}
        # Integrate the SIGNED source without positive-part clipping.
        # Right derivatives of discrete maxima can jump between sample nodes;
        # report quadrature discrepancy, never call this interval certification.
        keys=('active_pressure','active_alignment','active_visc_gradient',
              'active_visc_diffusion','active_visc_drift','active_visc_net',
              'active_record','active_projection','active_transport','active_extra_damping',
              'active_physical_signed','active_grid_signed','active_physical_positive',
              'active_grid_positive','active_visc_abs_sum','active_visc_net_abs',
              'broad_low_r_source','broad_low_b_source','nearmax_parabolic_Q','nearmax_material_Q')
        doses.update({field:dose([v[field] for v in a]) for field in keys})
        extra_keys=('record_ell2','record_grid_defect','source_projection_abs','source_transport_abs')
        doses.update({field:dose([v[field] for v in a]) for field in extra_keys})
        L=np.array([v['record_L'] for v in a])
        eps=a[0]['eps_fraction']*rows[0]['omega']
        # First record crossings, linearly interpolated in log-amplitude.
        Rarr=np.array([r['record'] for r in rows])
        records=[]; last_t=t[0]; last_L=L[0]; target=2*Rarr[0]
        while target<=Rarr[-1]:
            j=int(np.searchsorted(Rarr,target,side='left'))
            f=(math.log(target)-math.log(Rarr[j-1]))/(math.log(Rarr[j])-math.log(Rarr[j-1]))
            tn=t[j-1]+f*(t[j]-t[j-1])
            Ln=.5*math.log((target*target+eps*eps)/(Rarr[0]**2+eps*eps))
            cost=(Ln-last_L)**2/(tn-last_t)
            records.append(dict(n=len(records)+1,t=float(tn),L=Ln,cost=float(cost)))
            last_t=tn;last_L=Ln;target*=2
        record_cost=sum(r['cost'] for r in records)
        local={}
        for delta in RADII:
            tag='d'+str(delta).replace('.','p')
            def arr(field):return np.array([v[tag+'_'+field] for v in a])
            local[ tag ]=dict(delta=delta,
                max_ratio=float(arr('ratio').max()),
                final_ratio=float(arr('ratio')[-1]),
                max_far_ratio=float(arr('far_ratio').max()),
                normalized_local_dose=dose(arr('normalized_deficit')),
                local_positive_dose=dose(arr('local_positive_max')),
                local_signed_dose=dose(arr('local_signed')),
                far_abs_dose=dose(arr('far_abs_max')),
                isotropic_signed_dose=dose(arr('isotropic_signed')),
                anisotropic_signed_dose=dose(arr('anisotropic_signed')),
                grid_upper_dose=dose(arr('grid_upper')),
                grid_normalized_dose=dose(arr('grid_normalized_deficit')),
                max_split_error=float(arr('split_error').max()),
                max_record_inequality_error=float(arr('record_inequality_error').max()),
                record_cost=record_cost,
                sampled_payment_margin=float(a[0]['A']+dose(arr('grid_upper'))-record_cost))
        A=np.array([v['A'] for v in a]); Q=np.array([v['Q_grid'] for v in a])
        alpha=a[0]['alpha']; epsfrac=a[0]['eps_fraction']
        integrand=(1-alpha)*A*A-Q
        cum=np.r_[0.,np.cumsum(np.diff(t)*(integrand[1:]+integrand[:-1])/2)]
        signed_Q=np.array([v['active_grid_signed'] for v in a])
        signed_integrand=(1-alpha)*A*A-signed_Q
        signed_cum=np.r_[0.,np.cumsum(np.diff(t)*(signed_integrand[1:]+signed_integrand[:-1])/2)]
        abs_budget=doses['active_visc_abs_sum']
        broad=doses['Q_physical']
        norm=1+L*L
        def shell_prefix(v):
            return np.r_[0.,np.cumsum(np.diff(t)*(v[1:]+v[:-1])/2)]
        shells=np.array([[v[f'shell_{i:02d}_signed'] for i in range(12)]+[v['shell_core_signed']] for v in a])
        bounds=np.array([[v[f'shell_{i:02d}_upper'] for i in range(12)]+[v['shell_core_upper']] for v in a])
        normalized=shells/norm[:,None]
        # Distinguish cancellation in time from cancellation across scales.
        signed_dose=np.trapezoid(normalized,t,axis=0)
        absolute_dose=np.trapezoid(abs(normalized),t,axis=0)
        bound_dose=np.trapezoid(bounds/norm[:,None],t,axis=0)
        grid_dx=2*np.pi/report['n']
        shell_rows=[]
        for i in range(13):
            is_core=i==12
            shell_rows.append(dict(index=i,kind='inner_ball' if is_core else 'shell',
                outer_radius=float(SHELL_RADII[i]),inner_radius=0. if is_core else float(SHELL_RADII[i+1]),
                inner_radius_over_dx=0. if is_core else float(SHELL_RADII[i+1]/grid_dx),
                inner_radius_at_least_two_grid_spacings=bool(not is_core and SHELL_RADII[i+1]>=2*grid_dx),
                signed_integral=float(signed_dose[i]),absolute_integral=float(absolute_dose[i]),
                positive_integral=dose(np.maximum(normalized[:,i],0)),
                negative_integral=dose(np.maximum(-normalized[:,i],0)),
                max_signed_prefix=float(shell_prefix(normalized[:,i]).max()),
                integrated_analytic_upper=float(bound_dose[i])))
        anis_total=normalized.sum(axis=1)
        scale_abs=float(absolute_dose.sum())
        combined_abs=dose(abs(anis_total))
        tails=[dict(start_shell=i,signed_integral=float(signed_dose[i:].sum()),
                    absolute_integral=dose(abs(normalized[:,i:].sum(axis=1))),
                    sum_individual_absolute=float(absolute_dose[i:].sum()),
                    integrated_analytic_upper=float(bound_dose[i:].sum())) for i in range(13)]
        shell_report=dict(radial_domain='physical balls on retained periodic field',grid_spacing=grid_dx,
            shells=shell_rows,tail_by_cutoff=tails,
            signed_total=float(signed_dose.sum()),absolute_total=combined_abs,
            cancellation_across_scales=1-combined_abs/scale_abs if scale_abs>0 else None,
            signed_prefix_max=float(shell_prefix(anis_total).max()),
            max_reconstruction_error=max(v['shell_reconstruction_error'] for v in a),
            max_retained_bound_error=max(v['shell_bound_error'] for v in a),
            max_full_source_bound_diagnostic_excess=max(v['full_source_energy_bound_diagnostic_excess'] for v in a),
            note='Sub-grid shells are evaluations of the finite trigonometric polynomial, not resolved independent physical scales. Taylor tail bound depends on retained Hessian and is not uniform under refinement.')
        variants[key]=dict(alpha=alpha,eps_fraction=epsfrac,dose=doses,shell_budget=shell_report,
            record_L_final=float(L[-1]),records=records,record_cost_sum=record_cost,
            local_budget=local,physical_enstrophy_dose=dose([r['Z_physical'] for r in rows]),
            signed_max_ledger_quadrature_error=float(np.max(abs(A-A[0]+signed_cum))),
            visc_cancellation_fraction=1-doses['active_visc_net_abs']/abs_budget if abs_budget>0 else None,
            broad_low_r_fraction=doses['broad_low_r_source']/broad if broad>0 else None,
            broad_low_b_fraction=doses['broad_low_b_source']/broad if broad>0 else None,
            max_visc_identity_error=max(v['visc_cancellation_relative_error'] for v in a),
            max_active_ledger_error=max(v['active_ledger_relative_error'] for v in a),
            old_material_deficit=q1,old_grid_deficit=q1grid,
            material_ratio=doses['Q_material']/q1 if q1>0 else None,
            grid_ratio=doses['Q_grid']/q1grid if q1grid>0 else None,
            initial=a[0],at_peak=a[int(np.argmax([r['omega'] for r in rows]))],final=a[-1],
            sampled_grid_ledger_max_excess=posmax(A-A[0]+cum),
            max_identity_error=max(v['identity_relative_error'] for v in a),
            max_material_identity_error=max(v['material_identity_relative_error'] for v in a))
    return dict(scope='SAMPLED_ONLY',regularity_R3='OPEN',universal_bound='UNKNOWN',
                T_observed=float(t[-1]),samples=len(rows),clock01_same_trajectory=dict(
                    material_deficit=q1,grid_deficit=q1grid,entry_dose=dose([r['Q1_entry'] for r in rows])),
                variants=variants,omega_initial=rows[0]['omega'],
                omega_peak=max(r['omega'] for r in rows),omega_final=rows[-1]['omega'],
                max_poisson_error=max(r['poisson_error'] for r in rows),max_tail=report['max_tail'],warning=report['warning'],native=report,
                note='Twelve signed spherical shells and the full inner ball reconstructed on the same active grid maximizer of the retained periodic field. Analytic finite-polynomial bounds use retained-source Parseval L1 and Fourier Hessian bounds. Sub-grid radii are not independently resolved fluid scales. All time integrals are quadratures; projection and transport residuals remain separate. No R3 proof or universal bound.')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--case',choices=['tg','mixed','random','shear','beltrami'],default='random')
    p.add_argument('--n',type=int,default=48);p.add_argument('--T',type=float,default=2.)
    p.add_argument('--nu',default='1/200');p.add_argument('--steps',type=int,default=800)
    p.add_argument('--amplitude',type=float,default=2.);p.add_argument('--seed',type=int,default=17)
    p.add_argument('--out',type=Path);p.add_argument('--selftest',action='store_true')
    p.add_argument('--replay',type=Path,help='Read a complete saved trajectory; do not evolve NS again')
    a=p.parse_args();selftest()
    if a.selftest:return
    if a.replay is not None:
        require(a.out is not None,'output required')
        report=analyse(a.replay)
        rows=[json.loads(line) for line in (a.replay/'anisotropy01_stream.jsonl').read_text().splitlines() if line.strip()]
        require(len(rows)==report['steps']+1,'truncated shell archive')
        t=np.array([r['t'] for r in rows])
        require(np.all(np.diff(t)>0) and abs(t[0])<1e-12 and abs(t[-1]-report['T'])<1e-10,'shell archive time mismatch')
        require(all(set(r['variants'])==set(rows[0]['variants']) for r in rows),'variant mismatch')
        for row in rows:
            for v in row['variants'].values():
                require(all(math.isfinite(x) for x in v.values()),'nonfinite archived variant')
                require(v['shell_reconstruction_error']<1e-9 and v['shell_bound_error']<1e-10,'archived shell audit failed')
        result=summarize(rows,report)
        result['replay_only']=True
        a.out.mkdir(parents=True,exist_ok=True)
        save(a.out/'anisotropy01_report.json',result)
        print('ANISOTROPY_REPLAY01_RESULT '+json.dumps(result,allow_nan=False),flush=True)
        return
    require(a.out is not None,'output required')
    rows=[]; R=0.; M0=None
    base=autoflag.load_base(); original=base.run; old_loader=autoflag.load_base
    def wrapped(*args,**kwargs):
        observer=kwargs['observer']
        def observe(row,ah,u,w,sw,lap,k,mask,q,dt,nu):
            nonlocal R,M0
            m,M0,R=audit(ah,u,w,lap,k,mask,q,nu,R,M0)
            m.update(t=float(row['t']),E=float(row['E']),Z=float(row['Z']))
            rows.append(m)
            z=m['variants']['a0.75_eps0.01']
            observer(dict(row,local_budget_A=z['A'],local_budget_Q=z['Q_physical'],
                          local_budget_Q_grid=z['Q_grid']),ah,u,w,sw,lap,k,mask,q,dt,nu)
        kwargs['observer']=observe
        return original(*args,**kwargs)
    autoflag.load_base=lambda:base; base.run=wrapped
    try:
        report=compute(a.out,dict(case=a.case,n=a.n,nu=a.nu,T=a.T,steps=a.steps,amplitude=a.amplitude,seed=a.seed))
    finally:
        base.run=original;autoflag.load_base=old_loader
        if rows and a.out.exists():
            (a.out/'anisotropy01_stream.jsonl').write_text(''.join(json.dumps(r,allow_nan=False)+'\n' for r in rows))
    require(len(rows)==a.steps+1,'truncated trajectory')
    result=summarize(rows,report)
    save(a.out/'anisotropy01_report.json',result)
    print('ANISOTROPY01_RESULT '+json.dumps(result,allow_nan=False),flush=True)

if __name__=='__main__':main()
