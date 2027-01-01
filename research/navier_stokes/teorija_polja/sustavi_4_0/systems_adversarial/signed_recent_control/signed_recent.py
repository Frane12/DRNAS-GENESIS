"""Actual 3D periodic Fourier-Galerkin NS and passive signed-response replay.
The observation normalization and restart do not change the fluid.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft
from scipy.special import spherical_jn
import argparse,json,time
def run(N,Q,dt,T,sample,nu=.02,lam0=128.,restart=.08,amplitude=1.,split_only=False,h_only=False):
    n=np.rint(fft.fftfreq(N)*N).astype(int);k=np.array(np.meshgrid(n,n,n,indexing='ij'));k2=np.sum(k*k,axis=0);inv=np.zeros_like(k2,dtype=float);inv[k2>0]=1/k2[k2>0];K=(N-1)//3;mask=np.max(abs(k),axis=0)<=K
    def I(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*N**3
    def F(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/N**3
    def proj(a):return (a-k*np.sum(k*a,axis=0)*inv)*mask
    def rhs(u):return proj(F(np.cross(I(u),I(1j*np.cross(k,u,axis=0)),axis=0)))-nu*k2*u
    u=np.zeros((3,N,N,N),complex)
    pairs=[((1,0,0),(0,-2,1),(0,-1,-1)),((0,1,0),(-1,0,-2),(1,0,-1)),((0,0,1),(-2,1,0),(-1,-1,0)),((1,1,0),(-1,1,1),(2,-2,-1)),((1,0,1),(1,1,-1),(-2,-1,2)),((0,1,1),(0,-1,1),(1,2,-2)),((1,-1,1),(-3,-2,1),(-1,1,2))]
    for mode,a,b in pairs:
        h=amplitude*(-np.asarray(a)-1j*np.asarray(b));u[(slice(None),)+tuple(v%N for v in mode)]=h;u[(slice(None),)+tuple(-v%N for v in mode)]=h.conj()
    pn=np.rint(fft.fftfreq(Q)*Q).astype(int);pk=np.array(np.meshgrid(pn,pn,pn,indexing='ij'));pk2=np.sum(pk*pk,axis=0);pinv=np.zeros_like(pk2,dtype=float);pinv[pk2>0]=1/pk2[pk2>0];ox=np.where(abs(n)<=K)[0];px=n[ox]%Q
    # Retained passive product is dealiased: 2*Kp+K<Q.
    Kp=(Q-K-1)//2;pmask=np.max(abs(pk),axis=0)<=Kp
    def up(a):
        z=np.zeros(a.shape[:-3]+(Q,Q,Q),complex);z[...,px[:,None,None],px[None,:,None],px[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return z
    def qi(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*Q**3
    def qf(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/Q**3
    def grad(U):return np.moveaxis(qi(1j*U[:,None]*pk[None,:]),(0,1),(-2,-1))
    sym=lambda a:(a+a.swapaxes(-1,-2))*.5
    curl=lambda a:np.stack([a[...,2,1]-a[...,1,2],a[...,0,2]-a[...,2,0],a[...,1,0]-a[...,0,1]],axis=-1)
    dot=lambda a,b:np.sum(a*b,axis=-1);fdot=lambda a,b:np.sum(a*b,axis=(-2,-1));norm=lambda a:np.sqrt(dot(a,a));mv=lambda a,b:np.einsum('...ij,...j->...i',a,b);trprod=lambda a,b:np.einsum('...ij,...ji->...',a,b)
    outer=lambda a,b:a[..., :,None]*b[...,None,:];so=lambda a,b:sym(outer(a,b));sc=lambda a:a[...,None,None];Vtor=(2*np.pi)**3;c=np.sqrt(2/9)
    def common(A):
        S=sym(A);w=curl(A);Sw=mv(S,w);P=dot(w,Sw);q=trprod(A,A);r2=fdot(A,A)
        Nvec=np.concatenate([P[...,None],c*q[...,None]*w],axis=-1)
        M=so(w,Sw);W=outer(w,w);pol=sc(P)*M+(2/9)*sc(q*q)*W
        return S,w,Sw,P,q,r2,Nvec,M,W,pol
    def fields(C,lam):
        d=C[5]+lam*lam;g=C[6]/d[...,None]**1.5;phi=C[-1]/sc(d**3)
        return d,g,phi
    def derivatives(A,C,L,B,second=False,full=True):
        S,w,Sw,P,q,r2,Nvec,M,W,pol=C;d,g,phi=L
        sb=sym(B);wb=curl(B);swb=mv(sb,w)+mv(S,wb);Pb=2*dot(wb,Sw)+dot(w,mv(sb,w));qb=2*trprod(A,B);ab=fdot(A,B)
        Nb=np.concatenate([Pb[...,None],c*(qb[...,None]*w+q[...,None]*wb)],axis=-1)
        gp=Nb/d[...,None]**1.5-3*ab[...,None]*Nvec/d[...,None]**2.5
        if full:
            Mb=so(wb,Sw)+so(w,swb);Wb=2*so(w,wb)
            polb=sc(Pb)*M+sc(P)*Mb+(2/9)*(sc(2*q*qb)*W+sc(q*q)*Wb)
            pp=polb/sc(d**3)-6*sc(ab/d**4)*pol
        else:pp=None
        if not second:return gp,pp
        Pbb=2*dot(wb,mv(S,wb))+4*dot(wb,mv(sb,w));qbb=2*trprod(B,B);bb=fdot(B,B)
        Nbb=np.concatenate([Pbb[...,None],c*(qbb[...,None]*w+2*qb[...,None]*wb)],axis=-1)
        gpp=Nbb/d[...,None]**1.5-6*ab[...,None]*Nb/d[...,None]**2.5+(-3*bb/d**2.5+15*ab*ab/d**3.5)[...,None]*Nvec
        if full:
            Mbb=2*so(wb,swb)+2*so(w,mv(sb,wb));Wbb=2*outer(wb,wb)
            polbb=sc(Pbb)*M+2*sc(Pb)*Mb+sc(P)*Mbb+(2/9)*(sc(2*qb*qb+2*q*qbb)*W+sc(4*q*qb)*Wb+sc(q*q)*Wbb)
            ppp=polbb/sc(d**3)-12*sc(ab/d**4)*polb+sc(48*ab*ab/d**5-6*bb/d**4)*pol
        else:ppp=None
        return gp,pp,gpp,ppp
    def observation(u,lam):
        A=grad(up(u));C=common(A);g=fields(C,lam)[1];h=norm(g)
        return np.moveaxis(np.concatenate([g,h[...,None]],axis=-1),-1,0)
    def prhs(P,v):
        adv=np.zeros_like(P.real)
        for i in range(3):adv+=v[i]*qi(1j*pk[i]*P)
        return (-qf(adv)-nu*pk2*P)*pmask
    Z=lambda u:float(np.sum(abs(1j*np.cross(k,u,axis=0))**2)/2)
    Z0=Z(u);R0=Z0*Vtor;record=0;lam=lam0;rows=[];jumps=[];window_t=0.;start_t=0.
    pcount=1 if h_only else 5
    def passive_initial(u,l):
        a=observation(u,l);return a[-1:] if h_only else a
    init=passive_initial(u,lam);passive=qf(init)*pmask;recent=None
    def sphere_avg_hat(ah,radius):
        kr=np.sqrt(pk2)*radius;factor=np.ones_like(kr);nz=kr>1e-4;factor[nz]=3*spherical_jn(1,kr[nz])/kr[nz];factor[~nz]=1-kr[~nz]**2/10+kr[~nz]**4/280
        return ah*factor
    def diagnostic(u,t,lam,record,passive,recent,start_t,window_t):
        U=up(u);Ut=up(rhs(u));A=grad(U);At=grad(Ut);v=np.moveaxis(qi(U),0,-1);C=common(A);r2=C[5];q=C[4];R=R0*2**record;Zphys=Z(u)*Vtor;ell=nu**2/(2*R);natural=(2*R)**2/nu**3
        ph=qf(q)*pinv;H=np.moveaxis(qi(-pk[:,None]*pk[None,:]*ph),(0,1),(-2,-1));VA=nu*grad(-pk2*U)
        er=Ut+qf(np.moveaxis(mv(A,v),-1,0))+1j*pk*ph+nu*pk2*U;EA=grad(er)
        ah=qf(r2);ballhat=sphere_avg_hat(ah,ell);ball=qi(ballhat);vol=4*np.pi*ell**3/3
        gamma=max(0.,float(ball.max())*vol/R);lip=float(np.sum(np.sqrt(pk2)*abs(ballhat)));gamma_upper=(float(ball.max())+np.sqrt(3)*np.pi/Q*lip)*vol/R
        dgamma=qi(sphere_avg_hat(ah,.5));gdiag=float(dgamma.max())*(4*np.pi*.5**3/3)/R
        out=dict(t=t,Z=Z(u),record=record,lambda_diag=lam,lambda_natural=natural,ell=ell,ell_grid=ell/(2*np.pi/Q),gamma_sample=gamma,gamma_upper=gamma_upper,gamma_ball05=gdiag,rmax=float(np.sqrt(r2.max())),record_X_integrand=R*Zphys/nu**3)
        # Reuse actual full velocity, spatial derivatives, and pressure for natural and diagnostic normalization.
        adv=np.zeros_like(A);Bs=[]
        for i in range(3):
            B=grad(1j*pk[i]*U);Bs.append(B);adv+=B*v[...,i,None,None]
        for label,l in [('diagnostic',lam),('natural',natural)]:
            L=fields(C,l);g=L[1];h=norm(g);phi=L[2]
            gp={};pp={}
            for name,B in [('geometry',-A@A),('pressure',-H),('projection',EA)]:
                gp[name],pp[name]=derivatives(A,C,L,B)
            g_mat,p_mat=derivatives(A,C,L,At+adv)
            g_vis,p_vis=derivatives(A,C,L,VA)
            g_chain=[];p_chain=[];gradgs=[]
            for B in Bs:
                x,y,xx,yy=derivatives(A,C,L,B,True);gradgs.append(x);g_chain.append(-nu*xx);p_chain.append(-nu*yy)
            gp['viscosity']=sum(g_chain);pp['viscosity']=sum(p_chain)
            RG=sum(gp.values());RP=sum(pp.values());RGphys=RG-gp['projection'];RPphys=RP-pp['projection']
            rawG,rawP=derivatives(A,C,L,At+adv-VA)
            closureG=float(np.max(norm(RG-(rawG+gp['viscosity']))));closureP=float(np.max(np.sqrt(fdot(RP-(rawP+pp['viscosity']),RP-(rawP+pp['viscosity'])))))
            aligned={k:np.divide(dot(g,x),h,out=np.zeros_like(h),where=h>0) for k,x in gp.items()}
            a=sum(aligned.values());a_phys=a-aligned['projection']
            # Pointwise dissipative direction term and independently spectral G response.
            loss=np.zeros_like(h)
            for x in gradgs:
                b=np.divide(dot(g,x),h,out=np.zeros_like(h),where=h>0);loss+=np.divide(nu*np.maximum(0,dot(x,x)-b*b),h,out=np.zeros_like(h),where=h>0)
            rec=dict(hmax=float(h.max()),G_abs_mean=float(np.mean(h)),G_reaction_sup=float(norm(RGphys).max()),G_reaction_all_sup=float(norm(RG).max()),Phi_reaction_sup=float(np.sqrt(fdot(RPphys,RPphys)).max()),Phi_reaction_all_sup=float(np.sqrt(fdot(RP,RP)).max()),G_material_sup=float(norm(g_mat).max()),Phi_material_sup=float(np.sqrt(fdot(p_mat,p_mat)).max()),G_closure=closureG,Phi_closure=closureP,aligned_positive_sup=float(np.maximum(a,0).max()),aligned_phys_positive_sup=float(np.maximum(a_phys,0).max()),projection_aligned_sup=float(np.abs(aligned['projection']).max()),angular_loss_mean=float(loss.mean()),aligned_signed_mean={k:float(x.mean()) for k,x in aligned.items()},G_parts_sup={k:float(norm(x).max()) for k,x in gp.items()},Phi_parts_sup={k:float(np.sqrt(fdot(x,x)).max()) for k,x in pp.items()},G_visc_axes_sup=[float(norm(x).max()) for x in g_chain],Phi_visc_axes_sup=[float(np.sqrt(fdot(x,x)).max()) for x in p_chain],R_G_L1=float(norm(RGphys).mean())*Vtor)
            if label=='natural':
                for p in (16/15,1.4):rec['G_ratio_p'+str(p)]=rec['G_reaction_all_sup']/max(l*gamma**p,1e-300)
                for p in (2.,2.8):rec['Phi_ratio_p'+str(p)]=rec['Phi_reaction_all_sup']/max(l*gamma**p,1e-300)
            else:
                Ghat=qf(np.moveaxis(g,-1,0));spec_adv=sum(v[...,i,None]*np.moveaxis(qi(1j*pk[i]*Ghat),0,-1) for i in range(3));spec_lap=np.moveaxis(qi(-nu*pk2*Ghat),0,-1);gt,_=derivatives(A,C,L,At,full=False)
                rec['spectral_G_closure']=float(norm(gt+spec_adv-spec_lap-RG).max())
                obs=np.moveaxis(np.concatenate([g,h[...,None]],axis=-1),-1,0)
                if h_only:obs=obs[-1:]
                phat=qf(obs);proj_obs=qi(phat*pmask);passive_obs=qi(passive);total=proj_obs-passive_obs
                rec.update(passive_projection_h=float(abs(obs[-1]-proj_obs[-1]).max()),signed_h_response=float(np.maximum(total[-1],0).max()),passive_h_min=float(passive_obs[-1].min()),segment_start=start_t)
                if not h_only:rec.update(passive_projection_G=float(norm(np.moveaxis(obs[:4]-proj_obs[:4],0,-1)).max()),signed_G_response=float(norm(np.moveaxis(total[:4],0,-1)).max()))
                if recent is not None:
                    pr=qi(recent);old=pr-passive_obs;young=proj_obs-pr
                    rec.update(age_window=t-window_t,old_h_positive=float(np.maximum(old[-1],0).max()),recent_h_positive=float(np.maximum(young[-1],0).max()),age_closure=float(abs(total-old-young).max()))
                    ih=np.unravel_index(np.argmax(total[-1]),total[-1].shape)
                    rec['same_h_receiver']=[float(total[-1][ih]),float(old[-1][ih]),float(young[-1][ih])]
                    if not h_only:
                        rec.update(old_G=float(norm(np.moveaxis(old[:4],0,-1)).max()),recent_G=float(norm(np.moveaxis(young[:4],0,-1)).max()))
                        ig=np.unravel_index(np.argmax(norm(np.moveaxis(total[:4],0,-1))),total[-1].shape)
                        tv=total[(slice(0,4),)+ig];ov=old[(slice(0,4),)+ig];yv=young[(slice(0,4),)+ig];direction=tv/max(np.linalg.norm(tv),1e-300)
                        rec['same_G_receiver']=[float(np.linalg.norm(tv)),float(direction@ov),float(direction@yv)]
            if split_only and label=='diagnostic':
                kap=2.5*(Z(u)/Z0)**.4/(1+record)**.4;ratio=np.sqrt(pk2)/kap
                low=np.where(ratio<=.5,1.,np.where(ratio>=1.,0.,.5*(1+np.cos(2*np.pi*(ratio-.5)))))
                Al=grad(U*low);Ah=A-Al;qm=2*trprod(Al,A)-trprod(Al,Al);qh=trprod(Ah,Ah)
                def Hess(qs):return np.moveaxis(qi(-pk[:,None]*pk[None,:]*(qf(qs)*pinv)),(0,1),(-2,-1))
                Hm=Hess(qm);Hh=Hess(qh)
                gl,pl=derivatives(A,C,L,-Al@A-Ah@Al);gh,phh=derivatives(A,C,L,-Ah@Ah)
                gm,pm=derivatives(A,C,L,-Hm);gpp,ppp=derivatives(A,C,L,-Hh)
                vhg=[];vhp=[];vmg=[];vmp=[]
                for axis,B in enumerate(Bs):
                    Bl=grad(1j*pk[axis]*U*low);Bh=B-Bl
                    _,_,hG,hP=derivatives(A,C,L,Bh,True);_,_,lG,lP=derivatives(A,C,L,Bl,True)
                    _,_,plusG,plusP=derivatives(A,C,L,Bh+Bl,True);_,_,minusG,minusP=derivatives(A,C,L,Bh-Bl,True)
                    vhg.append(-nu*hG);vhp.append(-nu*hP);vmg.append(-nu*(lG+(plusG-minusG)/2));vmp.append(-nu*(lP+(plusP-minusP)/2))
                paid=gl+gm+sum(vmg);high=gh+gpp+sum(vhg);paidP=pl+pm+sum(vmp);highP=phh+ppp+sum(vhp)
                rec['split']={'q_relative':float(np.max(abs(q-qm-qh))/max(np.max(abs(q)),1e-300)),'H_relative':float(np.max(np.sqrt(fdot(H-Hm-Hh,H-Hm-Hh)))/max(np.max(np.sqrt(fdot(H,H))),1e-300)),
                    'G_reconstruction_relative':float(norm(RGphys-paid-high).max()/max(norm(RGphys).max(),1e-300)),'Phi_reconstruction_relative':float(np.sqrt(fdot(RPphys-paidP-highP,RPphys-paidP-highP)).max()/max(np.sqrt(fdot(RPphys,RPphys)).max(),1e-300)),
                    'G_paid_sup':float(norm(paid).max()),'G_high_sup':float(norm(high).max()),'G_mixed_pressure_sup':float(norm(gm).max()),'G_mixed_visc_sup':float(norm(sum(vmg)).max()),'Phi_mixed_pressure_sup':float(np.sqrt(fdot(pm,pm)).max()),'Phi_mixed_visc_sup':float(np.sqrt(fdot(sum(vmp),sum(vmp))).max()),
                    'G_paid_aligned_sup':float(np.maximum(np.divide(dot(g,paid),h,out=np.zeros_like(h),where=h>0),0).max()),'G_high_aligned_sup':float(np.maximum(np.divide(dot(g,high),h,out=np.zeros_like(h),where=h>0),0).max())}

            out[label]=rec
        return out
    steps=round(T/dt);stride=max(1,round(sample/dt));restart_step=round(restart/dt)
    for i in range(steps+1):
        t=i*dt;z=Z(u)
        if z>=2**(record+1)*Z0:
            old=diagnostic(u,t,lam,record,passive,recent,start_t,window_t);rows.append(old);o=observation(u,lam)
            record+=1;lam*=4;new=observation(u,lam);rat=np.divide(new[4],o[4],out=np.zeros_like(new[4]),where=o[4]>0)
            jumps.append(dict(t=t,record=record,diag_ratio=float(rat.max()),formula_ratio=float(((old['rmax']**2+(lam/4)**2)/(old['rmax']**2+lam**2))**1.5),natural_formula_ratio=float(((old['rmax']**2+old['lambda_natural']**2)/(old['rmax']**2+16*old['lambda_natural']**2))**1.5),natural_pointwise_contraction_bound=(2/17)**1.5))
            passive=qf(new[-1:] if h_only else new)*pmask;recent=None;start_t=t
            rows.append(diagnostic(u,t,lam,record,passive,recent,start_t,window_t))
        if i==restart_step and not split_only:
            recent=qf(passive_initial(u,lam))*pmask;window_t=t
        if i%stride==0 or i==steps:
            if split_only:passive=qf(passive_initial(u,lam))*pmask
            r=diagnostic(u,t,lam,record,passive,recent,start_t,window_t);rows.append(r);print(N,Q,t,z,r['diagnostic'].get('signed_G_response',r['diagnostic']['signed_h_response']),r['diagnostic']['G_closure'],time.time()-clock,flush=True)
        if i==steps:break
        if split_only:
            a=rhs(u);b=rhs(u+dt*a/2);cc=rhs(u+dt*b/2);d=rhs(u+dt*cc);u=proj(u+dt*(a+2*b+2*cc+d)/6);continue
        # Identical RK4 velocity stages; linear passive variables do not feed back.
        ps=passive if recent is None else np.concatenate([passive,recent],axis=0)
        a=rhs(u);pa=prhs(ps,qi(up(u)))
        ub=u+dt*a/2;b=rhs(ub);pb=prhs(ps+dt*pa/2,qi(up(ub)))
        uc=u+dt*b/2;cc=rhs(uc);pc=prhs(ps+dt*pb/2,qi(up(uc)))
        ud=u+dt*cc;d=rhs(ud);pd=prhs(ps+dt*pc,qi(up(ud)))
        u=proj(u+dt*(a+2*b+2*cc+d)/6);ps=(ps+dt*(pa+2*pb+2*pc+pd)/6)*pmask
        passive=ps[:pcount]
        if recent is not None:recent=ps[pcount:]
    return dict(N=N,Q=Q,K=K,Kp=Kp,dt=dt,T=T,sample=sample,nu=nu,lambda0=lam0,amplitude=amplitude,real_records=record,split_only=split_only,h_only=h_only,rows=rows,jumps=jumps)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--N',type=int,default=32);p.add_argument('--Q',type=int,default=48);p.add_argument('--dt',type=float,default=.001);p.add_argument('--T',type=float,default=.16);p.add_argument('--sample',type=float,default=.02);p.add_argument('--nu',type=float,default=.02);p.add_argument('--lam0',type=float,default=128);p.add_argument('--restart',type=float,default=.08);p.add_argument('--amplitude',type=float,default=1);p.add_argument('--out',required=True);p.add_argument('--split-only',action='store_true');p.add_argument('--h-only',action='store_true');a=p.parse_args()
    clock=time.time();r=run(a.N,a.Q,a.dt,a.T,a.sample,a.nu,a.lam0,a.restart,a.amplitude,a.split_only,a.h_only);open(a.out,'w').write(json.dumps(r,separators=(',',':')))
