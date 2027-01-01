"""Memory-limited full 3DNS G/h diagnostic; all three vorticity and spatial axes.
A genuine velocity state is evolved once. Same actual state can be replayed at different observation Q.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft
from scipy.special import spherical_jn
import argparse,json,time,gc
def solve(N,dt,T,nu,nodes,out):
    n=np.rint(fft.fftfreq(N)*N).astype(int);k=np.array(np.meshgrid(n,n,n,indexing='ij'));k2=np.sum(k*k,axis=0);inv=np.zeros_like(k2,dtype=float);inv[k2>0]=1/k2[k2>0];K=(N-1)//3;mask=np.max(abs(k),axis=0)<=K
    def I(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*N**3
    def F(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/N**3
    def proj(a):return (a-k*np.sum(k*a,axis=0)*inv)*mask
    def rhs(u):return proj(F(np.cross(I(u),I(1j*np.cross(k,u,axis=0)),axis=0)))-nu*k2*u
    u=np.zeros((3,N,N,N),complex)
    pairs=[((1,0,0),(0,-2,1),(0,-1,-1)),((0,1,0),(-1,0,-2),(1,0,-1)),((0,0,1),(-2,1,0),(-1,-1,0)),((1,1,0),(-1,1,1),(2,-2,-1)),((1,0,1),(1,1,-1),(-2,-1,2)),((0,1,1),(0,-1,1),(1,2,-2)),((1,-1,1),(-3,-2,1),(-1,1,2))]
    for mode,a,b in pairs:
        h=-np.asarray(a)-1j*np.asarray(b);u[(slice(None),)+tuple(v%N for v in mode)]=h;u[(slice(None),)+tuple(-v%N for v in mode)]=h.conj()
    def Z(u):return float(np.sum(abs(1j*np.cross(k,u,axis=0))**2)/2)
    Z0=Z(u);rec=0;ss=[];us=[];records=[];zs=[];ids={int(round(t/dt)) for t in nodes};steps=round(T/dt)
    for i in range(steps+1):
        t=i*dt;z=Z(u);jumps=z>=2**(rec+1)*Z0
        if i in ids or jumps or i==steps:
            ss.append(t);us.append(u.copy());records.append(rec);zs.append(z);print('snapshot',N,t,z,rec,'PRE' if jumps else '',flush=True)
        if jumps:
            rec+=1;ss.append(t);us.append(u.copy());records.append(rec);zs.append(z)
        if i==steps:break
        a=rhs(u);b=rhs(u+dt*a/2);cc=rhs(u+dt*b/2);d=rhs(u+dt*cc);u=proj(u+dt*(a+2*b+2*cc+d)/6)
    np.savez(out,N=N,dt=dt,nu=nu,Z0=Z0,times=np.array(ss),u=np.array(us),records=np.array(records),Z=np.array(zs))
def evaluate(file,Q,out,ball_factor=2,delta=1e-4,only_times=None,fast_split=False):
    z=np.load(file);N=int(z['N']);nu=float(z['nu']);Z0=float(z['Z0']);dt=float(z['dt']);Vtor=(2*np.pi)**3;R0=Z0*Vtor
    n=np.rint(fft.fftfreq(N)*N).astype(int);k=np.array(np.meshgrid(n,n,n,indexing='ij'));k2=np.sum(k*k,axis=0);inv=np.zeros_like(k2,dtype=float);inv[k2>0]=1/k2[k2>0];K=(N-1)//3;mask=np.max(abs(k),axis=0)<=K
    def I(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*N**3
    def F(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/N**3
    def rhs(u):
        a=F(np.cross(I(u),I(1j*np.cross(k,u,axis=0)),axis=0));return (a-k*np.sum(k*a,axis=0)*inv)*mask-nu*k2*u
    pn=np.rint(fft.fftfreq(Q)*Q).astype(int);pk=np.array(np.meshgrid(pn,pn,pn,indexing='ij'));pk2=np.sum(pk*pk,axis=0);pinv=np.zeros_like(pk2,dtype=float);pinv[pk2>0]=1/pk2[pk2>0];ox=np.where(abs(n)<=K)[0];px=n[ox]%Q
    def up(a):
        b=np.zeros(a.shape[:-3]+(Q,Q,Q),complex);b[...,px[:,None,None],px[None,:,None],px[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return b
    def qi(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*Q**3
    def qf(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/Q**3
    def grad(U):
        out=np.empty((Q,Q,Q,3,3))
        for i in range(3):
            for j in range(3):out[...,i,j]=qi(1j*pk[j]*U[i])
        return out
    sym=lambda a:(a+a.swapaxes(-1,-2))*.5
    curl=lambda a:np.stack([a[...,2,1]-a[...,1,2],a[...,0,2]-a[...,2,0],a[...,1,0]-a[...,0,1]],axis=-1)
    dot=lambda a,b:np.einsum('...i,...i->...',a,b);fdot=lambda a,b:np.einsum('...ij,...ij->...',a,b);norm=lambda a:np.sqrt(dot(a,a));mv=lambda a,b:np.einsum('...ij,...j->...i',a,b);trprod=lambda a,b:np.einsum('...ij,...ji->...',a,b);c=np.sqrt(2/9)
    def common(A):
        S=sym(A);w=curl(A);Sw=mv(S,w);P=dot(w,Sw);q=trprod(A,A);r2=fdot(A,A)
        Nvec=np.concatenate([P[...,None],c*q[...,None]*w],axis=-1);return S,w,Sw,P,q,r2,Nvec
    def deriv(A,C,d,B,second=False):
        S,w,Sw,P,q,r2,Nvec=C;sb=sym(B);wb=curl(B);Pb=2*dot(wb,Sw)+dot(w,mv(sb,w));qb=2*trprod(A,B);ab=fdot(A,B)
        Nb=np.concatenate([Pb[...,None],c*(qb[...,None]*w+q[...,None]*wb)],axis=-1)
        gp=Nb/d[...,None]**1.5-3*ab[...,None]*Nvec/d[...,None]**2.5
        if not second:return gp
        Pbb=2*dot(wb,mv(S,wb))+4*dot(wb,mv(sb,w));qbb=2*trprod(B,B);bb=fdot(B,B)
        Nbb=np.concatenate([Pbb[...,None],c*(qbb[...,None]*w+2*qb[...,None]*wb)],axis=-1)
        gpp=Nbb/d[...,None]**1.5-6*ab[...,None]*Nb/d[...,None]**2.5+(-3*bb/d**2.5+15*ab*ab/d**3.5)[...,None]*Nvec
        return gp,gpp
    def Hess(q):
        ph=qf(q)*pinv;H=np.empty((Q,Q,Q,3,3))
        for i in range(3):
            for j in range(i,3):
                H[...,i,j]=qi(-pk[i]*pk[j]*ph);H[...,j,i]=H[...,i,j]
        return H,ph
    def ball_bounds(r2,ell,R):
        ah=qf(r2);kr=np.sqrt(pk2)*ell;fac=np.ones_like(kr);nz=kr>1e-4;fac[nz]=3*spherical_jn(1,kr[nz])/kr[nz];fac[~nz]=1-kr[~nz]**2/10+kr[~nz]**4/280
        bh=ah*fac
        # r² degree ≤2K: remove numerical roundoff outside the exact support.
        bh*=np.max(abs(pk),axis=0)<=2*K
        vol=4*np.pi*ell**3/3;scale=vol/R;lip=float(np.sum(np.sqrt(pk2)*abs(bh)));hess=float(np.sum(pk2*abs(bh)))
        q0=float(qi(bh).max());q1=q0;Qf=Q
        if ball_factor>1:
            Qf=fft.next_fast_len(Q*ball_factor);inds=np.where(abs(pn)<=2*K)[0];fx=pn[inds]%Qf
            pad=np.zeros((Qf,Qf,Qf),complex);pad[fx[:,None,None],fx[None,:,None],fx[None,None,:]]=bh[inds[:,None,None],inds[None,:,None],inds[None,None,:]]
            q1=float(fft.ifftn(pad,workers=2,overwrite_x=True).real.max()*Qf**3);del pad
        # At a global maximum the first derivative is zero; use second-order remainder.
        upper=min(q0+np.sqrt(3)*np.pi/Q*lip,q1+.5*hess*3*(np.pi/Qf)**2)
        return dict(gamma_sample=q0*scale,gamma_refined=q1*scale,gamma_upper=upper*scale,ball_Q=Qf,hess_bound=hess,ell=ell,ell_grid=ell/(2*np.pi/Q))
    rows=[];start=time.time()
    for u,t,j,Z in zip(z['u'],z['times'],z['records'],z['Z']):
        if only_times is not None and not any(abs(float(t)-a)<1e-10 for a in only_times):continue
        R=R0*2**int(j);ell=nu**2/(2*R);natural=(2*R)**2/nu**3;lam=128.*4**int(j)
        U=up(u);Ut=up(rhs(u));A=grad(U);At=grad(Ut);C=common(A);q=C[4];r2=C[5];v=np.moveaxis(qi(U),0,-1);H,ph=Hess(q);VA=grad(-nu*pk2*U)
        er=Ut+qf(np.moveaxis(mv(A,v),-1,0))+1j*pk*ph+nu*pk2*U;EA=grad(er)
        d=r2+lam*lam;g=C[-1]/d[...,None]**1.5;h=norm(g);Rphys=np.zeros_like(g);parts={}
        def add(name,B):
            X=deriv(A,C,d,B);return X
        for name,B in [('geometry',-A@A),('pressure',-H)]:
            X=add(name,B);Rphys+=X;parts[name]=float(norm(X).max());del X
        E=add('projection',EA);projection_aligned=np.divide(dot(g,E),h,out=np.zeros_like(h),where=h>0)
        gt=deriv(A,C,d,At);adv=np.zeros_like(A);vis=np.zeros_like(g);ggrad_sq=np.zeros_like(h);gdotgrad_sq=np.zeros_like(h)
        for i in range(3):
            B=grad(1j*pk[i]*U);adv+=B*v[...,i,None,None];dg,ddg=deriv(A,C,d,B,True);vis-=nu*ddg
            ggrad_sq+=dot(dg,dg);gdotgrad_sq+=dot(g,dg)**2;del B,dg,ddg
        Rphys+=vis;parts['viscosity']=float(norm(vis).max());RG=Rphys+E
        actual=deriv(A,C,d,At+adv-VA)+vis;closure=float(norm(RG-actual).max());del actual,adv
        Ghat=qf(np.moveaxis(g,-1,0));spec_adv=sum(v[...,i,None]*np.moveaxis(qi(1j*pk[i]*Ghat),0,-1) for i in range(3));spec_lap=np.moveaxis(qi(-nu*pk2*Ghat),0,-1)
        spectral=float(norm(gt+spec_adv-spec_lap-RG).max());del Ghat,spec_adv,spec_lap
        aligned=np.divide(dot(g,RG),h,out=np.zeros_like(h),where=h>0);aligned_phys=np.divide(dot(g,Rphys),h,out=np.zeros_like(h),where=h>0)
        # Smooth scalar regularization: independently compare physical chain source with spectral scalar PDE.
        regularized={}
        for de in [delta,delta*10]:
            hd=np.sqrt(h*h+de*de);hs=hd-de
            loss=nu*(ggrad_sq/hd-gdotgrad_sq/hd**3)
            source=dot(g,RG)/hd-loss
            hhat=qf(hs);hs_adv=sum(v[...,i]*qi(1j*pk[i]*hhat) for i in range(3));hs_lap=qi(-nu*pk2*hhat);hst=dot(g,gt)/hd
            regularized[str(de)]={'hmax':float(hs.max()),'positive_source_sup':float(np.maximum(source,0).max()),'negative_loss_mean':float(loss.mean()),'scalar_spectral_closure':float(np.max(abs(hst+hs_adv-hs_lap-source)))}
            del hd,hs,loss,source,hhat,hs_adv,hs_lap,hst
        # exact smooth split of full pressure and all three Hessian axes
        kap=2.5*(float(Z)/Z0)**.4/(1+int(j))**.4;ratio=np.sqrt(pk2)/kap
        low=np.where(ratio<=.5,1.,np.where(ratio>=1.,0.,.5*(1+np.cos(2*np.pi*(ratio-.5)))))
        Al=grad(U*low);Ah=A-Al;qm=2*trprod(Al,A)-trprod(Al,Al);qh=trprod(Ah,Ah)
        Hm,_=Hess(qm);Hh,_=Hess(qh)
        splitH=float(np.max(np.sqrt(fdot(H-Hm-Hh,H-Hm-Hh)))/max(np.max(np.sqrt(fdot(H,H))),1e-300))
        paid=deriv(A,C,d,-Al@A-Ah@Al)+deriv(A,C,d,-Hm);high=deriv(A,C,d,-Ah@Ah)+deriv(A,C,d,-Hh)
        del Hm,Hh,H,EA,At,VA
        if fast_split:
            vh=np.zeros_like(g)
            for i in range(3):
                Bh=grad(1j*pk[i]*U*(1-low));_,hh=deriv(A,C,d,Bh,True);vh-=nu*hh;del Bh,hh
            high+=vh;paid+=vis-vh;del vh
        else:
            for i in range(3):
                Bl=grad(1j*pk[i]*U*low);Bh=grad(1j*pk[i]*U*(1-low))
                _,hh=deriv(A,C,d,Bh,True);_,ll=deriv(A,C,d,Bl,True);_,plus=deriv(A,C,d,Bh+Bl,True);_,minus=deriv(A,C,d,Bh-Bl,True)
                high-=nu*hh;paid-=nu*(ll+(plus-minus)/2);del Bl,Bh,hh,ll,plus,minus
        splitG=float(norm(Rphys-paid-high).max()/max(norm(Rphys).max(),1e-300))
        paid_aligned=float(np.maximum(np.divide(dot(g,paid),h,out=np.zeros_like(h),where=h>0),0).max())
        high_aligned=float(np.maximum(np.divide(dot(g,high),h,out=np.zeros_like(h),where=h>0),0).max())
        # Free large vector/matrix buffers before scalar padded concentration calculation.
        row=dict(t=float(t),record=int(j),Z=float(Z),lambda_diag=lam,lambda_natural=natural,hmax=float(h.max()),G_closure=closure,G_spectral_closure=spectral,aligned_sup=float(np.maximum(aligned,0).max()),aligned_phys_sup=float(np.maximum(aligned_phys,0).max()),projection_aligned_sup=float(np.abs(projection_aligned).max()),G_phys_norm_sup=float(norm(Rphys).max()),parts_sup=parts,split_H_relative=splitH,split_G_relative=splitG,paid_aligned_sup=paid_aligned,high_aligned_sup=high_aligned,regularized=regularized,rmax=float(np.sqrt(r2.max())),natural_h_peak=float(norm(C[-1]/(r2+natural*natural)[...,None]**1.5).max()))
        del U,Ut,A,C,v,g,h,Rphys,RG,E,gt,vis,ggrad_sq,gdotgrad_sq,projection_aligned,aligned,aligned_phys,Al,Ah,qm,qh,paid,high
        gc.collect()
        row.update(ball_bounds(r2,ell,R));del r2
        rows.append(row);print('diag',N,Q,float(t),int(j),row['projection_aligned_sup'],row['G_spectral_closure'],row['gamma_refined'],time.time()-start,flush=True)
        open(out,'w').write(json.dumps(dict(N=N,Q=Q,dt=dt,nu=nu,fast_split=fast_split,rows=rows),separators=(',',':')))
    z.close()
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--mode',choices=['solve','evaluate'],required=True);p.add_argument('--N',type=int,default=80);p.add_argument('--Q',type=int,default=108);p.add_argument('--dt',type=float,default=.001);p.add_argument('--T',type=float,default=.16);p.add_argument('--nu',type=float,default=.02);p.add_argument('--nodes',nargs='+',type=float,default=[0,.04,.08,.12,.14,.16]);p.add_argument('--snapshot');p.add_argument('--out',required=True);p.add_argument('--ball-factor',type=int,default=2);p.add_argument('--delta',type=float,default=1e-4);p.add_argument('--only-times',nargs='+',type=float);p.add_argument('--fast-split',action='store_true');a=p.parse_args()
    if a.mode=='solve':solve(a.N,a.dt,a.T,a.nu,a.nodes,a.out)
    else:evaluate(a.snapshot,a.Q,a.out,a.ball_factor,a.delta,a.only_times,a.fast_split)
