"""Positive SSPRK2 observer on the same full velocity; physical source only.
Separate physical, velocity-Galerkin e and observation-projection defect at same receiver.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import argparse,json,time
import numpy as np
from scipy import fft
def run(file,Q,dt,t0,t1,receiver):
    snap=np.load(file);N=int(snap['N']);nu=float(snap['nu']);idx=int(np.argmin(abs(snap['times']-t0)));assert abs(float(snap['times'][idx])-t0)<1e-10
    u=snap['u'][idx].copy();j=int(snap['records'][idx]);lam=128.*4**j;snap.close()
    n=np.rint(fft.fftfreq(N)*N).astype(int);k=np.array(np.meshgrid(n,n,n,indexing='ij'));k2=np.sum(k*k,axis=0);inv=np.zeros_like(k2,dtype=float);inv[k2>0]=1/k2[k2>0];K=(N-1)//3;mask=np.max(abs(k),axis=0)<=K
    def I(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*N**3
    def F(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/N**3
    def proj(a):return (a-k*np.sum(k*a,axis=0)*inv)*mask
    def rhs(u):return proj(F(np.cross(I(u),I(1j*np.cross(k,u,axis=0)),axis=0)))-nu*k2*u
    pn=np.rint(fft.fftfreq(Q)*Q).astype(int);pk=np.array(np.meshgrid(pn,pn,pn,indexing='ij'));pk2=np.sum(pk*pk,axis=0);pinv=np.zeros_like(pk2,dtype=float);pinv[pk2>0]=1/pk2[pk2>0];ox=np.where(abs(n)<=K)[0];px=n[ox]%Q;Kp=(Q-K-1)//2;pmask=np.max(abs(pk),axis=0)<=Kp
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
    dot=lambda a,b:np.einsum('...i,...i->...',a,b);fdot=lambda a,b:np.einsum('...ij,...ij->...',a,b);mv=lambda a,b:np.einsum('...ij,...j->...i',a,b);trprod=lambda a,b:np.einsum('...ij,...ji->...',a,b);c=np.sqrt(2/9)
    def prop(P,v):
        adv=np.zeros_like(P.real)
        for i in range(3):adv+=v[i]*qi(1j*pk[i]*P)
        return (-qf(adv)-nu*pk2*P)*pmask
    def source(u):
        U=up(u);A=grad(U);v=qi(U)
        S=sym(A);w=curl(A);Sw=mv(S,w);P=dot(w,Sw);q=trprod(A,A);r2=fdot(A,A);d=r2+lam*lam
        Nvec=np.concatenate([P[...,None],c*q[...,None]*w],axis=-1);g=Nvec/d[...,None]**1.5
        def deriv(B,second=False):
            sb=sym(B);wb=curl(B);Pb=2*dot(wb,Sw)+dot(w,mv(sb,w));qb=2*trprod(A,B);ab=fdot(A,B);Nb=np.concatenate([Pb[...,None],c*(qb[...,None]*w+q[...,None]*wb)],axis=-1)
            gp=Nb/d[...,None]**1.5-3*ab[...,None]*Nvec/d[...,None]**2.5
            if not second:return gp
            Pbb=2*dot(wb,mv(S,wb))+4*dot(wb,mv(sb,w));qbb=2*trprod(B,B);bb=fdot(B,B)
            Nbb=np.concatenate([Pbb[...,None],c*(qbb[...,None]*w+2*qb[...,None]*wb)],axis=-1)
            return gp,Nbb/d[...,None]**1.5-6*ab[...,None]*Nb/d[...,None]**2.5+(-3*bb/d**2.5+15*ab*ab/d**3.5)[...,None]*Nvec
        ph=qf(q)*pinv;H=np.moveaxis(qi(-pk[:,None]*pk[None,:]*ph),(0,1),(-2,-1))

        rg=deriv(-A@A)+deriv(-H)
        for i in range(3):
            B=grad(1j*pk[i]*U);dg,ddg=deriv(B,True);rg-=nu*ddg


        phys=np.moveaxis(rg,-1,0)
        return np.concatenate([phys,np.linalg.norm(phys,axis=0)[None]],axis=0),v
    dx=2*np.pi/Q
    def step(p,v,h,S):
        # Every coefficient is nonnegative under CFL, and rows sum to one.
        center=1-h*(np.sum(abs(v),axis=0)/dx+6*nu/dx**2)
        assert np.min(center)>=-1e-14
        r=p*center
        for i in range(3):
            r+=np.roll(p,1,axis=i+1)*(h*np.maximum(v[i],0)/dx+h*nu/dx**2)
            r+=np.roll(p,-1,axis=i+1)*(h*np.maximum(-v[i],0)/dx+h*nu/dx**2)
        return r+h*S
    S0,v0=source(u);p=np.zeros((5,Q,Q,Q));rows=[];start=time.time();steps=round((t1-t0)/dt)
    def observe(i,p,cfl):
        norm=np.linalg.norm(p[:4],axis=0);ix=np.unravel_index(np.argmax(norm),norm.shape);at=(slice(None),)+ix;rx=tuple(receiver) if receiver else ix
        return dict(t=t0+i*dt,receiver=list(map(int,ix)),physical_norm=float(norm[ix]),absolute=float(p[4][ix]),coherence=float(norm[ix]/max(p[4][ix],1e-300)),fixed_receiver=list(map(int,rx)),fixed_norm=float(norm[rx]),fixed_absolute=float(p[4][rx]),fixed_coherence=float(norm[rx]/max(p[4][rx],1e-300)),triangle_violation=float(np.maximum(norm-p[4],0).max()),cfl=float(cfl))
    rows.append(observe(0,p,0))
    for i in range(steps):
        a=rhs(u);b=rhs(u+dt*a/2);cc=rhs(u+dt*b/2);d=rhs(u+dt*cc);un=proj(u+dt*(a+2*b+2*cc+d)/6)
        S1,v1=source(un)
        # Convex time interpolation of velocity and vector+norm forcing retains positivity.
        cfl=dt*(max(np.sum(abs(v0),axis=0).max(),np.sum(abs(v1),axis=0).max())/dx+6*nu/dx**2)
        nsub=max(1,int(np.ceil(cfl/.95)));h=dt/nsub
        for m in range(nsub):
            f=m/nsub;g=(m+1)/nsub;vv=(1-f)*v0+f*v1;ww=(1-g)*v0+g*v1;ss=(1-f)*S0+f*S1;tt=(1-g)*S0+g*S1
            p=.5*p+.5*step(step(p,vv,h,ss),ww,h,tt)
        r=observe(i+1,p,cfl/nsub);rows.append(r);u=un;S0=S1;v0=v1
        if (i+1)%5==0 or i+1==steps:print(r,time.time()-start,flush=True)
    return dict(N=N,Q=Q,dt=dt,nu=nu,t0=t0,t1=t1,rows=rows)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--snapshot',required=True);p.add_argument('--Q',type=int,default=64);p.add_argument('--dt',type=float,default=.001);p.add_argument('--t0',type=float,default=.12);p.add_argument('--t1',type=float,default=.141);p.add_argument('--receiver',type=int,nargs=3);p.add_argument('--out',required=True);a=p.parse_args()
    r=run(a.snapshot,a.Q,a.dt,a.t0,a.t1,a.receiver);open(a.out,'w').write(json.dumps(r,separators=(',',':')))

