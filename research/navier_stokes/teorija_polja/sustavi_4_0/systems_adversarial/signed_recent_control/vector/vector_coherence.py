"""Independent vector signed source propagation, same velocity.
Separate physical, velocity-Galerkin e and observation-projection defect at same receiver.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import argparse,json,time
import numpy as np
from scipy import fft
def run(file,Q,dt,t0,t1,delta):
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
    def source(u,du):
        U=up(u);Ut=up(du);A=grad(U);At=grad(Ut);v=qi(U);vv=np.moveaxis(v,0,-1)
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
        er=Ut+qf(np.moveaxis(mv(A,vv),-1,0))+1j*pk*ph+nu*pk2*U;EA=grad(er)
        rg=deriv(-A@A)+deriv(-H);re=deriv(EA)
        for i in range(3):
            B=grad(1j*pk[i]*U);dg,ddg=deriv(B,True);rg-=nu*ddg

        phys=np.moveaxis(rg,-1,0);e=np.moveaxis(re,-1,0);ht=np.moveaxis(deriv(At),-1,0);h=np.moveaxis(g,-1,0)
        hh=qf(h)*pmask;phat=qf(phys)*pmask;ehat=qf(e)*pmask
        exact=(qf(ht)*pmask-prop(hh,v))*pmask;obs=exact-phat-ehat
        sources=np.concatenate([np.zeros_like(hh),phat,ehat,obs,(qf(np.linalg.norm(phys,axis=0))*pmask)[None]],axis=0)
        metrics=dict(physical_source_sup=float(abs(phys).max()),e_source_sup=float(abs(e).max()),observation_defect_sup=float(abs(qi(obs)).max()),h_projection_sup=float(abs(h-qi(hh)).max()))
        return hh,sources,metrics
    du=rhs(u);hh,S0,m=source(u,du);p=np.zeros((17,Q,Q,Q),complex);p[:4]=hh;rows=[];start=time.time()
    steps=round((t1-t0)/dt)
    def observe(i,hh,p,m):
        obs=qi(hh);allparts=qi(p);parts=allparts[:16].reshape(4,4,Q,Q,Q);actual=obs-parts[0];sumresp=parts[1:].sum(axis=0);norm=np.linalg.norm(actual,axis=0);ix=np.unravel_index(np.argmax(norm),norm.shape);at=(slice(None),)+ix;av=actual[at];n=av/max(float(norm[ix]),1e-300);dirs=[float(n@x[at]) for x in parts[1:]]
        return dict(t=t0+i*dt,actual=float(norm[ix]),physical=dirs[0],e=dirs[1],observation=dirs[2],reconstructed=float(sum(dirs)),closure_sup=float(np.linalg.norm(actual-sumresp,axis=0).max()),same_receiver_error=float(n@(actual-sumresp)[at]),physical_absolute_receiver=float(allparts[16][ix]),physical_vector_norm=float(np.linalg.norm(parts[1][at])),physical_coherence=float(np.linalg.norm(parts[1][at])/max(allparts[16][ix],1e-300)),receiver=list(map(int,ix)),direction=n.tolist(),actual_vector=av.tolist(),response_vectors=[x[at].tolist() for x in parts[1:]],separate_norm_max=[float(np.linalg.norm(x,axis=0).max()) for x in parts[1:]],**m)
    rows.append(observe(0,hh,p,m))
    for i in range(steps):
        a=du;ub=u+dt*a/2;b=rhs(ub);uc=u+dt*b/2;cc=rhs(uc);ud=u+dt*cc;d=rhs(ud);un=proj(u+dt*(a+2*b+2*cc+d)/6);dun=rhs(un)
        hh,S1,m=source(un,dun);mid=(S0+S1)/2
        pa=prop(p,qi(up(u)))+S0;pb=prop(p+dt*pa/2,qi(up(ub)))+mid;pc=prop(p+dt*pb/2,qi(up(uc)))+mid;pd=prop(p+dt*pc,qi(up(ud)))+S1
        p=(p+dt*(pa+2*pb+2*pc+pd)/6)*pmask;u=un;du=dun;S0=S1
        r=observe(i+1,hh,p,m);rows.append(r)
        if (i+1)%5==0 or i+1==steps:print(t0+(i+1)*dt,r['actual'],r['physical'],r['e'],r['observation'],r['closure_sup'],time.time()-start,flush=True)
    return dict(N=N,Q=Q,Kp=Kp,nu=nu,dt=dt,t0=t0,t1=t1,delta=delta,rows=rows)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--snapshot',required=True);p.add_argument('--Q',type=int,default=64);p.add_argument('--dt',type=float,default=.001);p.add_argument('--t0',type=float,default=.08);p.add_argument('--t1',type=float,default=.1);p.add_argument('--delta',type=float,default=1e-4);p.add_argument('--out',required=True);a=p.parse_args()
    r=run(a.snapshot,a.Q,a.dt,a.t0,a.t1,a.delta);open(a.out,'w').write(json.dumps(r,separators=(',',':')))

