"""Full 3D periodic Fourier-Galerkin NS, six-degree tensor and exact temporal jets.
No changes to NS dynamics. Mean spatial integrals; pressure from full q.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft
import argparse,json,time
def run(N,dt,T,sample,nu=.02,peak0=5.,case='irregular',jetparts=False,times=None):
    n=np.rint(fft.fftfreq(N)*N).astype(int);k=np.array(np.meshgrid(n,n,n,indexing='ij'));k2=np.sum(k*k,axis=0);inv=np.zeros_like(k2,dtype=float);inv[k2>0]=1/k2[k2>0];K=(N-1)//3;mask=np.max(abs(k),axis=0)<=K
    def I(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*N**3
    def F(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/N**3
    def proj(a):return (a-k*np.sum(k*a,axis=0)*inv)*mask
    def cross(a,b):return np.cross(a,b,axis=0)
    def w(u):return 1j*cross(k,u)
    def bil(u,v):return proj(F(cross(I(u),I(w(v)))))
    def rhs(u):return bil(u,u)-nu*k2*u
    ref=96;x=np.array(np.meshgrid(*([np.arange(ref)*2*np.pi/ref-np.pi]*3),indexing='ij'))
    def loc(c):return (x-np.array(c)[:,None,None,None]+np.pi)%(2*np.pi)-np.pi
    def bump(r,L):
        q=np.sum(r*r,axis=0)/L**2
        return np.exp(-q/np.maximum(1-q,1e-14))*(q<1)
    def impulse(c,width,axis):
        r=loc(c);q=np.sum((r/np.array(width)[:,None,None,None])**2,axis=0)
        return np.array(axis)[:,None,None,None]*np.exp(-q/2)*bump(r,2.95)
    V=impulse([-.55,.1,.24],[.65,.91,.72],[1,.2,-.4])+ .81*impulse([.44,.5,-.32],[.78,.6,.85],[-.3,1,.6])-.92*impulse([.28,-.72,.45],[.8,.67,.95],[.42,.3,1.])
    rk1=np.rint(fft.fftfreq(ref)*ref).astype(int);rk=np.array(np.meshgrid(rk1,rk1,rk1,indexing='ij'))
    VH=fft.fftn(V,axes=(-3,-2,-1),workers=2)/ref**3
    UH=1j*np.cross(rk,VH,axis=0);WH=1j*np.cross(rk,UH,axis=0);WH*=np.max(abs(rk),axis=0)<=31
    WR=fft.ifftn(WH,axes=(-3,-2,-1),workers=2).real*ref**3
    scale=peak0/np.sqrt(np.sum(WR**2,axis=0)).max();ix=n%ref
    u=proj(1j*np.cross(k,VH[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]],axis=0))*scale
    del V,x,UH,WH,WR,VH,rk
    # Polynomial spatial means use quadrature with Q>7K (full pressure degree 2K).
    Q=fft.next_fast_len(7*K+1);qn=np.rint(fft.fftfreq(Q)*Q).astype(int);qk=np.array(np.meshgrid(qn,qn,qn,indexing='ij'));qk2=np.sum(qk*qk,axis=0);qinv=np.zeros_like(qk2,dtype=float);qinv[qk2>0]=1/qk2[qk2>0]
    ox=np.where(abs(n)<=K)[0];px=n[ox]%Q
    def up(a):
        z=np.zeros(a.shape[:-3]+(Q,Q,Q),complex);z[...,px[:,None,None],px[None,:,None],px[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return z
    def qi(a):return fft.ifftn(a,axes=(-3,-2,-1),workers=2).real*Q**3
    def qf(a):return fft.fftn(a,axes=(-3,-2,-1),workers=2)/Q**3
    def grad(U):return np.moveaxis(qi(1j*U[:,None]*qk[None,:]),(0,1),(-2,-1))
    def sym(X):return (X+X.swapaxes(-1,-2))*.5
    def curl(A):return np.stack([A[...,2,1]-A[...,1,2],A[...,0,2]-A[...,2,0],A[...,1,0]-A[...,0,1]],axis=-1)
    def dot(x,y):return np.einsum('...i,...i->...',x,y)
    def mv(A,x):return np.einsum('...ij,...j->...i',A,x)
    def trprod(A,B):return np.einsum('...ij,...ji->...',A,B)
    def outer(a,b):return a[..., :,None]*b[...,None,:]
    def mean(a):return np.mean(a,axis=(0,1,2))
    def calc(As):
        # Taylor coefficients: no factorial inside convolution, output derivative n! * coefficient.
        J=len(As);ws=[curl(a) for a in As];Ss=[sym(a) for a in As]
        conv=lambda a,b,f:[sum(f(a[i],b[j-i]) for i in range(j+1)) for j in range(J)]
        Sw=conv(Ss,ws,mv);P=conv(ws,Sw,dot);qs=conv(As,As,trprod)
        T=conv(ws,Sw,lambda a,b:sym(outer(a,b)));ww=conv(ws,ws,outer);qq=conv(qs,qs,lambda a,b:a*b)
        # Integrate term-by-term to reduce memory.
        return np.array([sum(mean(P[i][...,None,None]*T[j-i])+(2/9)*mean(qq[i][...,None,None]*ww[j-i]) for i in range(j+1)) for j in range(J)])
    def dF(A,B,aux):
        w,S,Sw,P,q,T,ww=aux; b=curl(B);BS=sym(B); dSw=mv(BS,w)+mv(S,b);dP=dot(b,Sw)+dot(w,dSw);dq=2*trprod(A,B)
        return mean(dP[...,None,None]*T+P[...,None,None]*sym(outer(b,Sw)+outer(w,dSw))+(2/9)*(2*(q*dq)[...,None,None]*ww+(q*q)[...,None,None]*(outer(b,w)+outer(w,b))))
    def derivative_rate(A,B,A1,B1,aux,aux1):
        w,S,Sw,P,q,T,ww=aux;wt,St,Swt,Pt,qt,Tt,wwt=aux1
        b=curl(B);bt=curl(B1);BS=sym(B);BSt=sym(B1)
        dSw=mv(BS,w)+mv(S,b);dSwt=mv(BSt,w)+mv(BS,wt)+mv(St,b)+mv(S,bt)
        dP=dot(b,Sw)+dot(w,dSw);dPt=dot(bt,Sw)+dot(b,Swt)+dot(wt,dSw)+dot(w,dSwt)
        dq=2*trprod(A,B);dqt=2*(trprod(A1,B)+trprod(A,B1))
        dT=sym(outer(b,Sw)+outer(w,dSw));dTt=sym(outer(bt,Sw)+outer(b,Swt)+outer(wt,dSw)+outer(w,dSwt))
        dww=outer(b,w)+outer(w,b);dwwt=outer(bt,w)+outer(b,wt)+outer(wt,b)+outer(w,bt)
        X=dPt[...,None,None]*T+dP[...,None,None]*Tt+Pt[...,None,None]*dT+P[...,None,None]*dTt
        X+=(2/9)*(2*(qt*dq+q*dqt)[...,None,None]*ww+2*(q*dq)[...,None,None]*wwt+2*(q*qt)[...,None,None]*dww+(q*q)[...,None,None]*dwwt)
        return mean(X)
    def diag(u,t):
        u1=rhs(u);u2=bil(u1,u)+bil(u,u1)-nu*k2*u1
        U=up(u);U1=up(u1);A=grad(U);A1=grad(U1);A2=grad(up(u2))
        M,D,J=calc([A,A1,A2*.5]);J=2*J
        w0=curl(A);S=sym(A);Sw=mv(S,w0);P=dot(w0,Sw);q=trprod(A,A);T=sym(outer(w0,Sw));ww=outer(w0,w0);aux=(w0,S,Sw,P,q,T,ww)
        ph=qf(q)*qinv;H=np.moveaxis(qi(-qk[:,None]*qk[None,:]*ph),(0,1),(-2,-1));VA=nu*grad(-qk2*U)
        v=np.moveaxis(qi(U),0,-1);err=U1+qf(np.moveaxis(mv(A,v),-1,0))+1j*qk*ph+nu*qk2*U;EA=grad(err)
        parts={key:dF(A,B,aux) for key,B in [('geometry',-A@A),('pressure',-H),('viscosity',VA),('projection',EA)]}
        closure=np.max(abs(D-sum(parts.values())));jout={}
        if jetparts:
            wt=curl(A1);St=sym(A1);Swt=mv(St,w0)+mv(S,wt);Pt=dot(wt,Sw)+dot(w0,Swt);qt=2*trprod(A,A1)
            Tt=sym(outer(wt,Sw)+outer(w0,Swt));wwt=outer(wt,w0)+outer(w0,wt);aux1=(wt,St,Swt,Pt,qt,Tt,wwt)
            ph1=qf(qt)*qinv;H1=np.moveaxis(qi(-qk[:,None]*qk[None,:]*ph1),(0,1),(-2,-1));VA1=nu*grad(-qk2*U1)
            v1=np.moveaxis(qi(U1),0,-1);err1=up(u2)+qf(np.moveaxis(mv(A1,v)+mv(A,v1),-1,0))+1j*qk*ph1+nu*qk2*U1;EA1=grad(err1)
            jparts={key:derivative_rate(A,B,A1,B1,aux,aux1) for key,B,B1 in [('geometry',-A@A,-A1@A-A@A1),('pressure',-H,-H1),('viscosity',VA,VA1),('projection',EA,EA1)]}
            jout={'Jparts':{k:v.tolist() for k,v in jparts.items()},'Jclosure':float(np.max(abs(J-sum(jparts.values()))))}
        return dict(**jout,t=t,Z=float(np.sum(abs(w(u))**2)/2),M=M.tolist(),D=D.tolist(),J=J.tolist(),parts={k:v.tolist() for k,v in parts.items()},closure=float(closure))
    steps=int(round(T/dt));stride=max(1,int(round(sample/dt)));rows=[];start=time.time();ids=None if times is None else {int(round(x/dt)) for x in times}
    for i in range(steps+1):
        if (ids is None and i%stride==0) or (ids is not None and i in ids) or i==steps:
            r=diag(u,i*dt);rows.append(r);print(i*dt,np.linalg.eigvalsh(r['D'])[-1],r['closure'],time.time()-start,flush=True)
        if i==steps:break
        a=rhs(u);b=rhs(u+dt*a/2);c=rhs(u+dt*b/2);d=rhs(u+dt*c);u=proj(u+dt*(a+2*b+2*c+d)/6)
    return dict(N=N,dt=dt,T=T,sample=sample,Q=Q,nu=nu,rows=rows)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--N',type=int,default=32);p.add_argument('--dt',type=float,default=.004);p.add_argument('--T',type=float,default=1.92);p.add_argument('--sample',type=float,default=.06);p.add_argument('--out',required=True);p.add_argument('--jetparts',action='store_true');p.add_argument('--times',type=float,nargs='+');a=p.parse_args()
    r=run(a.N,a.dt,a.T,a.sample,jetparts=a.jetparts,times=a.times);open(a.out,'w').write(json.dumps(r,separators=(',',':')))
