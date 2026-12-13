import numpy as np
import json
from functools import lru_cache

@lru_cache(None)
def setup(n):
    k=np.fft.fftfreq(n,1/n); K=np.array(np.meshgrid(k,k,k,indexing='ij')); X=np.sum(K*K,axis=0); mask=np.max(abs(K),axis=0)<n/4
    return K,X,mask

def fft(x): return np.fft.fftn(x,axes=(-3,-2,-1))
def ifft(x): return np.fft.ifftn(x,axes=(-3,-2,-1)).real
def proj(U,K,X): return U-K*np.sum(K*U,axis=0)/np.where(X==0,1,X)
def grad(U,K): return ifft(1j*U[:,None]*K[None])
def init(n,case):
    K,X,mask=setup(n); x=np.arange(n)*2*np.pi/n; x,y,z=np.meshgrid(x,x,x,indexing='ij')
    if case in ('base','reverse'):
        u=np.array([.5*np.cos(z),np.cos(x),np.cos(x+y)-.0005*np.sin(2*x+y)])
        if case=='reverse': u=-u
    else:
        rng=np.random.default_rng(20261213); u=np.zeros((3,n,n,n))
        for a,b,c in [(1,0,0),(0,1,1),(1,1,0),(1,0,2),(2,1,0),(1,2,1),(2,0,1),(0,2,2),(2,2,1)]:
            k=np.array([a,b,c]); A,B=rng.normal(size=(2,3)); A-=k*(k@A)/(k@k); B-=k*(k@B)/(k@k); phase=a*x+b*y+c*z
            u+=A[:,None,None,None]*np.cos(phase)+B[:,None,None,None]*np.sin(phase)
        u/=np.sqrt(np.mean(np.sum(u*u,axis=0)))
    return proj(fft(u),K,X)*mask

def rhs(U,K,X,mask,nu):
    return -proj(fft(np.einsum('jxyz,ijxyz->ixyz',ifft(U),grad(U,K))),K,X)*mask-nu*X*U

def contract(A,B): return np.sum(A*B,axis=(-2,-1))
def diag(U,K,X,mask,nu,s):
    n=U.shape[-1]; h=np.exp(-s*X/2); g=-np.expm1(-s*X); u=ifft(U); v=ifft(U*h); A=grad(U*h,K)
    G=np.moveaxis(A,(0,1),(-2,-1)); S=(G+G.swapaxes(-1,-2))/2; B=G@G.swapaxes(-1,-2)
    tau=np.moveaxis(ifft(fft(u[:,None]*u[None,:])*h)-v[:,None]*v[None,:],(0,1),(-2,-1)); R=tau-s*B
    om=np.stack([G[...,2,1]-G[...,1,2],G[...,0,2]-G[...,2,0],G[...,1,0]-G[...,0,1]],axis=-1)
    P=np.mean(np.einsum('...i,...ij,...j->...',om,S,om)); J=-contract(tau,S).mean(); W=-contract(R,S).mean()
    re=np.linalg.eigvalsh(R); se=np.linalg.eigvalsh(S); te=np.linalg.eigvalsh(tau); L=-se[...,0]; tr=np.trace(R,axis1=-2,axis2=-1); loc=(L*tr).mean(); eig=(-np.sum(re*se[...,::-1],axis=-1)).mean()
    ar=np.maximum(te,0); roots=np.sqrt(ar); cap=np.min(np.sum(np.abs(ar[...,None,:]-ar[...,:,None])*roots[...,None,:],axis=-1),axis=-1)/np.sqrt(s); old=np.minimum(cap,L*ar.sum(axis=-1)).mean()
    p=np.sum(abs(U/n**3)**2,axis=0)/2; F=(p*g).sum(); D=2*nu*(p*X*g).sum(); Gs=2*(p*X*h*h).sum(); mass=2*F-s*Gs
    return dict(F=F,D=D,J=J,P=s*P,W=W,local=s*P+loc,eig=s*P+eig,old=old,global_bound=s*P+L.max()*mass,absorb=s*L.max()/(2*nu),decomp_error=abs(J-s*P-W),betchov_error=abs(contract(B,S).mean()+P),trace_error=abs(tr.mean()-mass),min_psd=float(re.min()),eig_margin=eig-W,local_margin=loc-W,absorb_margin=s*D/(2*nu)-mass)

def run(n,dt,case,nu=.04,s=.12,T=.2):
    K,X,mask=setup(n); U=init(n,case); rows=[]; steps=round(T/dt); stride=2
    for i in range(steps+1):
        if i%stride==0: rows.append(diag(U,K,X,mask,nu,s))
        if i==steps: break
        a=rhs(U,K,X,mask,nu); b=rhs(U+dt*a/2,K,X,mask,nu); c=rhs(U+dt*b/2,K,X,mask,nu); d=rhs(U+dt*c,K,X,mask,nu); U=(U+dt*(a+2*b+2*c+d)/6)*mask
    def integ(k): return dt*stride*(sum(x[k] for x in rows)-(rows[0][k]+rows[-1][k])/2)
    I={k:integ(k) for k in ('D','J','P','W','local','eig','old','global_bound')}
    return dict(n=n,dt=dt,case=case,snapshots=len(rows),F0=rows[0]['F'],F1=rows[-1]['F'],integrals=I,**{k:max(x[k] for x in rows) for k in ('decomp_error','betchov_error','trace_error','absorb')},**{k:min(x[k] for x in rows) for k in ('min_psd','eig_margin','local_margin','absorb_margin')})

if __name__=='__main__':
    results=[run(n,dt,case) for n,dt in ((16,.01),(16,.005),(24,.005),(32,.005)) for case in ('base','reverse','random')]
    print(json.dumps(results,indent=2))
