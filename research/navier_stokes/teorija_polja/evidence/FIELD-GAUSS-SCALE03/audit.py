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

def diag(U,K,X,mask,nu,s):
    n=U.shape[-1]; h=np.exp(-s*X/2); g=-np.expm1(-s*X); u=ifft(U); v=ifft(U*h); A=grad(U*h,K); S=(A+A.swapaxes(0,1))/2
    tau=ifft(fft(u[:,None]*u[None,:])*h)-v[:,None]*v[None,:]
    tm=np.moveaxis(tau,(0,1),(-2,-1)); sm=np.moveaxis(S,(0,1),(-2,-1)); am=np.moveaxis(A,(0,1),(-2,-1)); ev=np.linalg.eigvalsh(tm); a=np.maximum(ev,0); roots=np.sqrt(a)
    cap=np.min(np.sum(np.abs(a[...,None,:]-a[...,:,None])*roots[...,None,:],axis=-1),axis=-1)/np.sqrt(s)
    pi=-np.sum(tm*sm,axis=(-2,-1)); tr=np.sum(a,axis=-1); L=-np.linalg.eigvalsh(sm)[...,0]; local=L*tr
    p=np.sum(abs(U/n**3)**2,axis=0)/2; E=p.sum(); F=(p*g).sum(); D=2*nu*(p*X*g).sum(); J=pi.mean(); Udot=rhs(U,K,X,mask,nu); Fdot=(np.real(np.sum(U.conj()*Udot,axis=0))/n**6*g).sum()
    return dict(E=E,F=F,D=D,J=J,cap=cap.mean(),local=local.mean(),globalcap=2*F*L.max(),combined=np.minimum(cap,local).mean(),positive=np.maximum(pi,0).mean(),gap=float(np.min(np.linalg.eigvalsh(tm-s*(am@am.swapaxes(-1,-2))))),cap_violation=float(np.max(abs(pi)-cap)),flux_res=abs(Fdot-J+D),trace_res=abs(tr.mean()-2*F))

def run(n,dt,case,nu=.04,s=.12,T=.2):
    K,X,mask=setup(n); U=init(n,case); rows=[]; steps=round(T/dt)
    for i in range(steps+1):
        rows.append(diag(U,K,X,mask,nu,s))
        if i==steps: break
        a=rhs(U,K,X,mask,nu); b=rhs(U+dt*a/2,K,X,mask,nu); c=rhs(U+dt*b/2,K,X,mask,nu); d=rhs(U+dt*c,K,X,mask,nu); U=(U+dt*(a+2*b+2*c+d)/6)*mask
    def integ(key): return dt*(sum(x[key] for x in rows)-(rows[0][key]+rows[-1][key])/2)
    return dict(case=case,n=n,dt=dt,snapshots=len(rows),F0=rows[0]['F'],F1=rows[-1]['F'],J0=rows[0]['J'],integrals={k:integ(k) for k in ('J','D','cap','local','globalcap','combined','positive')},balance_error=abs(rows[-1]['F']-rows[0]['F']-integ('J')+integ('D')),max_flux_res=max(x['flux_res'] for x in rows),max_trace_res=max(x['trace_res'] for x in rows),min_matrix_gap=min(x['gap'] for x in rows),max_cap_violation=max(x['cap_violation'] for x in rows))
if __name__=='__main__':
    results=[run(n,dt,case) for case in ('base','reverse','random') for n,dt in ((16,.01),(16,.005),(24,.005))]
    print(json.dumps(results,indent=2))
