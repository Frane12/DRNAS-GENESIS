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
def init(n,sign):
    K,X,mask=setup(n); x=np.arange(n)*2*np.pi/n; x,y,z=np.meshgrid(x,x,x,indexing='ij')
    u=np.array([.5*np.cos(z),np.cos(x),np.cos(x+y)-.0005*np.sin(2*x+y)])
    return sign*proj(fft(u),K,X)*mask

def rhs(U,K,X,mask,nu):
    adv=np.einsum('jxyz,ijxyz->ixyz',ifft(U),grad(U,K)); return -proj(fft(adv),K,X)*mask-nu*X*U

def diagnostic(U,K,X,mask,nu,sigma):
    n=U.shape[-1]; h=np.exp(-sigma*X/2); g=-np.expm1(-sigma*X); p=np.sum(abs(U/n**3)**2,axis=0)/2; E=p.sum(); F=(p*g).sum(); G=2*(p*X).sum(); D=2*nu*(p*X*g).sum(); f=F/E
    Udot=rhs(U,K,X,mask,nu); pdot=np.real(np.sum(np.conj(U)*Udot,axis=0))/n**6; Fdot=(pdot*g).sum(); Edot=pdot.sum(); fdot=(Fdot-f*Edot)/E
    u=ifft(U); v=ifft(U*h); A=grad(U*h,K); S=(A+A.swapaxes(0,1))/2; tau=ifft(fft(u[:,None]*u[None,:])*h)-v[:,None]*v[None,:]; J=-np.mean(np.sum(tau*S,axis=(0,1)))
    eig=np.linalg.eigvalsh(np.moveaxis(S,(0,1),(-2,-1))); L=max(0.,-eig[...,0].min()); C=.5*np.sqrt(np.sum(np.exp(-sigma*X)[mask&(X>0)])); cov=(p*X*g).sum()/E-(p*X).sum()/E*f
    return dict(E=E,F=F,G=G,J=J,D=D,f=f,L=L,C=C,energy_res=abs(Edot+nu*G),fraction_res=abs(fdot-J/E+2*nu*cov),tail_res=abs(Fdot-J+D),jensen_margin=D-2*nu/sigma*F*(-np.log1p(-f)),cov=cov,strain_margin=C*np.sqrt(G)-L,flux_margin=2*F*L-J)

def run(n,dt,sign,nu=.04,sigma=.12,T=.2):
    K,X,mask=setup(n); U=init(n,sign); rows=[]; steps=round(T/dt)
    for i in range(steps+1):
        rows.append(diagnostic(U,K,X,mask,nu,sigma))
        if i==steps: break
        a=rhs(U,K,X,mask,nu); b=rhs(U+dt*a/2,K,X,mask,nu); c=rhs(U+dt*b/2,K,X,mask,nu); d=rhs(U+dt*c,K,X,mask,nu); U=(U+dt*(a+2*b+2*c+d)/6)*mask
    a,b=rows[0],rows[-1]; C=a['C']; budget=2*C*np.sqrt(T*(a['E']-b['E'])/nu); bound=a['F']*np.exp(budget); work=dt*(sum(x['J'] for x in rows)-(a['J']+b['J'])/2)
    return dict(n=n,dt=dt,sign=sign,E0=a['E'],E1=b['E'],F0=a['F'],F1=b['F'],f0=a['f'],f1=b['f'],J0=a['J'],J1=b['J'],J_integral=work,F_upper=bound,exponent=budget,C=C,**{k:max(x[k] for x in rows) for k in ('energy_res','fraction_res','tail_res')},**{k:min(x[k] for x in rows) for k in ('jensen_margin','cov','strain_margin','flux_margin')})

if __name__=='__main__':
    print(json.dumps([run(n,dt,sign) for sign in (1,-1) for n,dt in ((16,.01),(16,.005),(24,.005))],indent=2))
