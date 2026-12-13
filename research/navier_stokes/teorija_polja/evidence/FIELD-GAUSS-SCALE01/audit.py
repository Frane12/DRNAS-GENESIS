import numpy as np
import json
from numpy.polynomial.legendre import leggauss
from functools import lru_cache

@lru_cache(None)
def setup(n):
    k=np.fft.fftfreq(n,1/n); K=np.array(np.meshgrid(k,k,k,indexing='ij')); k2=np.sum(K*K,axis=0); mask=np.max(abs(K),axis=0)<n/4
    return K,k2,mask

def fft(x): return np.fft.fftn(x,axes=(-3,-2,-1))
def ifft(x): return np.fft.ifftn(x,axes=(-3,-2,-1)).real
def proj(U,K,k2):
    return U-K*np.sum(K*U,axis=0)/np.where(k2==0,1,k2)
def heat(U,k2,s): return U*np.exp(-s*k2/2)
def ip(a,b): return np.mean(np.sum(a*b,axis=0))
def grad(U,K): return ifft(1j*K[None,...]*U[:,None,...])
def strain(U,K):
    g=grad(U,K); return (g+g.swapaxes(0,1))/2

def init(n,seed):
    K,k2,mask=setup(n); x=np.arange(n)*2*np.pi/n; x,y,z=np.meshgrid(x,x,x,indexing='ij')
    if seed==0:
        u=np.array([.5*np.cos(z),np.cos(x),np.cos(x+y)-.0005*np.sin(2*x+y)])
        U=fft(u)
    else:
        rng=np.random.default_rng(seed); u=np.zeros((3,n,n,n))
        for a in range(-3,4):
            for b in range(-3,4):
                for c in range(-3,4):
                    k=np.array([a,b,c]); ksq=k@k
                    if not (0<ksq<=9 and next(i for i in k if i!=0)>0): continue
                    A,B=rng.normal(size=(2,3)); A-=k*(k@A)/ksq; B-=k*(k@B)/ksq; phase=a*x+b*y+c*z
                    u+=np.exp(-.12*ksq)*(A[:,None,None,None]*np.cos(phase)+B[:,None,None,None]*np.sin(phase))
        U=fft(u); U/=np.sqrt(ip(u,u))
    return proj(U,K,k2)*mask

def nonlinear(U,K,k2,mask):
    u=ifft(U); g=grad(U,K); adv=np.einsum('jxyz,ijxyz->ixyz',u,g); return -proj(fft(adv),K,k2)*mask

def rk(U,dt,nu,K,k2,mask):
    def f(A): return nonlinear(A,K,k2,mask)-nu*k2*A
    a=f(U); b=f(U+dt*a/2); c=f(U+dt*b/2); d=f(U+dt*c); return (U+dt*(a+2*b+2*c+d)/6)*mask

def diag(U,s,K,k2,mask,nu):
    u=ifft(U); V=heat(U,k2,s); v=ifft(V); S=strain(V,K)
    T=ifft(heat(fft(u[:,None]*u[None,:]),k2,s))-v[:,None]*v[None,:]
    E=ip(u,u)/2; Es=ip(v,v)/2; F=E-Es
    J=-np.mean(np.sum(T*S,axis=(0,1)))
    G=np.mean(np.sum(grad(U,K)**2,axis=(0,1))); Gs=np.mean(np.sum(grad(V,K)**2,axis=(0,1)))
    N=nonlinear(U,K,k2,mask); dEs=ip(v,ifft(heat(N-nu*k2*U,k2,s)))
    nodes,weights=leggauss(12); Jint=0.; Tint=np.zeros_like(T)
    for node,weight in zip(nodes,weights):
        r=s*(node+1)/2; gr=grad(heat(U,k2,r),K); A=np.einsum('ikxyz,jkxyz->ijxyz',gr,gr); Sr=strain(heat(U,k2,2*s-r),K)
        Jint-=s*weight/2*np.mean(np.sum(A*Sr,axis=(0,1)))
        Tint+=s*weight/2*ifft(heat(fft(A),k2,s-r))
    return dict(E=E,Es=Es,F=F,J=J,G=G,Gs=Gs,trace_error=abs(np.mean(np.trace(T,axis1=0,axis2=1))-2*F),flux_error=abs(dEs+nu*Gs+J),heat_cov_error=np.max(abs(T-Tint)),scale_flux_error=abs(J-Jint),min_cov_eigen=float(np.min(np.linalg.eigvalsh(np.moveaxis(T,(0,1),(-2,-1))))))

def run(n,dt,seed,s=.12,nu=.04,T=.1):
    K,k2,mask=setup(n); U=init(n,seed); nsteps=round(T/dt); dt=T/nsteps
    start=diag(U,s+2*nu*T,K,k2,mask,nu); Js=[]; sample=[]
    for i in range(nsteps+1):
        t=i*dt; r=s+2*nu*(T-t); u=ifft(U); V=heat(U,k2,r); v=ifft(V); S=strain(V,K); Tau=ifft(heat(fft(u[:,None]*u[None,:]),k2,r))-v[:,None]*v[None,:]; Js.append(-np.mean(np.sum(Tau*S,axis=(0,1))))
        if i in (0,nsteps//2,nsteps): sample.append(diag(U,s,K,k2,mask,nu))
        if i<nsteps: U=rk(U,dt,nu,K,k2,mask)
    end=sample[-1]; integral=dt*(sum(Js)-.5*(Js[0]+Js[-1])); out=dict(n=n,dt=dt,seed=seed,E=end['E'],F=end['F'],J=end['J'],characteristic_error=abs(end['Es']-start['Es']+integral))
    for k in ('trace_error','flux_error','heat_cov_error','scale_flux_error'): out[k]=max(x[k] for x in sample)
    out['min_cov_eigen']=min(x['min_cov_eigen'] for x in sample)
    return out

if __name__=='__main__':
    rows=[run(n,dt,seed) for seed in (0,381045) for n,dt in ((24,.005),(24,.0025),(32,.0025))]
    print(json.dumps(rows,indent=2))
