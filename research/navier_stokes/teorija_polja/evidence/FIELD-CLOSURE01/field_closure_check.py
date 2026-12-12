import numpy as np
import json

def run(n,dt,sign):
    x=np.arange(n)*2*np.pi/n
    X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
    k=np.fft.fftfreq(n,1/n)
    K=np.array(np.meshgrid(k,k,k,indexing='ij'))
    k2=np.sum(K*K,axis=0); safe=np.where(k2==0,1,k2)
    mask=np.max(abs(K),axis=0)<n/3
    lo=k2<=4
    nu=.01; m=5
    u=np.array([np.zeros_like(X),np.cos(m*X),sign*np.cos(Y-m*X)])
    def fft(a):return np.fft.fftn(a,axes=(-3,-2,-1))
    def inv(a):return np.fft.ifftn(a,axes=(-3,-2,-1)).real
    def rhs(v):
        U=inv(v); w=inv(1j*np.cross(K,v,axisa=0,axisb=0,axisc=0))
        f=fft(np.cross(U,w,axisa=0,axisb=0,axisc=0))*mask
        f-=K*(np.sum(K*f,axis=0)/safe)
        return f-nu*k2*v
    v=fft(u)*mask; f=rhs(v)
    ini=inv(v*lo); ref=np.array([np.zeros_like(X),np.zeros_like(X),sign*.5*np.sin(Y)])
    d=inv(f*lo)
    err=np.max(abs(d-ref)); div=np.max(abs(inv(1j*np.sum(K*v,axis=0))))
    E=lambda v: .5*np.mean(np.sum(inv(v)**2,axis=0))
    E0=E(v); G=lambda v: np.sum(k2*np.sum(abs(v)**2,axis=0))/n**6
    integral=0.
    for _ in range(round(.04/dt)):
        a=rhs(v); vb=v+dt*a/2; b=rhs(vb); vc=v+dt*b/2; c=rhs(vc); vd=v+dt*c; dd=rhs(vd)
        integral+=dt*(G(v)+2*G(vb)+2*G(vc)+G(vd))/6
        v=v+dt*(a+2*b+2*c+dd)/6
    U=inv(v*lo)
    return dict(n=n,dt=dt,sign=sign,E0=E0,initial_coarse_max=float(np.max(abs(ini))),initial_div_max=float(div),tangent_error=float(err),coarse_sin_amplitude=float(2*np.mean(U[2]*np.sin(Y))),energy_balance_abs=float(abs(E(v)-E0+nu*integral)))
for n,dt in [(24,.002),(32,.002),(32,.001)]:
    for s in [1,-1]: print(json.dumps(run(n,dt,s)),flush=True)
