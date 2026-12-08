import numpy as np
import json, hashlib
from itertools import product
from fractions import Fraction as Q
# Small periodic Galerkin experiment, not R3 and not native SAT.
# Full convolution on retained box via N>3K. Initial coefficients independent of N.
class Flow:
    def __init__(self,n,k):
        self.n=n; self.k=k
        f=np.fft.fftfreq(n,1/n)
        self.ks=np.stack(np.meshgrid(f,f,f,indexing='ij'),axis=-1)
        self.k2=np.sum(self.ks**2,axis=-1)[...,None]
        self.mask=(np.max(abs(self.ks),axis=-1)<=k)[...,None]
    def fft(self,x): return np.fft.fftn(x,axes=(0,1,2),norm='forward')
    def ifft(self,x): return np.fft.ifftn(x,axes=(0,1,2),norm='forward').real
    def proj(self,x): return self.mask*(x-self.ks*np.sum(x*self.ks,axis=-1,keepdims=True)/np.where(self.k2==0,1,self.k2))
    def curl(self,u): return 1j*np.cross(self.ks,u)
    def dot(self,a,b): return float(np.vdot(a,b).real)
    def initial(self,seed,kind):
        x,y,z=np.meshgrid(*[2*np.pi*np.arange(self.n)/self.n]*3,indexing='ij')
        rng=np.random.default_rng(seed); a=np.zeros(x.shape+(3,))
        modes=[(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1)]
        if kind==1: modes += [(2,1,0),(0,2,1),(1,0,2)]
        if kind==2: modes=[(1,1,0),(1,-1,0),(0,1,1),(1,0,1),(2,0,1),(1,2,0),(0,0,1),(1,1,1)]
        for i,j,k in modes:
            phase=i*x+j*y+k*z; a+=np.sin(phase)[...,None]*rng.normal(size=3)+np.cos(phase)[...,None]*rng.normal(size=3)
        u=self.proj(self.fft(a)); J=self.k2*u; N=self.nl(u); P=self.dot(J,N); q=self.dot(J,J)
        assert abs(P)>1e-8
        # Fix initial threshold .20 across seeds; this is a design constraint, not blind inference.
        return u*(.20*q/P)
    def nl(self,u): return self.proj(self.fft(np.cross(self.ifft(u),self.ifft(self.curl(u)))))
    def dnl(self,u,h): return self.proj(self.fft(np.cross(self.ifft(h),self.ifft(self.curl(u)))+np.cross(self.ifft(u),self.ifft(self.curl(h)))))
    def rhs(self,u,nu): return self.nl(u)-nu*self.k2*u
    def joint(self,u,h,nu): return self.rhs(u,nu),self.dnl(u,h)-nu*self.k2*h-self.k2*u
    def step(self,u,h,nu,dt):
        a,b=self.joint(u,h,nu);c,d=self.joint(u+dt*a/2,h+dt*b/2,nu);e,f=self.joint(u+dt*c/2,h+dt*d/2,nu);g,i=self.joint(u+dt*e,h+dt*f,nu)
        return u+dt*(a+2*c+2*e+g)/6,h+dt*(b+2*d+2*f+i)/6
    def step_u(self,u,nu,dt):
        a=self.rhs(u,nu); b=self.rhs(u+dt*a/2,nu);c=self.rhs(u+dt*b/2,nu);d=self.rhs(u+dt*c,nu)
        return u+dt*(a+2*b+2*c+d)/6
    def values(self,u,h,nu):
        J=self.k2*u; N=self.nl(u); q=self.dot(J,J)
        F=self.dot(J,N)-nu*q
        def du(v): return self.dot(self.k2*v,N)+self.dot(J,self.dnl(u,v))-2*nu*self.dot(J,self.k2*v)
        return np.array([F,-q,du(h),du(self.rhs(u,nu))])
    def run(self,seed,kind,nu,dt,T=.6,eps=1e-5):
        u=self.initial(seed,kind); h=np.zeros_like(u); um=u.copy(); up=u.copy()
        v0=self.values(u,h,nu); last=v0; t=0.; cross=None; maxerr=0.; maxrel=0.; maxcfl=0.; tm=tp=None; lm=self.values(um,h,nu-eps)[0]; lp=self.values(up,h,nu+eps)[0]
        for step in range(round(T/dt)):
            u,h=self.step(u,h,nu,dt); um=self.step_u(um,nu-eps,dt);up=self.step_u(up,nu+eps,dt); t+=dt
            maxcfl=max(maxcfl,float(np.max(np.linalg.norm(self.ifft(u),axis=-1)))*dt*self.n/(2*np.pi)); val=self.values(u,h,nu); Fm=self.values(um,np.zeros_like(um),nu-eps)[0]; Fp=self.values(up,np.zeros_like(up),nu+eps)[0]
            if tm is None and lm>0>=Fm: tm=t-dt+dt*lm/(lm-Fm)
            if tp is None and lp>0>=Fp: tp=t-dt+dt*lp/(lp-Fp)
            lm,lp=Fm,Fp
            fd=(Fp-Fm)/(2*eps); pred=val[1]+val[2]; maxerr=max(maxerr,abs(fd-pred)); maxrel=max(maxrel,abs(fd-pred)/max(1.,abs(fd)))
            if cross is None and last[0]>0>=val[0]:
                f=last[0]/(last[0]-val[0]); v=(1-f)*last+f*val; cross=dict(t=t-dt+f*dt,direct=v[1],memory=v[2],D=-v[3],dt_dnu=(v[1]+v[2])/(-v[3]),fnu=v[1]+v[2])
            last=val
        return dict(seed=seed,kind=kind,N=self.n,K=self.k,dt=dt,nu=nu,initial_F=v0[0],cross=cross,max_abs_tangent_fd_error=maxerr,max_scaled_tangent_fd_error=maxrel,final_F=last[0],max_cfl=maxcfl,root_fd=(tp-tm)/(2*eps) if tp is not None and tm is not None else None)
if __name__=='__main__':
    # Exact shear: F=-nu*k^4*A0^2*exp(-2nu*k²*t)/2; sign of F_nu flips at 2nu k²t=1.
    cnt=0
    for k,nu,t in product(range(1,5),[Q(1,32),Q(1,8),Q(1,2),Q(1)],[Q(i,16) for i in range(33)]):
        direct=-1; memory=2*nu*k*k*t
        assert (direct+memory>0)==(2*nu*k*k*t>1); cnt+=1
    rows=[]
    for seed,kind in [(1901,0),(1902,1),(1903,2)]:
        for nu in [.14,.18]:
            r=Flow(10,3).run(seed,kind,nu,.002,T=.3 if kind==0 else .2);rows.append(r); print(json.dumps(r),flush=True)
    # Refine one predeclared field/viscosity, separate temporal and spatial refinement.
    for n,k,dt in [(10,3,.001),(14,4,.002),(18,5,.002)]:
        r=Flow(n,k).run(1901,0,.18,dt,T=.3);rows.append(r);print(json.dumps(r),flush=True)
    print(json.dumps({'shear_rational_sign_checks':cnt,'rows':len(rows),'max_scaled_error':max(r['max_scaled_tangent_fd_error'] for r in rows)}))
