"""WATER-03: periodic moist Boussinesq research prototype, not weather forecast.
Run alongside DRNAS_meteo_water02.py (or water02.py in repository).
Constant dry density; no background stratification, terrain, pressure work,
rotation, radiation, or open atmospheric forcing. Sedimentation wraps vertically.
Water-02 illustrative phase closure; momentum is full projected nonlinear NS.
"""
import numpy as np
import json
from pathlib import Path
try:
    from water02 import microphysics, saturation, enthalpy, CP, V,L,I,R,S
except ImportError:
    from DRNAS_meteo_water02 import microphysics, saturation, enthalpy, CP, V,L,I,R,S

class Box:
    def __init__(self,n,length=2400.,nu=10.,rho=1.):
        if n%2==0: raise ValueError('odd grid required')
        self.n=n; self.dx=length/n; self.nu=nu; self.rho=rho
        modes=np.fft.fftfreq(n)*n
        self.k=np.array(np.meshgrid(*(3*[2*np.pi*modes/length]),indexing='ij'))
        self.k2=(self.k**2).sum(axis=0); self.safe=np.where(self.k2==0,1,self.k2)
        self.mask=np.all(np.abs(self.k)<(2*np.pi/length)*n/3,axis=0)
        self.face_mult=[]
        for a in range(3):
            x=self.k[a]*self.dx/2
            self.face_mult.append(np.exp(1j*x)/np.sinc(x/np.pi))
    def fft(self,x): return np.fft.fftn(x,axes=(-3,-2,-1))
    def real(self,x): return np.fft.ifftn(x,axes=(-3,-2,-1)).real
    def proj(self,u):
        u=(u-self.k*np.sum(self.k*u,axis=0)/self.safe)*self.mask
        u[:,0,0,0]=0
        return u
    def rhs(self,u,b):
        v=self.real(u); w=self.real(1j*np.cross(self.k,u,axisa=0,axisb=0,axisc=0))
        f=np.cross(v,w,axisa=0,axisb=0,axisc=0); f[2]+=b
        a=self.proj(self.fft(f))-self.nu*self.k2*u
        # kinetic energy derivative per unit dry-air mass
        return a,float(np.mean(v[2]*b)-self.nu*np.sum(self.k2*np.sum(abs(u)**2,axis=0))/self.n**6)
    def momentum(self,u,b,dt):
        a,pa=self.rhs(u,b); d,pd=self.rhs(u+dt*a/2,b); e,pe=self.rhs(u+dt*d/2,b); f,pf=self.rhs(u+dt*e,b)
        return self.proj(u+dt*(a+2*d+2*e+f)/6),dt*(pa+2*pd+2*pe+pf)/6
    def transport(self,c,T,u,dt,fall):
        # Right-face fluxes. Face multipliers yield exact discrete divergence
        # equal to spectral divergence, up to roundoff, on odd periodic grids.
        face=np.array([self.real(u[a]*self.face_mult[a]) for a in range(3)])
        div=sum((face[a]-np.roll(face[a],1,axis=a))/self.dx for a in range(3))
        x=np.concatenate([c,T[None]],axis=0); falls=np.r_[fall,0.]
        speed=np.broadcast_to(face[:,None],(3,6,*T.shape)).copy(); speed[2]-=falls[:,None,None,None]
        sub=max(1,int(np.ceil(2*dt*sum(np.max(np.abs(speed[a])) for a in range(3))/self.dx/.8)))
        h=dt/sub
        for _ in range(sub):
            delta=np.zeros_like(x)
            for a in range(3):
                f=speed[a]*np.where(speed[a]>=0,x,np.roll(x,-1,axis=a+1))
                delta-=h/self.dx*(f-np.roll(f,1,axis=a+1))
            x+=delta
        if np.min(x[:5])<0: raise ArithmeticError('negative water')
        return x[:5],x[5],float(np.max(np.abs(div)))
    def buoyancy(self,c,T,Tref,qref):
        b=9.81*((T-Tref)/Tref+.61*(c[V]/self.rho-qref)-c[1:].sum(axis=0)/self.rho)
        return b-b.mean()

def run(n=15,dt=2.,phase=True,seed=1,end=120.,feedback=True):
    box=Box(n); rng=np.random.default_rng(seed); shape=(n,)*3
    x,y,z=np.meshgrid(*(3*[np.arange(n)*2*np.pi/n]),indexing='ij')
    # localized moist perturbation plus three-dimensional asymmetry
    blob=np.exp(2*(np.cos(x-2)+np.cos(y-3)+np.cos(z-3)-3))
    T=270.+.4*np.sin(z)+.1*np.cos(x+y)
    c=np.zeros((5,*shape)); c[V]=saturation(T)*(.78+.85*blob)
    c[S]=.00008*(1+np.cos(y+z)); c[R]=.00004*(1+np.sin(x-z))
    p=rng.uniform(0,2*np.pi,3)
    u=box.proj(box.fft(.08*np.array([np.sin(y+p[0]),np.sin(z+p[1]),np.sin(x+p[2])])) )
    H0=enthalpy(c,T,box.rho).mean(); M0=c.sum(axis=0).mean(); qref=c[V].mean()/box.rho; Tref=T.mean()
    E=lambda u: .5*np.mean(np.sum(box.real(u)**2,axis=0))
    E0=E(u); work=0.; errs=[0.,0.,0.,0.]; wmax=0.
    b0=box.buoyancy(c,T,Tref,qref); rows=[]
    for i in range(round(end/dt)):
        b=box.buoyancy(c,T,Tref,qref) if feedback else b0
        u,dwork=box.momentum(u,b,dt); work+=dwork
        c,T,div=box.transport(c,T,u,dt,(0,0,.2,5,1))
        if phase: c,T=microphysics(c,T,box.rho,dt)
        errs[0]=max(errs[0],abs(c.sum(axis=0).mean()-M0)/M0)
        errs[1]=max(errs[1],abs(enthalpy(c,T,box.rho).mean()-H0)/max(abs(H0),1))
        errs[2]=max(errs[2],div)
        errs[3]=max(errs[3],abs(E(u)-E0-work))
        wmax=max(wmax,np.max(box.real(u)[2]))
        if (i+1)%max(1,round(20/dt))==0:
            rows.append(dict(t=(i+1)*dt,wmax=float(np.max(box.real(u)[2])),E=float(E(u)),condensate=float(c[1:].sum(axis=0).mean())))
    assert errs[0]<1e-12 and errs[1]<1e-10 and errs[2]<1e-12 and c.min()>=0
    return dict(n=n,dt=dt,phase=phase,feedback=feedback,seed=seed,water_residual=errs[0],enthalpy_residual=errs[1],face_divergence=errs[2],kinetic_budget_error=errs[3],wmax=float(wmax),final_E=float(E(u)),final_T_max=float(T.max()),final_condensate=float(c[1:].sum(axis=0).mean()),history=rows)

if __name__=='__main__':
    out=[run(n,dt,ph,seed,feedback=fb) for n,dt,seed,ph,fb in [(15,2,1,True,True),(15,2,1,False,True),(15,2,1,True,False),(15,1,1,True,True),(21,2,1,True,True),(15,2,2,True,True),(15,2,2,False,True)]]
    print(json.dumps(out,indent=2))
