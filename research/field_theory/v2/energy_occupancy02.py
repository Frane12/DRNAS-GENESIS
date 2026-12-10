"""FIELD-ENERGY-OCCUPANCY02. Periodic scaled-domain Galerkin RK4 controls.
Run with NumPy and SciPy; physical integrals, not volume means.
These are scaled copies, not independent families or R3 simulations.
"""
import numpy as np
from scipy.fft import fftn, ifftn
import json

def run(n,s,dt0):
    L=2*np.pi/s; nu=.08
    x=np.arange(n)*2*np.pi/n; X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
    k0=np.fft.fftfreq(n,1/n)
    k=np.array(np.meshgrid(k0*s,k0*s,k0*s,indexing='ij'))
    k2=np.sum(k*k,axis=0); safe=np.where(k2==0,1,k2)
    mask=np.all(np.abs(k)<(n/3)*s,axis=0)
    axes=(1,2,3)
    def fft(a):return fftn(a,axes=axes,workers=2)
    def ifft(a):return ifftn(a,axes=axes,workers=2).real
    def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
    def curl(q):return 1j*cross(k,q)
    def project(q):return (q-k*np.sum(k*q,axis=0)/safe)*mask
    q=project(fft(s*np.array([-1.2*np.sin(Z),-4*np.sin(X),-4*np.sin(Y)-4*np.sin(X+Y)])))
    def rhs(q):return project(fft(cross(ifft(q),ifft(curl(q)))))-nu*k2*q
    def diag(q):
        u=ifft(q); w=ifft(curl(q)); wmag=np.sqrt(np.sum(w*w,axis=0)); vol=L**3
        return np.array([.5*vol*np.mean(np.sum(u*u,axis=0)),.5*vol*np.mean(wmag*wmag),wmag.max(),vol*np.mean(wmag>4*s*s)])
    h=dt0/s**2; T=.12/s**2; steps=round(T/h); data=[diag(q)]
    for _ in range(steps):
        a=rhs(q); b=rhs(q+h*a/2); c=rhs(q+h*b/2); d=rhs(q+h*c)
        q=project(q+h*(a+2*b+2*c+d)/6);data.append(diag(q))
    a=np.array(data); iz=np.trapezoid(a[:,1],dx=h); iv=np.trapezoid(a[:,3],dx=h)
    loss=a[0,0]-a[-1,0]; cost=nu*(4*s*s)**2*iv
    return dict(n=n,s=s,dt=h,T=T,E0=a[0,0],E1=a[-1,0],Amax=float(a[:,2].max()),V0=a[0,3],intV=iv,loss=loss,cost=cost,energy_defect=abs(loss-2*nu*iz),scaled_ratio=cost/loss)

if __name__=='__main__':
    for n,s,dt in [(32,1,.006),(32,2,.006),(32,4,.006),(32,8,.006),(48,1,.003),(48,4,.003)]:
        print(json.dumps(run(n,s,dt)),flush=True)
