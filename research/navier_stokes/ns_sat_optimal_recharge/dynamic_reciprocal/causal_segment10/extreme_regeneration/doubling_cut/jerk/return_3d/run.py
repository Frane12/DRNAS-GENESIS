import os, sys, json, time, numpy as np
from scipy.fft import fftn, ifftn, fftfreq
from scipy.integrate import cumulative_trapezoid, simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
NU=.001; b=.03; c1=.045; c2=.035; eps=.005
THREADS=3
def grid(shape):
    ks = np.meshgrid(*[fftfreq(n,1/n) for n in shape],indexing='ij',sparse=True)
    k2=sum(k*k for k in ks)
    cut=np.ones(shape,dtype=bool)
    for k,n in zip(ks,shape):cut &= abs(k)<n/3
    return ks,k2,cut
def fft(a):return fftn(a,axes=(-3,-2,-1),workers=THREADS)
def inv(a):return ifftn(a,axes=(-3,-2,-1),workers=THREADS).real
def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def curl(a,k):
    return 1j*np.array([k[1]*a[2]-k[2]*a[1],k[2]*a[0]-k[0]*a[2],k[0]*a[1]-k[1]*a[0]])
def proj(a,k,k2):
    d=sum(k[i]*a[i] for i in range(3))/np.where(k2==0,1,k2)
    return a-np.array([ki*d for ki in k])
def initial(shape,k,k2,cut):
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n for n in shape],indexing='ij',sparse=True)
    u=np.array([np.broadcast_to(np.sin(y)+eps*np.sin(z),shape),np.broadcast_to(eps*np.sin(x)*np.cos(z),shape),np.broadcast_to(.48*np.cos(6*x-.8*np.sin(y))+np.cos(x+4*np.sin(y)),shape)])
    a=proj(fft(u),k,k2)*cut
    a[:,0,0,0]=0
    return a
def rhs(a,k,k2,cut):
    q=inv(a); om=inv(curl(a,k))
    return proj(fft(cross(q,om)),k,k2)*cut-NU*k2*a
def evol(shape,dt,tend,save_dt,tag):
    k,k2,cut=grid(shape); a=initial(shape,k,k2,cut); N=np.prod(shape); out=[]; m=round(save_dt/dt); n=int(round(tend/dt)); assert abs(m*dt-save_dt)<1e-10
    start=time.time()
    for i in range(n+1):
        if i%m==0 or i==n:
            t=i*dt
            v=rhs(a,k,k2,cut)
            Z=np.sum(k2*abs(a)**2).real/N**2
            zp=2*np.vdot(k2*a,v).real/N**2
            U=np.vdot(a,a).real/N**2
            out.append((t,Z,zp,U))
            # store only the cutoff spectral coefficients with their index map; no state reset.
            if i%(m*10)==0 or i==n: print(tag, t,Z, 'sec', round(time.time()-start,1),flush=True)
            np.savez_compressed(f'{tag}/state_{i:05d}.npz',t=t,ah=a[:,cut]/N)
        if i==n:break
        a1=rhs(a,k,k2,cut);a2=rhs(a+dt*a1/2,k,k2,cut);a3=rhs(a+dt*a2/2,k,k2,cut);a4=rhs(a+dt*a3,k,k2,cut)
        a+=dt*(a1+2*a2+2*a3+a4)/6
    np.savetxt(f'{tag}/history.csv',out,delimiter=',',header='t,Z,Zp,U',comments='')
    json.dump(dict(shape=shape,dt=dt,tend=tend,save_dt=save_dt,nu=NU,eps=eps,b=b,c1=c1,c2=c2),open(f'{tag}/config.json','w'))
if __name__=='__main__':
    tag=sys.argv[1];shape=tuple(map(int,sys.argv[2:5]));dt=float(sys.argv[5]); tend=float(sys.argv[6]); sd=float(sys.argv[7]);os.makedirs(tag,exist_ok=True);evol(shape,dt,tend,sd,tag)
