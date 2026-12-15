"""Periodic unforced incompressible Fourier-Galerkin RK4, [0,2pi)^3 averages."""
from pathlib import Path
import numpy as np
from scipy import fft
import json, hashlib, sys

# Grid sizes, time steps, sample strides, viscosity, amplitude of z-dependent component.
CASES = {
    'base': (24, .025, 2, .01, .10),
    'space': (36, .025, 2, .01, .10),
    'time': (36, .0125, 2, .01, .10),
    'fine': (48, .0125, 2, .01, .10),
    'low': (36, .0125, 2, .0025, .10),
    'low_step': (36, .00625, 2, .0025, .10),
    'low_fine': (48, .0125, 2, .0025, .10),
    'low_ref': (60, .0125, 2, .0025, .10),
    'low_check': (72, .0125, 2, .0025, .10),
    'planar': (36, .025, 2, .01, 0.),
    'hold36': (36, .0125, 2, .0025, .20),
    'hold48': (48, .0125, 2, .0025, .20),
    'hold_dt': (36, .00625, 2, .0025, .20),
}
T = 4.
axes = (-3,-2,-1)
def ft(v):
    return fft.rfftn(v, axes=axes, norm="forward")
def inv(v):
    return fft.irfftn(v, axes=axes, norm="forward")
def cross(x,y):
    return np.array([x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]])
def dot(x,y):
    return np.sum(x*y,axis=0)

class Grid:
    def __init__(self,N,M,nu):
        assert 3*M < N and N%2==0
        self.N,self.M,self.nu=N,M,nu
        f = np.rint(fft.fftfreq(N)*N)
        self.k = np.array(np.meshgrid(f,f,np.arange(N//2+1), indexing='ij'))
        self.k2 = dot(self.k,self.k)
        self.mask = (np.max(abs(self.k),axis=0)<=M)&(self.k2>0)
        self.factor = self.mask/np.maximum(self.k2,1.)
        self.weight = np.full((1,1,N//2+1),2.)
        self.weight[...,0]=self.weight[...,-1]=1.
        self.indices = np.ix_(np.arange(-M,M+1), np.arange(-M,M+1),np.arange(M+1))
    def pack(self,v):
        return v[(slice(None),)+self.indices]
    def lift(self,v):
        a=np.zeros_like(self.k,dtype=complex)
        a[(slice(None),)+self.indices]=v
        return a
    def proj(self,v):
        return v*self.mask-self.k*(dot(self.k,v)*self.factor)
    def curl(self,v):
        return 1j*cross(self.k,v)
    def rhs(self,v):
        return self.proj(ft(cross(inv(v),inv(self.curl(v))))) - self.nu*self.k2*v
    def advance(self,v,h):
        a=self.rhs(v)
        b=self.rhs(v+h*a/2)
        c=self.rhs(v+h*b/2)
        d=self.rhs(v+h*c)
        return self.proj(v+h/6*(a+2*b+2*c+d))
    def inner(self,v,w):
        return float(np.sum(self.weight*dot(v.conj(),w).real))

def simulate(case,root):
    N,dt,stride,nu,eps=CASES[case]
    M=(N-1)//3
    g=Grid(N,M,nu)
    x,y,z=np.meshgrid(*([2*np.pi*np.arange(N)/N]*3),indexing='ij')
    u=g.proj(ft(np.array([np.sin(y),eps*np.sin(z+.2),np.sin(x)])))
    path=root/case
    path.mkdir(parents=True,exist_ok=True)
    total=round(T/dt)
    assert total%stride==0
    frames=np.lib.format.open_memmap(path/'states.npy',mode='w+',dtype='complex128',
        shape=(total//stride+1,)+g.pack(u).shape)
    trace=[]
    for i in range(total+1):
        if i%stride==0:
            frames[i//stride]=g.pack(u)
            E=.5*g.inner(u,u)
            Y=g.inner(u,g.k2*u)
            div=float(np.max(abs(dot(g.k,u))))
            trace.append([i*dt,E,Y,div])
        if i<total:
            u=g.advance(u,dt)
    frames.flush()
    del frames
    digest=hashlib.sha256((path/'states.npy').read_bytes()).hexdigest()
    info=dict(case=case,N=N,M=M,dt=dt,stride=stride,nu=nu,eps=eps,
              hash=digest,trace=trace)
    (path/'meta.json').write_text(json.dumps(info,allow_nan=False))
    print(case,trace[0],trace[-1],max(t[2] for t in trace),digest[:12],flush=True)

if __name__=="__main__":
    simulate(sys.argv[1],Path(sys.argv[2]))
