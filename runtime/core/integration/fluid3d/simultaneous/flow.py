"""One real FFT workspace per state. Orthogonal physical axes and compact solenoidal modes."""
from functools import cached_property
from itertools import product
import numpy as np
from scipy import fft
from . import CUTS

AXES = (-3,-2,-1)
SIGNS = np.array(list(product((-1,1),repeat=3)))


def need(test, message):
    if not test:
        raise ValueError(message)


def cross(x,y):
    return np.cross(x,y,axisa=0,axisb=0,axisc=0)


def mv(A,u):
    return np.einsum('ij...,j...->i...',A,u)


def sym(A):
    return (A+A.swapaxes(0,1))/2


def norm(x):
    return float(np.max(np.abs(x)))


class Mesh:
    """Only independent half-space and the whole kz=0 plane. No retained Nyquist mode."""
    def __init__(self,shape,lens,limit=None):
        self.shape = tuple(map(int,shape))
        self.lens = np.array(lens)
        self.K = (np.array(shape)-1)//3 if limit is None else np.asarray(limit)
        need(np.all(2*self.K<shape) and np.all(self.lens>0),'invalid spectral box')
        self.size = int(np.prod(shape))
        self.box = (*self.shape[:2],self.shape[2]//2+1)
        self.modes = np.array(np.meshgrid(*[np.r_[0:l+1,-l:0] for l in self.K[:2]],
                                          np.arange(self.K[2]+1),indexing='ij')).reshape(3,-1)
        self.index = tuple(self.modes)
        self.weight = np.where(self.modes[2]==0,1.,2.)
        self.k = self.modes*self.lens[:,None]
        self.q = (self.k**2).sum(0)
        self.invq = np.divide(1.,self.q,out=np.zeros_like(self.q),where=self.q!=0)
        self.edge = np.any(abs(self.modes)>=.8*self.K[:,None],axis=0)
        self.band = np.searchsorted(np.square(CUTS),self.q.round(10),side='right')-1
        self.bins = np.arange(len(CUTS))[:,None]==self.band
        self.pool = self.weight*self.bins
        self.c = np.sqrt(self.pool@self.q)
        self.period = 2*np.pi/self.lens

    def real(self,b):
        grid = np.zeros((*b.shape[:-1],*self.box),complex)
        grid[(...,)+self.index] = b
        return fft.irfftn(grid,s=self.shape,axes=AXES,norm='forward')

    def hat(self,u):
        return fft.rfftn(u,axes=AXES,norm='forward')[(...,)+self.index]

    def project(self,b):
        return b-self.k*(self.k*b).sum(0)*self.invq

    def curl(self,b):
        return 1j*cross(self.k,b)

    def gradient(self,b):
        return self.real(1j*b[...,None,:]*self.k)

    def pair(self,a,b):
        """Symmetric component response for all disjoint bins, no scalar copies."""
        p = a.real[:,None]*b.real+a.imag[:,None]*b.imag
        return np.moveaxis(sym(p)@self.pool.T,-1,0)

    def point(self,b,x):
        phases = self.weight[:,None]*np.exp(1j*self.k.T@x)
        return (b@phases).real

    @cached_property
    def phase(self):
        return 2*np.pi*np.indices(self.shape)/np.array(self.shape)[:,None,None,None]


class Stage:
    """Caches are local to a single RK stage. The solver uses the rotational Leray RHS."""
    def __init__(self,g,a,nu):
        self.g,self.a,self.nu = g,a,nu
        self.w = g.curl(a)
        self.u,self.omega = g.real(np.stack([a,self.w]))
        self.N = g.project(g.hat(cross(self.u,self.omega)))
        self.R = self.N-nu*g.q*a

    @cached_property
    def A(self):
        return self.g.gradient(self.a)

    @cached_property
    def B(self):
        return self.g.gradient(self.w)

    @cached_property
    def stretch(self):
        return mv(self.A,self.omega)

    @cached_property
    def adv(self):
        return -self.g.hat(mv(self.A,self.u))

    @cached_property
    def transport(self):
        return -self.g.hat(mv(self.B,self.u))

    @cached_property
    def pressure(self):
        return self.g.invq*self.g.hat(np.einsum('ij...,ji...->...',self.A,self.A))

    @cached_property
    def hessian(self):
        return self.g.real(-self.g.k[:,None]*self.g.k*self.pressure)

    @cached_property
    def channels(self):
        g = self.g
        pressure = -1j*g.k*self.pressure
        s = g.hat(self.stretch)
        return np.stack([self.adv,pressure,-self.nu*g.q*self.a,self.N-self.adv-pressure,
                         self.transport,s,-self.nu*g.q*self.w,g.curl(self.N)-self.transport-s])

    @cached_property
    def masses(self):
        pair = self.g.pair
        return .5*np.array([pair(self.a,self.a),pair(self.w,self.w)])

    @cached_property
    def rates(self):
        return np.array([self.g.pair(self.a if j<4 else self.w,b) for j,b in enumerate(self.channels)])

    @cached_property
    def tangent(self):
        g = self.g
        r,wr = g.real(np.stack([self.R,g.curl(self.R)]))
        return g.project(g.hat(cross(r,self.omega)+cross(self.u,wr)))-self.nu*g.q*self.R

    @cached_property
    def derivatives(self):
        g = self.g
        first = np.sum(g.weight*g.q*(self.a.conj()*self.R).real)
        second = np.sum(g.weight*g.q*(abs(self.R)**2+(self.a.conj()*self.tangent).real))
        return float(first),float(second)

    @cached_property
    def positive(self):
        # Trace of the positive spectral part, not the positive scalar trace.
        return np.linalg.eigvalsh(self.rates[[4,5,7]].sum(0)).clip(min=0).sum(-1)

    def markers(self,dye,x,J):
        # Three passive Fourier dyes encode eight smooth labelled volume fractions.
        # Their Galerkin leakage is retained in the detailed local account.
        g = self.g
        dyes = g.real(dye)
        derivative = -1j*(g.k*g.hat(dyes[:,None]*self.u)).sum(1)
        point = g.point(np.vstack([self.a,(1j*self.a[:,None]*g.k).reshape(9,-1)]),x)
        return derivative,point[:3],np.einsum('ijp,jkp->ikp',point[3:].reshape(3,3,-1),J)

    def summary(self,t,x,J,dye):
        g = self.g
        z = np.trace(self.masses[1],axis1=1,axis2=2).sum()
        w2 = (self.omega**2).sum(0)
        peak = np.array(np.unravel_index(w2.argmax(),g.shape))*g.period/g.shape
        weights = (1+.2*SIGNS@g.real(dye).reshape(3,-1))/8
        values = g.point(np.vstack([self.w,1j*self.a[0]*g.k,1j*self.a[1]*g.k,1j*self.a[2]*g.k]),x)
        w,A = values[:3],values[3:].reshape(3,3,-1)
        return dict(t=t,storage=self.masses,rates=self.rates,positive=self.positive,
                    derivatives=self.derivatives,
                    tail=float((g.weight*g.edge*abs(self.w)**2).sum()/(2*z)),
                    speed=float(np.max(np.sum(abs(self.u)*(g.lens*g.K)[:,None,None,None],axis=0))),
                    max_projection=norm(self.channels[[3,7]]),
                    peak=peak,peak_w2=float(w2.max()),particles=x,omega=w,
                    production=(w*mv(A,w)).sum(0),detJ=np.linalg.det(np.moveaxis(J,-1,0)),
                    parcel_Z=weights@w2.ravel()/(2*g.size),min_weight=float(weights.min()),
                    parcel_E=weights@(self.u**2).sum(0).ravel()/(2*g.size))


def markers0(g):
    x = ((SIGNS.T<0)*np.pi+np.array([.22,.47,.71])[:,None])/g.lens[:,None]
    return (g.hat(np.cos(g.phase)),x,np.repeat(np.eye(3)[:,:,None],8,axis=2))


def step(s,markers,h):
    """Same four RK stages for the velocity, markers and each signed work integral."""
    g = s.g
    def stage(u,p):
        return Stage(g,u,s.nu),p
    def shift(v,b,dt):
        return stage(s.a+dt*v,tuple(x+dt*y for x,y in zip(markers,b)))
    p1 = s.markers(*markers)
    b,r = shift(s.R,p1,h/2)
    p2 = b.markers(*r)
    c,r = shift(b.R,p2,h/2)
    p3 = c.markers(*r)
    d,r = shift(c.R,p3,h)
    p4 = d.markers(*r)
    def rk(a,b,c,d):
        return h*(a+2*b+2*c+d)/6
    m,x,J = [v+rk(*p) for v,p in zip(markers,zip(p1,p2,p3,p4))]
    u = g.project(s.a+rk(s.R,b.R,c.R,d.R))
    return (Stage(g,u,s.nu),(m,x%g.period[:,None],J),
            rk(s.rates,b.rates,c.rates,d.rates),rk(s.positive,b.positive,c.positive,d.positive))
