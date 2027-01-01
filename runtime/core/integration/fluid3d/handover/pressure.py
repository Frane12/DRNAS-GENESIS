"""Disjoint receiver weights and the periodic tensor convolution, including the contact term."""
from evolve import dns
import numpy as np
from scipy import fft
from fluid3d.simultaneous.flow import Mesh, sym, need

E=np.array([-.25489884,.45652860,.85241317])
E/=np.linalg.norm(E)
IJ=[(i,j) for i in range(3) for j in range(i,3)]


def zones(f):
    def ramp(lo,hi):
        y=np.clip((f-lo)/(hi-lo),0.,1.)
        return y*y*(3-2*y),6*y*(1-y)/(hi-lo)
    c,dc=ramp(.72,.97)
    n,dn=ramp(.24,.66)
    return np.array([c,n-c,1-n]),np.array([dc,dn-dc,-dn])


def padded(g,extra=0):
    # >4K. Full non-truncated pressure and products of degree four.
    n=fft.next_fast_len(4*int(g.K.max())+1+extra,real=True)
    return Mesh((n,)*3,g.lens,limit=g.K)


def wave(g):
    k=[np.fft.fftfreq(n,1/n)*l for n,l in zip(g.shape,g.lens)]
    k[2]=np.abs(k[2][:g.box[2]])
    return np.meshgrid(*k,indexing='ij',sparse=True)


def symbols(g):
    k=wave(g)
    q=sum(x*x for x in k)
    q[0,0,0]=np.inf
    for i,j in IJ:
        t=-k[i]*k[j]/q
        if i!=j:
            # Even meshes have no signed partner on the Nyquist planes.
            for d in (i,j):
                if g.shape[d]%2==0:
                    t[(slice(None),)*d+(g.shape[d]//2,)]=0
        yield i,j,t


def birth(g,u):
    """One signed contribution to Dq, not a second pressure in the velocity."""
    gp=padded(g)
    A=gp.gradient(u[:3])
    q=np.einsum('ij...,ji...->...',A,A)
    z,_=zones(gp.real(u[3]))
    source=fft.rfftn(z[0]*q)
    value=np.zeros(gp.shape)
    for i,j,t in symbols(gp):
        value-=(A[i,j]+A[j,i])*(1 if i==j else 2)*fft.irfftn(source*t,s=gp.shape)
    return gp.hat(value*z[1])
