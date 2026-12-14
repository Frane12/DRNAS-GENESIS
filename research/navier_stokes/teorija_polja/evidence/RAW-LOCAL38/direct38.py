"""Numerical Fourier-Galerkin check of the reversal. Pressure sampled on a padded grid."""
import numpy as np
from turn import seed,Q,HERE,sys,json

def cross(x,y):return np.cross(x,y,axis=0)
def dot(x,y):return float((x.conj()*y).sum().real)
def fourier(x):return np.fft.fftn(x,axes=(-3,-2,-1),norm='forward')
def space(x):return np.fft.ifftn(x,axes=(-3,-2,-1),norm='forward').real

def simulate(n,steps):
    nu=1/1000;h=.03/steps
    k=np.stack(np.meshgrid(*([np.rint(np.fft.fftfreq(n,1/n))]*3),indexing='ij'))
    a=(k*k).sum(axis=0);mask=(np.max(abs(k),axis=0)*3<n)&(a>0)
    def proj(x):return (x-k*(x*k).sum(axis=0)/np.maximum(1,a))*mask
    def N(x):return proj(fourier(cross(space(x),space(1j*cross(k,x)))))
    def step(x):return N(x)-nu*a*x
    def rk(x,b1,dt):
        b2=step(x+dt*b1/2);b3=step(x+dt*b2/2);b4=step(x+dt*b3)
        return proj(x+dt*(b1+2*b2+2*b3+b4)/6)
    def pressure(u):
        # Products up to degree four. Padding avoids quartic aliasing.
        g=2*n
        l=np.stack(np.meshgrid(*([np.rint(np.fft.fftfreq(g,1/g))]*3),indexing='ij'))
        b=(l*l).sum(axis=0)
        z=np.zeros_like(l,dtype=complex)
        ix=tuple(k[:,mask].astype(int))
        z[(slice(None),*ix)]=u[:,mask]
        v=space(z);w=space(1j*cross(l,z))
        S=space(.5j*(l[None,:]*z[:,None]+l[:,None]*z[None,:]))
        sw=(S*w[None,:]).sum(axis=1)
        p=-(l[:,None]*l[None,:]*fourier(v[:,None]*v[None,:])).sum(axis=(0,1))/np.maximum(b,1)
        H=space(-l[:,None]*l[None,:]*p)
        pos=float((sw**2).sum()/g**3)
        hp=float(((H*w[None,:]).sum(axis=1)*w).sum()/g**3)
        nl=fourier(cross(v,w))
        nl-=l*(l*nl).sum(axis=0)/np.maximum(b,1)
        nl[:,0,0,0]=0
        def DP(y):
            dn=fourier(cross(space(y),w)+cross(v,space(1j*cross(l,y))))
            return dot(b*y,nl)+dot(b*z,dn)
        visc=DP(-nu*b*z)
        inv=DP(nl)
        assert abs(inv-(pos-hp))<1e-8
        return dict(stretch=pos,pressure_hessian=hp,viscous=visc,Pdot=inv+visc,
                    identity_error=abs(inv-pos+hp))
    u=np.zeros_like(k,dtype=complex)
    for p,v in seed().items():u[(slice(None),*p)]=[complex(v[i],v[3+i])/Q for i in range(3)]
    def sample(x,t):
        r=step(x);z=dot(a*x,r)
        return dict(t=t,E=dot(x,x)/2,Z=dot(x,a*x)/2,net=z,
                    dissip=nu*dot(a*x,a*x),P=dot(a*x,N(x)),**pressure(x))
    start=sample(u,0.);peak=None;changes=0
    for j in range(steps):
        b1=step(u);v=rk(u,b1,h)
        if dot(a*u,b1)>0>=dot(a*v,step(v)):
            changes+=1
            L=0.;R=h
            for _ in range(26):
                t=(L+R)/2
                y=rk(u,b1,t)
                if dot(a*y,step(y))>0:L=t
                else:R=t
            peak=sample(y,h*j+t)
        u=v
    assert changes==1 and peak is not None
    r=dict(n=n,steps=steps,dt=h,initial=start,peak=peak,final=sample(u,.03))
    print('GALERKIN_RESULT',json.dumps(r),flush=True)
    (HERE/('grid-%d-%d.json'%(n,steps))).write_text(json.dumps(r,indent=2)+'\n')

if __name__=='__main__':simulate(*map(int,sys.argv[1:]))
