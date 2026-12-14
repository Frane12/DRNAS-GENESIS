"""Grid sampling check on a periodic trigonometric polynomial. No interval arithmetic."""
import numpy as np
from scipy import fft
import json,sys
from pathlib import Path
from core04 import Grid,seed,curl
def check_peak(g,v,m):
    n=g.n
    a=curl(g,v)
    om=g.inv(a)
    A=np.sqrt(np.einsum('i...,i...->...',om,om))
    native=float(A.max())
    coeff=np.sqrt(np.sum(np.abs(a)**2,axis=0))
    deriv=float((g.x*g.wt*coeff).sum())
    err=.5*(np.pi/m)**2*deriv
    # Resample in x first. Fill the y frequencies for each slab before y-z transforms.
    ind=np.rint(fft.fftfreq(n,1/n)).astype(int)%m
    X=np.zeros((3,m,n,n//2+1),complex)
    X[:,ind]=a
    X=fft.ifft(X,axis=1,norm='forward',overwrite_x=True,workers=2)
    peak=0.;zsum=0.;ns=0
    for i in range(0,m,8):
        slab=X[:,i:i+8]
        shape=(3,slab.shape[1],m,n//2+1)
        Y=np.zeros(shape,complex)
        Y[:,:,ind]=slab
        W=fft.irfftn(Y,s=(m,m),axes=(2,3),norm='forward',workers=2)
        mag=np.sqrt(np.einsum('i...,i...->...',W,W))
        peak=max(peak,float(mag.max()))
        zsum+=float((np.maximum(mag-12,0.)**2).sum())
        ns+=mag.size
    assert ns==m**3 and m%n==0 and peak>=native-1e-10
    return dict(n=n,m=m,native=native,sample=peak,derivative_sum=deriv,interp_error=err,upper=peak+err,Z12=zsum/(2*ns))
def run(n,dt,m):
    g=Grid(n)
    v=seed(g,'original')
    def rhs(a):return g.nonlin(a)-.01*g.x*a
    count=round(.6/dt)
    out={}
    for i in range(count+1):
        if i%10==0:print('step',i,flush=True)
        if i==round(.5/dt) or i==count:
            out[str(round(i*dt,2))]=check_peak(g,v,m)
            print(out,flush=True)
        if i==count:break
        k1=rhs(v)
        k2=rhs(v+dt*k1/2)
        k3=rhs(v+dt*k2/2)
        k4=rhs(v+dt*k3)
        v+=dt*(k1+2*k2+2*k3+k4)/6
    f=Path(f'peak-{n}-{dt}-{m}.json')
    f.write_text(json.dumps(dict(n=n,dt=dt,rows=out),indent=2)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]))
