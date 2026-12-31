"""Finite 2D3C saddle trajectory, exact horizontal pressure, Fourier linear evolution."""
import sys,json
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
here=Path(__file__).resolve().parent
def run(name,n,dt,a,shift=0.):
    nu=1.;am=a*a;eps=nu/a;T=1.2
    x=2*np.pi*(np.arange(n)+shift)/n;y=x
    X,Y=np.meshgrid(x,y,indexing='xy')
    s=X-Y
    W=np.exp((np.cos(X-.25)+np.cos(Y-.25)-2)/(.18**2)+(np.cos(s)-1)/(.12**2))*np.sin(10*s)
    wh=fft.fft2(W,norm='forward');freq=fft.fftfreq(n,1/n)
    ky,kx=np.meshgrid(freq,freq,indexing='ij');L=kx*kx+ky*ky
    wh*=np.exp(-2j*np.pi*shift*(kx+ky)/n)
    mask=(abs(kx)<n/2-2)&(abs(ky)<n/2-2);wh*=mask
    def rhs(t,w):
        # Multiplication by a single sine is a shift, with no wraparound.
        up=np.zeros_like(w);down=np.zeros_like(w);left=np.zeros_like(w);right=np.zeros_like(w)
        up[1:,:]=w[:-1,:];down[:-1,:]=w[1:,:]
        left[:,1:]=w[:,:-1];right[:,:-1]=w[:,1:]
        # FFT ordering is discontinuous at n/2; after fftshift the boundary is outside support.
        return -.5*np.exp(-eps*t)*(kx*(up-down)+ky*(left-right))-eps*L*w
    # Work in monotonically ordered wave numbers to avoid cyclic mode wrap.
    wh=fft.fftshift(wh);kx=fft.fftshift(kx);ky=fft.fftshift(ky);L=fft.fftshift(L)
    def correlation(dx,dy):
        # Exact low mode of w² by non-wrapping Fourier sums, even at finite truncation.
        yp=slice(max(dy,0),min(n,n+dy));ym=slice(max(-dy,0),min(n,n-dy))
        xp=slice(max(dx,0),min(n,n+dx));xm=slice(max(-dx,0),min(n,n-dx))
        return np.sum(wh[yp,xp]*np.conj(wh[ym,xm])).real
    rows=[];sample=round(.01/dt)
    for i in range(round(T/dt)+1):
        tau=i*dt
        if i%sample==0:
            grad2=float(np.sum(L*abs(wh)**2))
            Z=a*a*np.exp(-2*eps*tau)/2+am*am*grad2/2
            force=rhs(tau,wh)
            Ztau=-eps*a*a*np.exp(-2*eps*tau)+am*am*np.sum(L*(wh.conj()*force).real)
            weighted=(correlation(2,-1)-correlation(2,1)+correlation(1,-2)-correlation(1,2))/4
            J=a**3*np.exp(-3*eps*tau)*am**2*weighted
            tail=float(np.sum(L[(abs(kx)>.8*n/2)|(abs(ky)>.8*n/2)]*abs(wh[(abs(kx)>.8*n/2)|(abs(ky)>.8*n/2)])**2)/max(grad2,1e-300))
            # Exact omitted outside modes of (sin y ∂x + sin x ∂y)w.
            leaked=(np.sum(abs(kx[-1,:]*wh[-1,:])**2)+np.sum(abs(kx[0,:]*wh[0,:])**2)
                    +np.sum(abs(ky[:,-1]*wh[:,-1])**2)+np.sum(abs(ky[:,0]*wh[:,0])**2))
            residual=.5*np.exp(-eps*tau)*np.sqrt(leaked)
            relative=residual/max(np.sqrt(np.sum(abs(force)**2)),1e-300)
            rows.append([tau,Z,J,tail,Ztau,relative])
        if i<round(T/dt):
            k1=rhs(tau,wh);k2=rhs(tau+dt/2,wh+dt*k1/2)
            k3=rhs(tau+dt/2,wh+dt*k2/2);k4=rhs(tau+dt,wh+dt*k3)
            wh+=dt*(k1+2*k2+2*k3+k4)/6
    rows=np.array(rows);np.savetxt(here/(name+'.csv'),rows,delimiter=',',header='tau,Z,J,tail,Ztau,relative_NS_residual',comments='')
    splZ=CubicSpline(rows[:,0],rows[:,1]);splJ=CubicSpline(rows[:,0],rows[:,2]);splY=CubicSpline(rows[:,0],rows[:,4]);start=0.;records=[]
    for j in range(3):
        R=rows[0,1]*2**j;hits=np.flatnonzero(rows[:,1]>=2*R)
        if not len(hits):break
        i=hits[0];stop=brentq(lambda t:splZ(t)-2*R,rows[i-1,0],rows[i,0])
        m=float(splZ.integrate(start,stop)/a);J=float(splJ.integrate(start,stop)/a)
        records.append(dict(j=j,start=float(start),end=float(stop),X=float(R*m/nu**3),
            normalized_signed_J=float(J/(nu**2*R)),balance_error=float(splY.integrate(start,stop)/R-1),
            Mlower=float(2**(2*(j+1)-8)*((j+1)*np.log(2))**3)))
        start=stop
    out=dict(n=n,dt_tau=dt,a=a,nu=nu,shift=shift,vertical_amplitude=am,records=records,
             max_tail=float(np.max(rows[:,3])),max_relative_NS_residual=float(np.max(rows[:,5])),
             min_J=float(rows[:,2].min()),max_J=float(rows[:,2].max()))
    (here/(name+'.json')).write_text(json.dumps(out,indent=2)+'\n')
    print(name,out,flush=True)
if __name__=='__main__':
    run('saddle128',128,.002,10000.)
    run('saddle256',256,.002,10000.)
    run('saddlehalf',256,.001,10000.)
    run('saddleamplitude',256,.001,20000.)
    run('saddle384',384,.001,10000.)
    run('saddleshift',256,.002,10000.,.37)
