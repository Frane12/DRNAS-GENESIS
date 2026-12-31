"""Actual finite-Galerkin MID masks, on saved pulse fields. No MAC/spectral substitutions."""
import sys
import csv
from pathlib import Path
import numpy as np
from scipy import fft
from spectral import Box,axes,large,dot,cross

class Frozen:
    def __init__(self,box,U):
        self.box=box
        self.nu=nu=box.nu
        k,m,d=box.k,box.m,box.depth
        self.shape=shape=tuple(fft.next_fast_len(4*i+1,real=True) for i in [d,m,k])
        nz,ny,nx=shape
        self.ids=np.ix_(np.arange(-d,d+1)%nz,np.arange(-m,m+1)%ny,np.arange(k+1))
        z,y,x=np.meshgrid(np.rint(fft.fftfreq(nz)*nz),np.rint(fft.fftfreq(ny)*ny),np.arange(nx//2+1),indexing='ij',sparse=True)
        wave=[x,y,z]
        q2=dot(wave,wave)
        self.q=np.exp2(np.floor(np.log2(np.sqrt(np.maximum(q2,1.)))))
        self.q[q2==0]=0
        self.modes=np.exp2(np.floor(np.log2(np.sqrt(np.maximum(box.L,1.)))))
        self.Z=Z=np.sum(box.mult*box.L*dot(U.conj(),U).real)/2
        n=1j*cross(box.w,U)/np.sqrt(2*Z)
        n2=box.mult*dot(n.conj(),n).real
        self.n=self.inv(n)
        self.lam=np.sum(n2*box.L)
        self.X2=np.sum(n2*box.L**2)
        self.d2=np.sum(n2*(box.L-self.lam)**2)
        G=self.grad(n)
        self.grad2=np.einsum('ij...,ik...->jk...',G,G)
        self.nn=self.n[:,None]*self.n[None,:]
        self.dual=sum(wave[i]*wave[j]*fft.rfftn(self.nn[i,j],norm='forward') for i in range(3) for j in range(3))/np.maximum(q2,1.)
        self.mult=np.where((x==0)|(x*2==nx),1.,2.)
        self.sigma=self.radial(U)
        self.mu=mu=self.sigma+nu*self.lam
        # The following reduction uses actual emptiness of discrete mask sectors.
        self.K=.85*(1+Z)**.3
        self.mask=box.L>self.K**2
        self.q0=(8*mu)**(1/3)
        low=min(self.q0/4,(mu*np.sqrt(Z))**(2/7))
        assert mu>0 and low<1 and np.sqrt(box.L.max())<128
        # A_L=B_L=0, Hcross=8L and Hcross/32<1. X_*=X.
        # M=2^100(1+Z/nu²), N=2^100 M. No upper truncation inside this box.
        # At c_theta=c=2^-100 all positive q pass curvature and output gates:
        assert 128**(-6)*Z > 2.**(-100)*nu**2/8
        assert 2.**(-100)*(nu**2*128**4/(32**2*Z))**(1/3)<1
        self.sigmid=self.radial(U*self.mask)
        self.D0=self.sigmid**2+nu**2*(self.X2/32+self.d2)
    def inv(self,x):
        nz,ny,nx=self.shape
        y=np.zeros(x.shape[:-3]+(nz,ny,nx//2+1),complex)
        y[(Ellipsis,)+self.ids]=x
        return fft.irfftn(y,axes=axes,s=self.shape,norm='forward')
    def grad(self,x):
        return self.inv(np.stack([1j*k*x for k in self.box.w],axis=1))
    def radial(self,U):
        return np.mean(np.sum(self.nn*self.grad(U),axis=(0,1)))
    def pressure(self,G):
        return fft.rfftn(np.einsum('ij...,ji...->...',G,G),norm='forward')
    def pair(self,U,masked=True):
        G=self.grad(U)
        S=(G+G.swapaxes(0,1))/2
        sn=np.einsum('ij...,j...->i...',S,self.n)
        raw=np.mean(dot(sn,sn))
        mean=np.sum(np.mean(np.einsum('ij...,jk...->ik...',S,S),axis=axes)*np.mean(self.nn,axis=axes))
        comm=-2*self.nu*np.mean(np.sum(S*self.grad2,axis=(0,1)))
        if masked:
            g=np.zeros_like(self.dual)
            prev=0.
            # Difference of cumulative ordered squares at fixed max donor edge.
            for m in np.unique(self.modes[self.mask]):
                x=self.pressure(self.grad(U*(self.modes<=m)))
                keep=(self.q>self.q0)&~((m>=8*self.q)&(self.q**5<=8*self.mu*m*m))
                g+=keep*(x-prev)
                prev=x
        else:
            g=self.pressure(G)
        p=np.sum(self.mult*(g*self.dual.conj()).real)
        # Torus convention: positive dyadic outputs only. Mean reported separately.
        return np.array([raw-mean if masked else raw,p,comm,mean])

def audit(w,idx):
    name,k,m,nu,eps,beta,phase,dt,T,sample,save,shift,depth=large[idx]
    box=Box(k,m,nu,shift,depth)
    u=box.initial(eps,beta,phase,True)
    base=u.copy()
    F0=box.N(u)
    L=box.L
    decay=np.exp(-nu*dt*L)
    integ=np.zeros((2,)+u.shape,complex)
    age=np.zeros_like(integ)
    last=None
    records=[]
    radius=0.
    for i in range(round(T/dt)+1):
        t=i*dt
        Z=np.sum(box.mult*L*dot(u.conj(),u).real)/2
        radius=max(radius,Z)
        F=box.N(u)
        f=F-nu*L*u
        def DN(x):return (box.N(u+x)-box.N(u-x))/2
        source=np.stack([DN(F),nu*(L*F-DN(L*u))])
        if i:
            age=decay*(age+dt*integ)+dt**2/2*decay*last
            integ=decay*integ+dt/2*(decay*last+source)
        last=source
        if i%save==0:
            saved=np.load(w/f'{name}_{i}.npy')
            assert np.max(abs(saved-u))<1e-12
            a=Frozen(box,saved)
            assert t<8*np.log(2+radius)/(nu*a.K**2)
            fresh=(u-np.exp(-nu*L*t)*base)*a.mask
            b=t*np.exp(-nu*L*t)*F0*a.mask
            h=fresh-b
            hn,hv=age*a.mask
            j=DN(f)-nu*L*f
            rem=source.sum(axis=0)-(j+2*nu*L*f+nu**2*L**2*u)
            row=a.pair(fresh)
            full=a.pair(u,False)
            exact=full[:3].sum()-a.sigma**2-nu**2*(a.X2+a.d2)
            hh,nn,vv,joint=[a.pair(x) for x in (h,hn,hv,hn+hv)]
            mix=(joint[:2]-nn[:2]-vv[:2])/2
            # R via the actual projected Galerkin tangent. Its cut term stays explicit.
            ip=lambda x,y:np.sum(box.mult*dot(x.conj(),y).real)
            Y=ip(L*u,f)
            Yp=ip(L*f,f)+ip(L*u,j)
            Dp=2*nu*ip(L*u,L*f)
            Rgal=(Yp+2*Dp-a.mu*Y)/(2*Z)
            norm=lambda v:np.sqrt(ip(v,v))
            A=a.mu*np.sqrt(Z)/radius**1.5
            records.append(dict(t=t,Z=Z,A=A,active=int(A>.05),mu=a.mu,K=a.K,q0=a.q0,
                radial=a.sigmid,D0=a.D0,strain=row[0],pressure=row[1],comm=row[2],mean=row[3],
                R_fresh=row[:3].sum()-a.D0,R_h=hh[:3].sum()-a.D0,
                R_h_trap=joint[:3].sum()-a.D0,B_NN=nn[:2].sum(),B_vv=vv[:2].sum(),
                B_Nv=mix.sum(),B_vN=mix.sum(),ell_N=nn[2],ell_v=vv[2],
                R_exact_field=exact,R_Gal=Rgal,cut=Rgal-exact,jerk_error=norm(rem),
                h_error=norm(hn+hv-h),h_norm=norm(h),sigma_error=abs(a.mu-(Y+2*nu*ip(L*u,L*u))/(2*Z))))
        if i<round(T/dt):u=box.step(u,f,dt)
    with open(f'fresh_{name}.csv','w') as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0].keys(),lineterminator='\n')
        writer.writeheader();writer.writerows(records)
    print(name,len(records),max(r['h_error'] for r in records),flush=True)

if __name__=='__main__':
    for i in map(int,sys.argv[2:]):audit(Path(sys.argv[1]),i)
