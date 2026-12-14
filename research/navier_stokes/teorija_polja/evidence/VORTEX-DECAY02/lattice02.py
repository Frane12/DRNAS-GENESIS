"""Invariant Fourier lattice of NS03/original. Exactly the same Cartesian cutoff."""
import sys,itertools,json
from pathlib import Path
import numpy as np
from scipy import fft
B=np.array([[0,3,2],[7,0,0],[5,5,0]],float)
corners=np.array(list(itertools.product([0,1],repeat=3)))
def cross(x,y):
    return np.array([x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]])
class Grid:
    def __init__(self,n,nu=.01):
        self.n=n;self.nu=nu
        K=(n-1)//3
        a=K//2;c=(K+3*a)//5;b=(K+5*c)//7
        bounds=[a,b,c]
        self.shape=tuple(2*fft.next_fast_len((3*d)//2+1,real=True) for d in bounds)
        self.half=self.shape[:2]+(self.shape[-1]//2+1,)
        assert all(m>3*d for m,d in zip(self.shape,bounds))
        ell=np.stack(np.meshgrid(np.arange(-a,a+1),np.arange(-b,b+1),np.arange(c+1),indexing='ij'),axis=-1).reshape(-1,3)
        k=ell@B
        self.L=ell[(np.abs(k).max(axis=1)<=K)&np.any(ell!=0,axis=1)]
        self.k=(self.L@B).T.copy()
        self.x=(self.k**2).sum(axis=0)
        self.w=np.where(self.L[:,2]>0,2.,1.)
        self.idx=np.ravel_multi_index(tuple(self.L.T),self.half,mode='wrap')
        self.pat=(1-2*((corners@self.L.T)%2))*self.w
        self.axes=(-3,-2,-1)
    def seed(self):
        v=np.zeros_like(self.k)
        for i,mag in enumerate([-.12,1.,-2.]):
            e=np.eye(3)[i]
            v[i,(self.L==e).all(axis=1)]=-mag/2
            v[i,(self.L==-e).all(axis=1)]=mag/2
        assert abs(.5*((v*v)@self.w).sum()-1.2536)<1e-13
        assert np.max(abs((v*self.k).sum(axis=0)))<1e-13
        return v
    def inv(self,v,odd=False):
        a=np.zeros((3,)+self.half,dtype=complex)
        a.reshape(3,-1)[:,self.idx]=1j*v if odd else v
        return fft.irfftn(a,s=self.shape,axes=self.axes,norm='forward',overwrite_x=True,workers=1)
    def rhs(self,v,obs=None):
        w=-cross(self.k,v)
        u=self.inv(v,True);om=self.inv(w)
        b=fft.rfftn(cross(u,om),axes=self.axes,norm='forward',overwrite_x=True,workers=1).reshape(3,-1)[:,self.idx]
        a=b.imag
        a=a-self.k*((self.k*a).sum(axis=0)/self.x)
        if obs is not None:
            rho2=np.einsum('i...,i...->...',om,om)
            p=np.unravel_index(rho2.argmax(),self.shape)
            obs.update(top=float(np.sqrt(rho2[p])),arg=(np.array(p)/self.shape*2).tolist(),
                       Z=float(.5*np.mean(np.maximum(np.sqrt(rho2)-12,0)**2)),
                       parity=float(abs(b.real).max()),eerr=abs(float(np.sum((v*a)@self.w))))
        return a-self.nu*self.x*v
    def diag(self,v,dv):
        w=-cross(self.k,v)
        om=self.pat@w.T
        lap=self.pat@(-self.x*w).T
        grad=(self.pat@(-v[:,None,:]*self.k[None,:,:]).reshape(9,-1).T).reshape(8,3,3)
        S=(grad+grad.transpose(0,2,1))/2
        rho=np.linalg.norm(om,axis=1)
        xi=om/rho[:,None]
        work=np.einsum('ni,nij,nj->n',xi,S,xi)
        visc=-self.nu*np.sum(xi*lap,axis=1)/rho
        actual=np.sum(xi*(self.pat@(-cross(self.k,dv)).T),axis=1)/rho
        res=actual-work+visc
        return dict(rho=rho.tolist(),alpha=work.tolist(),loss=visc.tolist(),
                    slope=actual.tolist(),res=res.tolist(),energy=float(.5*((v*v)@self.w).sum()),
                    max_div=float(abs((v*self.k).sum(axis=0)).max()))
def run(n,dt,end):
    g=Grid(n);v=g.seed();steps=round(end/dt)
    assert abs(dt*steps-end)<1e-10
    vals=[];slopes=[];rows=[]
    print(n,g.shape,len(g.x),flush=True)
    for i in range(steps+1):
        info={'t':i*dt}
        a=g.rhs(v,info);info.update(g.diag(v,a))
        assert info['eerr']<1e-9 and info['parity']<1e-9 and info['max_div']<1e-10
        rows.append(info)
        vals.append(v.copy());slopes.append(a.copy())
        if i%20==0:print(i,round(info['top'],4),np.argmax(info['rho']),round(max(info['rho']),4),flush=True)
        if i==steps:break
        b=g.rhs(v+a*(dt/2));c=g.rhs(v+b*(dt/2));d=g.rhs(v+c*dt)
        v+=dt/6*(a+2*b+2*c+d)
    key=f'lat-{n}-{dt}'
    Path(key+'.json').write_text(json.dumps(dict(n=n,dt=dt,end=end,nu=g.nu,shape=g.shape,modes=len(g.x),rows=rows),allow_nan=False)+'\n')
    np.savez(key+'.npz',v=np.array(vals),dv=np.array(slopes))
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]))
