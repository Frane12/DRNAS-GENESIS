"""Unforced 3D periodic Fourier-Galerkin RK4, strict rectangular two-thirds truncation.
The data are odd under central inversion, hence all velocity coefficients are imaginary.
The quadratic term is the full projected cross product u x curl u.
"""
import numpy as np
from scipy import fft
import json,sys
from pathlib import Path
def cross(a,b):
    return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
class Grid:
    def __init__(self,n,nu):
        self.n=n;self.nu=nu
        lim=[(i-1)//3 for i in n]
        K=np.array(np.meshgrid(*[np.arange(-m if j<2 else 0,m+1) for j,m in enumerate(lim)],indexing='ij')).reshape(3,-1)
        self.k=K[:,np.any(K!=0,axis=0)].astype(float)
        self.k2=(self.k**2).sum(axis=0)
        self.edge=np.max(abs(self.k)/np.array(lim)[:,None],axis=0)>=.86
        self.w=np.where(self.k[2]==0,1.,2.)
        self.half=(n[0],n[1],n[2]//2+1)
        self.loc=np.ravel_multi_index(tuple(self.k.astype(int)),self.half,mode='wrap')
    def start(self,a,tag):
        v=np.zeros_like(self.k)
        for ii,j,m,b in [(0,1,1,1.),(1,2,1,a),(2,0,1,.75),(2,0,6,1./3)]:
            if ii==2 and ((tag=='no1' and m==1) or (tag=='no6' and m==6)):continue
            k=m*np.eye(3)[j]
            v[ii,(self.k==k[:,None]).all(axis=0)]=-b/2
            v[ii,(self.k==-k[:,None]).all(axis=0)]=b/2
        return v
    def inv(self,v,odd=False):
        a=np.zeros((3,)+self.half,complex);a.reshape(3,-1)[:,self.loc]=1j*v if odd else v
        return fft.irfftn(a,s=self.n,axes=(1,2,3),norm='forward',overwrite_x=True,workers=1)
    def rhs(self,v,row=None):
        w=-cross(self.k,v)
        z=self.inv(w)
        tmp=fft.rfftn(cross(self.inv(v,True),z),axes=(1,2,3),norm='forward',workers=1).reshape(3,-1)[:,self.loc]
        b=tmp.imag-self.k*((self.k*tmp.imag).sum(axis=0)/self.k2)
        if row is not None:
            e=.5*(v*v).sum(axis=0)*self.w
            y=2*e*self.k2;x=y*self.k2
            transfer=(v*b).sum(axis=0)*self.w
            assert np.max(abs(tmp.real))<1e-10 and abs(transfer.sum())<1e-9
            assert np.max(abs((v*self.k).sum(axis=0)))<1e-10
            P=(self.k2*transfer).sum()
            row.update(E=e.sum(),Y=y.sum(),X=x.sum(),P=P,dY=2*(P-self.nu*x.sum()),
                       top=float(np.sqrt((z*z).sum(axis=0).max())),Yedge=y[self.edge].sum()/y.sum(),Xedge=x[self.edge].sum()/x.sum(),
                       Edef=abs(transfer.sum()),visc=self.nu*x.sum())
        return b-self.nu*self.k2*v
def strain(g,v,row):
    A=np.stack([g.inv(-v*g.k[i]) for i in range(3)])
    S=.5*(A+A.swapaxes(0,1))
    a,b,c=S[0,0],S[1,1],S[2,2]
    d,e,f=S[0,1],S[0,2],S[1,2]
    det=a*b*c+2*d*e*f-a*f**2-b*e**2-c*d**2
    norm2=(S*S).sum(axis=(0,1))
    row['det_source']=float(-4*det.mean())
    row['strain_alignment']=float(max(0.,-3*np.sqrt(6)*det.mean())/(norm2**1.5).mean())
    assert abs(row['det_source']-row['P'])<2.e-10
    assert abs(2*norm2.mean()-row['Y'])<2.e-10
def run(nx,ny,nz,a,dt,T,tag="both"):
    n=(nx,ny,nz)
    nu=.003;g=Grid(n,nu);v=g.start(a,tag)
    out=[];steps=round(T/dt)
    assert abs(T-steps*dt)<1e-10
    for i in range(steps+1):
        row=dict(t=i*dt)
        p=g.rhs(v,row)
        if tag=="strain" and i%4==0:strain(g,v,row)
        out.append(row)
        if i%round(1./dt)==0:print(n,a,dt,i*dt,'Y',round(row['Y'],6),'Xedge',round(row['Xedge'],6),flush=True)
        if i==steps:break
        q=g.rhs(v+dt*p/2);r=g.rhs(v+dt*q/2);s=g.rhs(v+dt*r)
        v+=dt*(p+2*q+2*r+s)/6
    name=f'flow07-{nx}-{ny}-{nz}-{a}-{dt}'+('' if tag=='both' else '-'+tag)+'.json'
    Path(name).write_text(json.dumps(dict(n=n,nu=nu,a=a,dt=dt,T=T,rows=out),allow_nan=False)+'\n')
if __name__=='__main__':run(*map(int,sys.argv[1:4]),*map(float,sys.argv[4:7]),*sys.argv[7:])
