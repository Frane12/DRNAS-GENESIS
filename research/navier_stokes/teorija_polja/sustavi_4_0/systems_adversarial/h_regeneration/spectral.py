"""Rectangular dealiased Fourier Galerkin, full pressure projection, RK4."""
from pathlib import Path
import numpy as np
from scipy import fft
import sys,csv

axes=(-3,-2,-1)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])

class Box:
    def __init__(self,k,m,nu,shift=0,depth=None):
        d=depth or k
        self.depth=d
        self.k,self.m,self.nu=k,m,nu
        self.shape=tuple(fft.next_fast_len(3*x+1,real=True) for x in (d,m,k))
        nz,ny,nx=self.shape
        self.p=np.ix_(np.arange(-d,d+1)%nz,np.arange(-m,m+1)%ny,np.arange(k+1))
        z,y,x=np.ogrid[-d:d+1,-m:m+1,:k+1]
        self.w=[x,y,z]
        self.L=dot(self.w,self.w)
        self.invL=1./np.maximum(1,self.L)
        self.mult=np.where(x==0,1.,2.)
        self.bands=np.searchsorted([4,16,64,256],self.L,side='right')
        self.tail=(abs(x)>=.8*k)|(abs(y)>=.8*m)|(abs(z)>=.8*d)
        self.phase=np.exp(2j*np.pi*shift*(x/nx+y/ny+z/nz))
    def ft(self,v):
        a=fft.rfftn(v,axes=axes,norm='forward')
        return a[(slice(None),)+self.p]*self.phase.conj()
    def inv(self,v):
        nz,ny,nx=self.shape
        a=np.zeros((3,nz,ny,nx//2+1),complex)
        a[(slice(None),)+self.p]=v*self.phase
        return fft.irfftn(a,axes=axes,norm='forward',s=self.shape)
    def initial(self,eps,beta,phase,packet=False):
        z,y,x=np.ogrid[tuple(slice(0,n) for n in self.shape)]
        z,y,x=[2*np.pi*v/n for v,n in zip([z,y,x],self.shape)]
        u=np.empty((3,)+self.shape)
        u[0]=np.sin(y)+eps*np.cos(z+phase)
        u[1]=eps*np.sin(z)
        u[2]=beta*np.cos(x)+eps*np.cos(y)
        if packet in (2,3):
            envelope=1+1.6*np.cos(y)+.9*np.cos(2*y)
            mode=(np.cos(6*x)-.4*np.sin(6*x)*np.sin(y))*envelope
            co=.5*np.sum(self.mult*self.L*abs(self.ft(np.array([mode+0*z]))[0])**2)
            u[2]+=beta*np.sqrt((5 if packet==2 else 3)/(4*co))*mode
        elif packet:
            norm=np.sqrt(25+2*26*.8**2+2*29*.45**2)
            u[2]+=beta*np.sqrt(3.)*np.cos(5*x)*(1+1.6*np.cos(y)+.9*np.cos(2*y))/norm
        return self.ft(u)*self.phase
    def N(self,u):
        # Equivalent to -Pi div(u x u) for a solenoidal field.
        a=self.ft(cross(self.inv(u),self.inv(1j*cross(self.w,u))))
        s=self.invL*dot(self.w,a)
        for i,k in enumerate(self.w):a[i]-=k*s
        a[:,self.depth,self.m,0]=0
        return a
    def rhs(self,u):
        return self.N(u)-self.nu*self.L*u
    def measure(self,u,f):
        L,v=self.L,self.nu
        j=(self.N(u+f)-self.N(u-f))/2-v*L*f
        uu=self.mult*dot(u.conj(),u).real
        uf=self.mult*dot(u.conj(),f).real
        div=lambda a:np.sqrt(np.sum(self.mult*abs(dot(self.w,a))**2))
        D=v*L**2*uu
        p=np.sum(self.mult*L*(dot(f.conj(),f)+dot(u.conj(),j)).real)
        b=lambda x:np.bincount(self.bands.ravel(),weights=x.ravel(),minlength=5)
        return [.5*uu.sum(),.5*(L*uu).sum(),(L*uf).sum(),p,D.sum(),2*v*(L**2*uf).sum(),
                div(u),div(f),D[self.tail].sum()/D.sum(),*b(uf+v*L*uu),*b(L*uf)]
    def step(self,u,f,dt):
        b=self.rhs(u+dt*f/2)
        c=self.rhs(u+dt*b/2)
        d=self.rhs(u+dt*c)
        return u+(dt/6)*(f+2*b+2*c+d)

def run(w,name,k,m,nu,eps,beta,phase,dt,T,sample,save=0,shift=0,depth=None):
    box=Box(k,m,nu,shift,depth)
    u=box.initial(eps,beta,phase,3 if name.startswith("quick") else 2 if name.startswith("deep") else depth is not None)
    steps=round(T/dt)
    assert abs(steps*dt-T)<1e-10
    with open('data/'+name+'.csv','w') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow('t,E,Z,Y,Yp,D,Dp,div,divf,tail,F0,F1,F2,F3,F4,Y0,Y1,Y2,Y3,Y4'.split(','))
        for i in range(steps+1):
            f=box.rhs(u)
            if i%sample==0 or i==steps:
                out=box.measure(u,f)
                assert np.isfinite(out).all()
                writer.writerow([i*dt,*out]);stream.flush()
            if save and i%save==0:
                np.save(w/(name+'_'+str(i)+'.npy'),u)
            if i<steps:u=box.step(u,f,dt)
    print(name,flush=True)
large=[
    ('long4',4,40,2.e-6,1.e-5,1.5,0.,.025,29.,2,0,0),
    ('long5',5,52,2.e-6,1.e-5,1.5,0.,.025,29.,2,0,0),
    ('long5half',5,52,2.e-6,1.e-5,1.5,0.,.0125,29.,2,0,.37),
    ('pulseA',8,40,.0016,1.e-5,1.5,0.,.025,7.,1,10,0,3),
    ('pulseB',12,56,.0016,1.e-5,1.5,0.,.025,7.,1,10,0,5),
    ('pulseBhalf',12,56,.0016,1.e-5,1.5,0.,.0125,7.,1,20,.37,5),
    ('pulseC',8,40,.0016,.001,1.5,0.,.025,7.,1,10,0,3),
    ('deepA',9,84,.00014,1.e-8,1.5,0.,.025,19.5,1,0,0,3),
    ('deepB',13,112,.00014,1.e-8,1.5,0.,.025,19.5,1,0,0,4),
    ('deepBhalf',13,112,.00014,1.e-8,1.5,0.,.0125,19.5,2,0,0,4),
    ('deepBshift',13,112,.00014,1.e-8,1.5,0.,.025,19.5,1,0,.37,4),
    ('quickA',9,96,.0001,1.e-6,.85,0.,.025,14.25,1,0,0,3),
    ('quickB',11,112,.0001,1.e-6,.85,0.,.025,14.25,1,0,0,4),
    ('quickBhalf',11,112,.0001,1.e-6,.85,0.,.0125,14.25,2,0,.37,4),
    ('quickC',14,120,.0001,1.e-6,.85,0.,.0125,13.25,2,0,0,5),
    ('quickBtime',11,112,.0001,1.e-6,.85,0.,.0125,14.25,2,0,0,4),
]
if __name__=='__main__':
    for i in map(int,sys.argv[2:]):
        run(Path(sys.argv[1]),*large[i])
