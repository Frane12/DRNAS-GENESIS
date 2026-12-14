"""Unforced 3D periodic Galerkin evolution with local energy accounting.
Full complex Fourier phases, projection, independent padded quadratic pressure
and explicit discarded nonlinearity. Spatial integrals are means."""
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.special import betainc
import sys,json
AX=(-3,-2,-1)
def inv(a):return fft.ifftn(a,axes=AX,norm='forward',workers=1).real
def ft(a):return fft.fftn(a,axes=AX,norm='forward',workers=1)
def vec(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def dot(a,b):return (a*b).sum(0)
def seed():
    rng=np.random.default_rng(20261214)
    out={}
    for lo,hi,count,weight in [(0,3,15,1),(3,5,12,.04),(6,8.65,5,.004)]:
        while count:
            k=rng.integers(-5,6,3)
            if not lo<np.linalg.norm(k)<=hi or tuple(k) in out or tuple(-k) in out:continue
            u=rng.normal(size=3)+1j*rng.normal(size=3)
            u-=k*(k@u)/(k@k);u*=weight/np.linalg.norm(u)
            out[tuple(k)]=u;out[tuple(-k)]=u.conj()
            count-=1
    norm=np.sqrt(sum(np.vdot(u,u).real for u in out.values()))
    return {k:u/norm for k,u in out.items()}
def grid(n):
    v=np.rint(fft.fftfreq(n)*n)
    k=np.array(np.meshgrid(v,v,v,indexing='ij'))
    q=dot(k,k);m=np.max(abs(k),axis=0)
    return k,q,1/np.maximum(q,1),m
def initial(n):
    a=np.zeros((3,n,n,n),complex)
    for k,u in seed().items():a[(slice(None),)+k]=u
    return a
def center():
    u=inv(initial(32))
    return np.array(np.unravel_index(dot(u,u).argmax(),(32,)*3))
def window(n,c):
    x=2*np.pi*np.arange(n)/n
    cos=np.cos(np.array(np.meshgrid(x,x,x,indexing='ij'))-2*np.pi*c[:,None,None,None]/32)
    sin=np.sin(np.array(np.meshgrid(x,x,x,indexing='ij'))-2*np.pi*c[:,None,None,None]/32)
    w=(1+cos)*.5
    pw=w*w
    phi=np.prod(pw,axis=0)
    rest=np.array([pw[(i+1)%3]*pw[(i+2)%3]for i in range(3)])
    grad=-w*sin*rest
    lap=dot(.5*sin*sin-w*cos,rest)
    return phi,grad,lap
def layer(s,U):
    if U==0:return .5*s*s,np.ones_like(s),np.zeros_like(s)
    r=s/U;z=np.clip(r-1.,0.,1.)
    chi=betainc(5,5,z)
    # H'=s chi; integrate by parts against Beta(5,5) density
    H=.5*(s*s*chi-U*U*(chi+betainc(6,5,z)+3/11*betainc(7,5,z)))
    weight=r*630*z**4*(1-z)**4
    return H,chi,weight
class Sample:
    def __init__(self,n,M):
        self.M=M
        self.k,self.q,self.qi,m=grid(M)
        self.phi,self.grad,self.lap=window(M,center())
        self.keep=m<=(n-1)//3
        assert M>4*((n-1)//3)
        ids=self.k[:,self.keep].astype(int)
        self.src=(slice(None),)+tuple(ids)
        self.dst=(slice(None),self.keep)
    def read(self,t,a,da,nu):
        k,q,qi=self.k,self.q,self.qi
        def extend(x):
            z=np.zeros_like(k,dtype=complex);z[self.dst]=x[self.src];return z
        ua=extend(a);u=inv(ua);ut=inv(extend(da))
        gu=np.array([inv(1j*ua*k[i])for i in range(3)])
        adv=np.einsum('i...,ij...->j...',u,gu)
        divadv=np.einsum('ij...,ji...->...',gu,gu)
        phat=ft(divadv)*qi;phat[0,0,0]=0
        p=inv(phat)
        residual=adv+inv(1j*k*phat)
        # Exact projection error on padded grid = discarded convective force.
        omitted=inv(ft(residual)*(~self.keep))
        err=float(abs(ut+residual+nu*inv(ua*q)-omitted).max())
        assert err<1.e-9
        speed=np.sqrt(dot(u,u));rho2=dot(u,u)
        xi=u/np.maximum(speed,1e-100);ds=np.einsum('j...,ij...->i...',xi,gu)
        longitudinal=dot(xi,ds);Gu=(gu*gu).sum((0,1));Gv=dot(ds,ds)
        phi=self.phi;vx=dot(u,self.grad);rate=dot(u,ut);prod=dot(u,omitted)
        ans=dict(t=t,E=.5*rho2.mean(),Y=Gu.mean(),max_speed=speed.max(),
                 pde_residual=err,pressure_max=abs(p).max(),layers={})
        for U in [0.,1.,1.5]:
            H,chi,w=layer(speed,U)
            term=phi*w*longitudinal
            edge=chi*vx
            row=dict(H=(phi*H).mean(),dH=(phi*chi*rate).mean(),
                advection=(H*vx).mean(),boundary_p=(p*edge).mean(),
                pressure_work=(p*term).mean(),diffusion=nu*(H*self.lap).mean(),
                loss=nu*(phi*(chi*Gu+w*Gv)).mean(),truncation=(phi*chi*prod).mean(),
                gauge_err=(term+edge).mean())
            if U:
                u0=.125;L=u0**2*(U/u0)**(5/3);J=u0**2*(U/u0)**3
                low=np.clip(p,-L,L);high=(p-low)*np.clip((abs(p)-J)/J,0.,1.)
                row.update(low=(low*term).mean(),middle=((p-low-high)*term).mean(),high=(high*term).mean())
            row['defect']=row['dH']-(row['advection']+row['boundary_p']+row['pressure_work']+row['diffusion']-row['loss']+row['truncation'])
            ans['layers'][str(int(2*U))]=row
        return ans
def run(n,dt,M,every,sign=1):
    nu=.05;k,q,qi,m=grid(n)
    mask=3*m<n
    def rhs(x):
        b=ft(vec(inv(x),inv(1j*vec(k,x))))
        return (b-k*dot(k,b)*qi)*mask-nu*q*x
    samp=Sample(n,M)
    assert sign in [1,-1]
    a=sign*initial(n)
    assert np.max(abs(a*(~mask)))==0
    rows=[];steps=round(.3/dt);save=round(every/dt)
    assert steps%save==0 and abs(save*dt-every)<1.e-10
    for i in range(steps+1):
        p=rhs(a)
        if i%save==0:
            row=samp.read(i*dt,a,p,nu);rows.append(row)
            if (i//save)%5==0:print(n,M,i*dt,row['E'],row['layers']['2']['defect'],flush=True)
        if i==steps:break
        b=rhs(a+.5*dt*p);c=rhs(a+.5*dt*b);d=rhs(a+dt*c)
        a+=dt/6*(p+2*b+2*c+d)
    name='atom10' if sign==1 else 'reverse10'
    Path(f'{name}-{n}-{dt}-{M}-{every}.json').write_text(json.dumps(dict(n=n,sign=sign,M=M,dt=dt,every=every,center_index=center().tolist(),nu=nu,rows=rows),allow_nan=False)+'\n')
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]) if len(sys.argv)>5 else 1)
