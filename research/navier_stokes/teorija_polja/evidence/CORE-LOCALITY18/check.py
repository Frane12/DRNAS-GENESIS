"""Finite-band locality diagnostic; full periodic Galerkin RHS. Not R3 certification."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from scipy import fft

def run(n,dt,T,nu,seed):
    K,Q,H,rho=4.,1.,16.,1/16
    x0=1+3*rho; lam=2*nu*K*K*x0
    kk=np.array(np.meshgrid(fft.fftfreq(n,1/n),fft.fftfreq(n,1/n),fft.rfftfreq(n,1/n),indexing='ij'))
    k=.75*kk; k2=np.sum(k*k,axis=0); rad=np.sqrt(k2); inv=np.divide(1,k2,out=np.zeros_like(k2),where=k2!=0)
    mask=np.max(abs(kk),axis=0)<n/3
    wt=np.ones(n//2+1);wt[1:-1]=2
    def F(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=1)/n**3
    def I(x):return fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),workers=1)*n**3
    def ip(a,b):return float(np.sum((a.conj()*b).real*wt))
    def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def proj(a):return (a-k*np.sum(k*a,axis=0)*inv)*mask
    def N(a):return proj(F(cross(I(a),I(1j*cross(k,a)))))
    def adv(a):
        u=I(a); return proj(-sum(F(u[j]*I(1j*k[j]*a)) for j in range(3)))
    def rhs(a):return N(a)-nu*k2*a
    U=np.clip((4*k2/K**2-1)/3,0,1);W=np.clip((k2/K**2-1)/3,0,1);V=W-rho*U
    Rw=(k2-K*K*x0)*V
    x,y,z=np.meshgrid(*([np.arange(n)*2*np.pi/n]*3),indexing='ij'); rng=np.random.default_rng(seed)
    modes=[((1,0,0),.3),((0,1,1),.3),((2,0,0),.4),((4,0,0),.7),((0,3,2),.5),((6,2,1),.6),((3,4,0),.5),((14,13,12),.5),((12,13,12),.4),((10,13,12),.5),((13,12,11),.5),((3,2,1),.4)]
    u0=np.zeros((3,n,n,n))
    for pp,amp in modes:
        p=np.array(pp); a=rng.normal(size=3); a-=p*np.dot(p,a)/np.dot(p,p); a/=np.linalg.norm(a)
        u0+=amp*a[:,None,None,None]*np.cos(p[0]*x+p[1]*y+p[2]*z+rng.uniform(0,2*np.pi))
    u=proj(F(u0));u/=np.sqrt(ip(u,u)/2)
    def diag(u,t):
        n=N(u); a=u*(rad<Q);b=u-a;c=b*(rad<H);h=b-c; zz=b*((rad>=H-2*K)&(rad<H));ell=(1-rho-V)*b
        nb=N(b);nc=N(c)
        J=ip(V*u,n);Jb=ip(V*b,nb);Jc=ip(V*c,nc);Ja=J-Jb
        # ell is finite frequency, S_ell is its symmetric gradient
        S=np.array([[I(1j*(k[j]*ell[i]+k[i]*ell[j])/2) for j in range(3)] for i in range(3)])
        bp,hp,zp=I(b),I(h),I(zz)
        def strain(p,q):return -float(np.mean(np.einsum('i...,ij...,j...->...',p,S,q)))
        signed=strain(hp,hp)+2*strain(hp,zp)
        L=float(np.sum(rad*np.sqrt(np.sum(abs(ell)**2,axis=0))*wt));La=float(np.sum(rad*np.sqrt(np.sum(abs(a)**2,axis=0))*wt))
        R=ip(u,Rw*u);Rlo=ip(u,Rw*u*(rad<H-2*K));
        rhoH=(1-rho)*((H-2*K)**2-K*K*x0)
        absorption=nu*rhoH-2*L
        tail=ip(h,h)+2*np.sqrt(max(0,ip(h,h)*ip(zz,zz)))
        remote_cap=(1+2/3*(2+Q/K))*La*ip(u*(rad>=K/2-Q),u*(rad>=K/2-Q))
        # q and projected near geometry; exact smooth donor crossing remainder
        B=ip(u,U*u)/2;Z=ip(u,V*u)/2;q=ip(u,W*u)/(2*B)
        var=ip(u,U*(W-q)**2*u)/(2*B) # W is already W/U wherever U>0
        Rmargin=R-6*K*K*B*(var+(q-rho)**2)
        return dict(t=t,E=ip(u,u)/2,B=B,Z=Z,J=J,Ja=Ja,Jb=Jb,Jc=Jc,R=R,Rlo=Rlo,L=L,La=La,absorption=absorption,near_net=Jb-nu*R,band_net=Jc-nu*Rlo,absorption_margin=Jc-nu*Rlo-(Jb-nu*R),high_work=Jb-Jc,high_cap=L*tail,high_margin=L*tail-abs(Jb-Jc),remote_cap=remote_cap,remote_margin=remote_cap-abs(Ja),Rmargin=Rmargin,split_error=abs(Jb-Jc-signed),strain_error=abs(Jb-strain(bp,bp)),operator_error=np.sqrt(ip(n-adv(u),n-adv(u))),energy_defect=abs(ip(u,n)),differential_error=abs(ip(V*u,rhs(u))+lam*Z-(J-nu*R)),tail_energy=ip(h,h)/2,buffer_energy=ip(zz,zz)/2)
    rows=[diag(u,0.)]; steps=round(T/dt); dt=T/steps
    for i in range(steps):
        a=rhs(u);b=rhs(u+dt*a/2);c=rhs(u+dt*b/2);d=rhs(u+dt*c);u=proj(u+dt*(a+2*b+2*c+d)/6);rows.append(diag(u,(i+1)*dt))
    return dict(n=n,dt=dt,T=T,nu=nu,seed=seed,K=K,Q=Q,H=H,rows=rows)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,default=48);p.add_argument('--dt',type=float,default=.005);p.add_argument('--T',type=float,default=.02);p.add_argument('--nu',type=float,default=.2);p.add_argument('--seed',type=int,default=81);p.add_argument('--out',required=True);a=p.parse_args(); r=run(a.n,a.dt,a.T,a.nu,a.seed);Path(a.out).write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items() if k!='rows'},flush=True)
