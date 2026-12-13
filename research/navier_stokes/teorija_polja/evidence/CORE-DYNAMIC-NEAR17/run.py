import numpy as np
from scipy import fft
import json, argparse
from pathlib import Path

def run(n,dt,T,nu=.005,K=4,pert=.03,seed=17):
    rho=1/16; tau=1/(nu*K*K); lam=(31/32)/tau; Q=1.5
    k=np.array(np.meshgrid(fft.fftfreq(n,1/n),fft.fftfreq(n,1/n),fft.rfftfreq(n,1/n),indexing='ij')); k2=np.sum(k*k,axis=0); rad=np.sqrt(k2); invk=np.divide(1,k2,out=np.zeros_like(k2),where=k2!=0); mask=np.max(abs(k),axis=0)<n/3
    wt=np.ones(n//2+1);wt[1:-1]=2
    def F(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=1)/n**3
    def I(x):return fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),workers=1)*n**3
    def ip(a,b):return float(np.sum((a.conj()*b).real*wt))
    def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def proj(a):return (a-k*np.sum(k*a,axis=0)*invk)*mask
    def rot(a):return F(cross(I(a),I(1j*cross(k,a))))
    def rhs(a):return proj(rot(a))-nu*k2*a
    W=np.clip((k2-K*K)/(3*K*K),0,1); V=(rad>=K/2); w=W-rho*V
    x,y,z=np.meshgrid(*([np.arange(n)*2*np.pi/n]*3),indexing='ij'); v=np.array([1.2*np.sin(3*y),np.zeros_like(x),1.6*np.cos(3*x+2*y)])
    # independent 3D perturbations, same physical coefficients on every grid
    rng=np.random.default_rng(seed)
    for p in [(1,0,1),(2,1,1),(1,3,2),(4,1,2),(2,2,3),(1,1,0)]:
        p=np.array(p); a=rng.normal(size=3); a-=p*np.dot(p,a)/np.dot(p,p); a/=np.linalg.norm(a)
        v+=pert*a[:,None,None,None]*np.cos(p[0]*x+p[1]*y+p[2]*z+rng.uniform(0,2*np.pi))
    # add a high mode with phase chosen to favor positive initial feed; adjust all W>0 modes so Z(0)=0
    v[2]-=.7*np.cos(3*x+5*y)
    u=proj(F(v)); hi=u*(W>0); lo=u-hi; A=ip(hi,w*hi); C=ip(lo,w*lo); assert A>0 and C<0
    u=lo+np.sqrt(-C/A)*hi; u/=np.sqrt(ip(u,u)/2)
    def diag(u,t):
        N=proj(rot(u)); E=ip(u,u)/2; out=[]
        for K in (4,8,16):
            Q=min(1.5*(K/4)**(2/3),K/2)
            V=rad>=K/2; W=np.clip((k2-K*K)/(3*K*K),0,1); U=V*u; B=ip(U,U)/2
            if B<1e-25:continue
            q=ip(u,W*u)/(2*B); g=(W-q*V)*u; var=ip(g,g)/(2*B)
            b=u*(rad>=Q); Nb=proj(rot(b)); R=N-Nb
            def tangent(f):
                f=V*f; return f-ip(U,f)/(2*B)*U
            nb=tangent(Nb); nr=tangent(R)
            A=ip(g,nb)/B; remote=ip(g,nr)/B; D=nu*ip(g,k2*u)/B
            cap=np.sqrt(max(0,2*var/B*ip(nb,nb))); capr=np.sqrt(max(0,2*var/B*ip(nr,nr)))
            geom=A/cap if cap>1e-20 else 0.
            qdot=ip(g,N-nu*k2*u)/B
            out.append(dict(t=t,K=K,Q=Q,E=E,B=B,q=q,var=var,near=A,remote=remote,diss=D,cap=cap,capr=capr,geom=geom,qdot=qdot,identity=qdot-(A+remote-D),orth=ip(U,nb),covmargin=D-6*nu*K*K*var,capmargin=cap-abs(A),remote_margin=capr-abs(remote)))
        return out
    rows=diag(u,0.); steps=round(T/dt); dt=T/steps
    for i in range(steps):
        a=rhs(u); b=rhs(u+dt*a/2); c=rhs(u+dt*b/2); d=rhs(u+dt*c); u=proj(u+dt*(a+2*b+2*c+d)/6);rows.extend(diag(u,(i+1)*dt))
    return dict(n=n,dt=dt,T=T,nu=nu,pert=pert,seed=seed,rows=rows)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,default=24);p.add_argument('--dt',type=float,default=.01);p.add_argument('--T',type=float,default=.6);p.add_argument('--nu',type=float,default=.005);p.add_argument('--pert',type=float,default=.03);p.add_argument('--out',required=True);a=p.parse_args(); r=run(a.n,a.dt,a.T,a.nu,pert=a.pert);Path(a.out).write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items() if k!='rows'},flush=True)
