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
    # Raw derivatives of the projected Galerkin ODE, independent of stored time differences.
    def bil(a,b):return proj(F(cross(I(a),I(1j*cross(k,b)))))
    def adv(a,b):
        av=I(a); return -proj(F(sum(av[i]*I(1j*k[i]*b) for i in range(3))))
    def step(v,h):
        a=rhs(v); b=rhs(v+h*a/2); c=rhs(v+h*b/2); d=rhs(v+h*c)
        return proj(v+h*(a+2*b+2*c+d)/6)
    def advance(v,h,m=4):
        for _ in range(m):v=step(v,h/m)
        return v
    def qvalue(v,W,V):return ip(v,W*v)/ip(v,V*v)
    def diag(v,t):
        f=rhs(v); g=bil(f,v)+bil(v,f)-nu*k2*f
        j=bil(g,v)+2*bil(f,f)+bil(v,g)-nu*k2*g
        gadv=adv(f,v)+adv(v,f)-nu*k2*f
        jadv=adv(g,v)+2*adv(f,f)+adv(v,g)-nu*k2*g
        vals=[]
        hs=[.02,.01,.005]
        future=[advance(v,h) for h in hs]
        for K in (4,8):
            W=np.clip((k2-K*K)/(3*K*K),0,1); V=(rad>=K/2)
            def jet(P):return np.array([ip(v,P*v)/2,ip(v,P*f),ip(f,P*f)+ip(v,P*g),3*ip(f,P*g)+ip(v,P*j)])
            B=jet(V); A=jet(W)
            if B[0]<1e-20:continue
            q=A[0]/B[0]; q1=(A[1]-q*B[1])/B[0]; q2=(A[2]-q*B[2]-2*q1*B[1])/B[0]; q3=(A[3]-q*B[3]-3*q1*B[2]-3*q2*B[1])/B[0]
            # Independent advection-based acceleration and jerk evaluated at same state.
            q2a=(ip(f,W*f)+ip(v,W*gadv)-q*(ip(f,V*f)+ip(v,V*gadv))-2*q1*B[1])/B[0]
            q3a=(3*ip(f,W*gadv)+ip(v,W*jadv)-q*(3*ip(f,V*gadv)+ip(v,V*jadv))-3*q1*(ip(f,V*f)+ip(v,V*gadv))-3*q2a*B[1])/B[0]
            errs=[]
            for h,w in zip(hs,future):
                delta=qvalue(w,W,V)-q; p2=h*q1+h*h*q2/2; p3=p2+h**3*q3/6
                errs.append(dict(h=h,actual=delta,err2=abs(delta-p2),err3=abs(delta-p3),sign2=bool(np.sign(delta)==np.sign(p2)),sign3=bool(np.sign(delta)==np.sign(p3))))
            vals.append(dict(t=t,K=K,B=B[0],q=q,q1=q1,q2=q2,q3=q3,advection_q2_defect=abs(q2-q2a),advection_q3_defect=abs(q3-q3a),errors=errs))
        return vals
    rows=diag(u,0.)
    steps=round(T/dt); dt=T/steps
    for i in range(steps):
        u=step(u,dt)
    rows+=diag(u,T)
    return dict(n=n,dt=dt,T=T,nu=nu,pert=pert,seed=seed,rows=rows)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,default=24);p.add_argument('--dt',type=float,default=.01);p.add_argument('--T',type=float,default=.6);p.add_argument('--nu',type=float,default=.005);p.add_argument('--pert',type=float,default=.03);p.add_argument('--out',required=True);a=p.parse_args(); r=run(a.n,a.dt,a.T,a.nu,pert=a.pert);Path(a.out).write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items() if k!='rows'},flush=True)
