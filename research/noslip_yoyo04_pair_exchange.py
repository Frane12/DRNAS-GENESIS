"""Paired no-slip NS response; midpoint exchange budget and linear control."""
import argparse,json
import numpy as np
from scipy.sparse import bmat
from scipy.sparse.linalg import splu
from skfem import Basis,ElementVector,ElementTetP2,ElementTetP1,LinearForm,asm
from skfem.helpers import dot,grad
from noslip_yoyo01_fem import mesh_for,mass,stiff,divergence,convection
@LinearForm
def cross_convection(v,w):
    a,b=w.a,w.b
    return .5*(dot(np.einsum('ij...,j...->i...',b.grad,a),v)-dot(np.einsum('ij...,j...->i...',grad(v),a),b))

def run(geometry,h,A,nu,T,dt):
    mesh,Vtarget=mesh_for(geometry,h)
    U=Basis(mesh,ElementVector(ElementTetP2()),intorder=6)
    S=Basis(mesh,ElementTetP1(),intorder=6)
    M=asm(mass,U).tocsc(); K=asm(stiff,U).tocsc(); B=asm(divergence,U,S).tocsc()
    wall=U.get_dofs().all(); free=np.setdiff1d(np.arange(U.N+S.N),np.r_[wall,U.N])
    def factor(mat): return splu(bmat([[mat,-B.T],[B,None]],format='csc')[free,:][:,free].tocsc())
    def solve(lu,f):
        z=np.zeros(U.N+S.N); z[free]=lu.solve(np.r_[f,np.zeros(S.N)][free]); return z[:U.N]
    def initial(x):
        d=x-np.array([1.5,0,0]).reshape(3,*([1]*(x.ndim-1)))
        b=.67; q=np.maximum(1-np.sum(d*d,axis=0)/b**2,0)
        g=1+.25*d[0]/b+.15*d[2]/b
        dg=np.array([.25,0,.15]).reshape(3,*([1]*(x.ndim-1)))/b
        df=-8*d/b**2*q**3*g+q**4*dg
        return np.array([df[1]-.3*df[2],.25*df[2]-df[0],.3*df[0]-.25*df[1]])
    @LinearForm
    def load(v,w):return dot(initial(w.x),v)
    masslu=factor(M); u=solve(masslu,asm(load,U)); u*=A*np.sqrt(Vtarget)/np.sqrt(u@(M@u))
    en=lambda u:.5*float(u@(M@u))
    gradnorm=lambda u:float(u@(K@u))
    nlin=lambda a,b:asm(cross_convection,U,a=U.interpolate(a),b=U.interpolate(b))
    bu=solve(masslu,nlin(u,u)); au=solve(masslu,K@u)
    c=solve(masslu,nlin(u,bu)+nlin(bu,u))
    cubic=2*nu*(gradnorm(bu)+float(au@(M@c)))/(3*float(u@(M@u)))
    E0=en(u); bn=2*en(bu)
    p=u.copy(); n=-u.copy(); lin=u.copy()
    steps=int(round(T/dt));dt=T/steps
    L=factor(M+dt*nu*K/2); Rmat=M-dt*nu*K/2
    def step(old):
        trial=old.copy(); f=Rmat@old
        for it in range(60):
            mid=(old+trial)/2; new=solve(L,f-dt*asm(convection,U,vel=U.interpolate(mid)))
            err=np.linalg.norm(new-trial)/max(np.linalg.norm(new),1e-14);trial=new
            if err<1e-10:return new
        raise RuntimeError('midpoint iteration failed')
    trace=[]; maxresm=maxresd=0.; cumulative_m=cumulative_d=0.; maxcum=0.; max_discrete_div=0.
    roots=[]; jprev=None; tprev=None
    for i in range(steps):
        pn=step(p); nn=step(n); ln=solve(L,Rmat@lin)
        m0=(p+n)/2;d0=(p-n)/2;m1=(pn+nn)/2;d1=(pn-nn)/2
        m=(m0+m1)/2;d=(d0+d1)/2
        J=-float(m@nlin(d,d)); Dm=nu*gradnorm(m);Dd=nu*gradnorm(d)
        rm=(en(m1)-en(m0))/dt-J+Dm; rd=(en(d1)-en(d0))/dt+J+Dd
        maxresm=max(maxresm,abs(rm));maxresd=max(maxresd,abs(rd))
        cumulative_m+=dt*(J-Dm);cumulative_d+=dt*(-J-Dd)
        maxcum=max(maxcum,abs(en(m1)-cumulative_m)/E0,abs(en(d1)-E0-cumulative_d)/E0)
        t=(i+1)*dt;tm=t-dt/2
        if jprev is not None and jprev*J<0:roots.append(float(tprev-jprev*(tm-tprev)/(J-jprev)))
        jprev=J;tprev=tm
        Em=en(m1);Ed=en(d1);El=en(ln); G=np.log(El/(Em+Ed))
        max_discrete_div=max(max_discrete_div,float(np.linalg.norm(B@pn)),float(np.linalg.norm(B@nn)))
        trace.append(dict(t=t,tm=tm,Em=Em,Ed=Ed,El=El,J=J,Dm=Dm,Dd=Dd,G=float(G),
            lambda_m=gradnorm(m1)/(2*Em) if Em>0 else None,lambda_d=gradnorm(d1)/(2*Ed),
            lambda_linear=gradnorm(ln)/(2*El),resm=rm,resd=rd))
        p,n,lin=pn,nn,ln
    return dict(geometry=geometry,h=h,A=A,nu=nu,T=T,dt=dt,E0=E0,Bnorm_sq=bn,
        initial_cubic_coefficient=cubic,first_midpoint_J_over_time=trace[0]['J']/trace[0]['tm'],
        first_gain_over_t3=trace[0]['G']/dt**3,J_roots=roots,
        G_min=min(x['G'] for x in trace),G_max=max(x['G'] for x in trace),G_final=trace[-1]['G'],
        max_Em_fraction=max(x['Em']/(x['Em']+x['Ed']) for x in trace),
        max_step_residual_m=maxresm,max_step_residual_d=maxresd,max_cumulative_budget_error=maxcum,
        max_weak_divergence=max_discrete_div,trace=trace)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--geometry',choices=['sphere','torus'],required=True)
    for k,d in [('h',.32),('A',.4),('nu',.07),('T',2.),('dt',.005)]:p.add_argument('--'+k,type=float,default=d)
    p.add_argument('--out',default='result.json');a=p.parse_args()
    r=run(a.geometry,a.h,a.A,a.nu,a.T,a.dt)
    with open(a.out,'w') as f:json.dump(r,f,indent=2,allow_nan=False)
    print(json.dumps({k:v for k,v in r.items() if k!='trace'},indent=2,allow_nan=False))
