"""Discrete Stokes spectrum and matched linear relaxation for NOSLIP-YOYO01."""
import argparse,json
import numpy as np
from scipy.sparse import bmat
from scipy.sparse.linalg import splu,eigsh,LinearOperator
from skfem import Basis,ElementVector,ElementTetP2,ElementTetP1,LinearForm,asm
from skfem.helpers import dot
from noslip_yoyo01_fem import mesh_for,mass,stiff,divergence

def run(geometry,h,A,nu,T,dt,k):
    mesh,Vtarget=mesh_for(geometry,h)
    U=Basis(mesh,ElementVector(ElementTetP2()),intorder=6)
    S=Basis(mesh,ElementTetP1(),intorder=6)
    wall=U.get_dofs().all()
    vfree=np.setdiff1d(np.arange(U.N),wall)
    M=asm(mass,U).tocsc()[vfree,:][:,vfree]
    K=asm(stiff,U).tocsc()[vfree,:][:,vfree]
    B=asm(divergence,U,S).tocsc()[1:,:][:,vfree]
    n=M.shape[0]; npres=B.shape[0]
    def factor(mat): return splu(bmat([[mat,B.T],[B,None]],format='csc'))
    def solve(lu,f):
        z=lu.solve(np.r_[f,np.zeros(npres)])
        return z[:n],z[n:]
    Lk=factor(K); Lm=factor(M); ML=splu(M)
    def action(x): return M@solve(Lk,M@x)[0]
    op=LinearOperator((n,n),matvec=action,dtype=float)
    mi=LinearOperator((n,n),matvec=ML.solve,dtype=float)
    rng=np.random.default_rng(42)
    vals,vec=eigsh(op,k=k,M=M,Minv=mi,which='LA',tol=1e-9,v0=rng.standard_normal(n))
    ix=np.argsort(1/vals); lam=1/vals[ix]; vec=vec[:,ix]
    residuals=[]; divs=[]
    for j in range(k):
        x=vec[:,j]; y,p=solve(Lk,M@x)
        residuals.append(float(np.linalg.norm(K@x+B.T@(p*lam[j])-lam[j]*(M@x))/np.linalg.norm(lam[j]*(M@x))))
        divs.append(float(np.linalg.norm(B@x)))
    def initial(x):
        d=x-np.array([1.5,0,0]).reshape(3,*([1]*(x.ndim-1)))
        b=.67; q=np.maximum(1-np.sum(d*d,axis=0)/b**2,0)
        g=1+.25*d[0]/b+.15*d[2]/b
        dg=np.array([.25,0,.15]).reshape(3,*([1]*(x.ndim-1)))/b
        df=-8*d/b**2*q**3*g+q**4*dg
        return np.array([df[1]-.3*df[2],.25*df[2]-df[0],.3*df[0]-.25*df[1]])
    @LinearForm
    def load(v,w): return dot(initial(w.x),v)
    u=solve(Lm,asm(load,U)[vfree])[0]
    u*=A*np.sqrt(Vtarget)/np.sqrt(u@(M@u))
    E0=.5*float(u@(M@u)); coeff=vec.T@(M@u)
    fractions=coeff**2/(2*E0)
    steps=int(round(T/dt)); dt=T/steps
    L=factor(M+dt*nu*K/2); R=M-dt*nu*K/2
    trace=[[0.,1.,float(u@(K@u)/(u@(M@u)))]]
    T90=None; T99=None; Eprev=1.; dissip=0.; balance=0.
    for i in range(steps):
        old=u; u=solve(L,R@old)[0]
        mid=(old+u)/2; dissip+=dt*nu*float(mid@(K@mid))
        E=.5*float(u@(M@u))/E0; t=(i+1)*dt
        balance=max(balance,abs(E-1+dissip/E0))
        if T90 is None and E<=.1: T90=t-dt+dt*(Eprev-.1)/(Eprev-E)
        if T99 is None and E<=.01: T99=t-dt+dt*(Eprev-.01)/(Eprev-E)
        trace.append([t,E,float(u@(K@u)/(u@(M@u)))])
        Eprev=E
    return dict(geometry=geometry,h=h,A=A,nu=nu,T=T,dt=dt,tetrahedra=int(mesh.t.shape[1]),
        eigenvalues=lam.tolist(),eigen_residuals=residuals,weak_divergence=divs,
        orthogonality_error=float(np.max(abs(vec.T@(M@vec)-np.eye(k)))),
        initial_mode_energy_fractions=fractions.tolist(),initial_captured_fraction=float(sum(fractions)),
        initial_rayleigh=trace[0][2],linear_T90=T90,linear_T99=T99,
        spectral_T99_bound=float(np.log(100)/(2*nu*lam[0])),
        global_balance_error=balance,trace=trace)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--geometry',choices=['sphere','torus'],required=True)
    for k,d in [('h',.32),('A',.4),('nu',.07),('T',4.),('dt',.01)]:p.add_argument('--'+k,type=float,default=d)
    p.add_argument('--k',type=int,default=12);p.add_argument('--out',default='result.json')
    a=p.parse_args(); r=run(a.geometry,a.h,a.A,a.nu,a.T,a.dt,a.k)
    with open(a.out,'w') as f:json.dump(r,f,indent=2,allow_nan=False)
    print(json.dumps({k:v for k,v in r.items() if k!='trace'},indent=2,allow_nan=False))
