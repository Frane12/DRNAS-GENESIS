"""Steady-shape decaying 3DNS flow, nu=1. Fourier-Galerkin passive probe test.
Dimensionless interval [0,2] with terminal T>=4. No exponential damping in
the propagated fields. It is restored analytically in the raw ridge solve."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[v]='1'
import numpy as np
from scipy.integrate import solve_ivp
from scipy.fft import fft2,ifft2
from scipy.sparse import lil_matrix
import json,sys
from pathlib import Path
from itertools import product

def basis(K,M):
    modes=[(i,j) for i in range(K+1) for j in range(-K,K+1) if i or j>0]
    idx={v:i for i,v in enumerate(modes)}
    k=np.array(modes).T
    kk=np.sum(k*k,axis=0)
    unit=k/np.sqrt(kk)
    n=len(modes)
    L=lil_matrix((n,n))
    for col,(i,j) in enumerate(modes):
        for d,e in product((0,1),(-1,1)):
            x,y=i+d*e,j+(1-d)*e
            v=(j if d else i)*e/2
            if max(abs(x),abs(y))>K or not v: continue
            if x<0 or (x==0 and y<0):
                v=-v;x,y=-x,-y
            L[idx[x,y],col]+=v
    L=L.tocsr()
    assert (L+L.T).nnz==0
    x,y=np.meshgrid(*([2*np.pi*np.arange(M)/M]*2),indexing='ij')
    U=np.array([np.sin(y),np.sin(x)])
    def coeff(f):
        return -np.sqrt(2)*fft2(f,norm='forward')[...,k[0],k[1]].imag
    def grid(c):
        z=np.zeros(c.shape[:-1]+(M,M),complex)
        z[...,k[0],k[1]]=-1j*np.sqrt(2)*c
        return ifft2(z,norm='forward').real
    def Q(v):return (unit*v).sum(axis=0)
    def sq(v):return (v*v).sum(axis=0)
    def f(v):return v*np.sqrt(sq(v))
    u0=coeff(U)
    c=(L@u0.T).T
    h=(L@c.T).T
    assert abs(np.linalg.norm(c)**2-0.5)<2e-14
    def propagate(V,delta,s,back):
        def rhs(z,u):
            u=u.reshape(-1,n)
            drift=(1 if back else -1)*delta*np.exp(-(s-z if back else z))
            return ((1-kk)*u+drift*(L@u.T).T).ravel()
        sol=solve_ivp(rhs,(0.,s),V.ravel(),method='DOP853',rtol=3e-11,atol=2e-13)
        assert sol.success
        return sol.y[:,-1].reshape(-1,n)
    return U, u0, c, h, kk, coeff, grid, Q, sq, f, propagate
def test(K,M,nq,A0,T):
    U, u0, c, h, kk, coeff, grid, Q, sq, f, propagate=basis(K,M)
    def point(t):
        A=A0*np.exp(-t)
        s=T-t
        H=np.exp(-3*s)
        a,g,l=np.split(grid(propagate(np.vstack([u0,c,h]),A,s,False)),3)
        a=a*A;g=-A**2*g;l=-A**3*l
        fa=f(a)
        C=np.mean(sq(a)**1.5)/3
        Cp=-np.mean((fa*g).sum(axis=0))
        ag=(a*g).sum(axis=0)
        sa=np.sqrt(sq(a))
        Cpp=np.mean(sa*sq(g)+np.divide(ag*ag,sa,out=np.zeros_like(sa),where=sa>0)-(fa*l).sum(axis=0))
        F=(A**4*np.mean(sq(U)**2)-np.exp(-4*s)*np.mean(sq(a)**2))/4+1519/150*A*A
        d=np.sqrt(F)*A*A*Q(coeff(f(U)))
        z=np.sqrt(F)*Q(propagate(coeff(fa),A,s,True))
        B=A*A*Q(c)/np.sqrt(F)
        assert abs(B@d)<2e-14
        assert abs(B@z-Cp)<2e-11
        dd=d@d;zz=z@z;dz=d@z
        zperp=z-d*(dz/dd)
        I=(B@zperp)**2/(zperp@zperp)
        row=dict(action=B@B,local=I,center=np.exp(3*t)*C,first=np.exp(3*t)*Cp,
                 second=np.exp(3*t)*Cpp,duality=abs(B@z-Cp),scaled_norm=np.sqrt(zz))
        # Adaptive scalar in the original basis. For a 2-by-2 matrix its
        # smaller eigenvalue is det/lambda_max to avoid catastrophic subtraction.
        lammax=.5*(dd+H**2*zz+np.hypot(dd-H**2*zz,2*H*dz))
        lammin=H**2*dd*(zperp@zperp)/lammax
        X=A*A
        theta=1e-4
        ridge=theta*min(lammin,X)/(1+X)
        assert 0<ridge<=theta*lammin
        for key,eps,amp in [('raw',1e-10,H),('raw_tiny',1e-18,H),
                            ('adapt',1e-10,1.),('faster',np.exp(-9*T),H),
                            ('slower',np.exp(-3*T),H),('balanced',1e-4*np.exp(-6*T),H),('measured',ridge,H)]:
            # Schur complement after eliminating the visible direct column
            captured=(B@z)**2/(zz-dz**2/(dd+eps)+eps/amp**2)
            assert -1e-15<=captured<=I+1e-13
            row[key]=I-captured
            if key=='measured':
                assert row[key]<=theta/(1+X)*(B@B)+1.e-16
                alpha_c=(B@z)/(H*(zz-dz**2/(dd+eps)+eps/H**2))
                alpha_d=-H*dz*alpha_c/(dd+eps)
                row['measured_residual']=eps*np.hypot(alpha_c,alpha_d)
                assert row['measured_residual']<=.5*np.sqrt(eps)*np.linalg.norm(B)*(1+1e-10)
            if key=='raw_tiny':
                row['raw_tiny_residual']=eps*abs(B@z)/(H*(zz-dz**2/(dd+eps)+eps/H**2))*np.hypot(1,H*dz/(dd+eps))
        return row
    xi,w=np.polynomial.legendre.leggauss(nq)
    rows=[point(t) for t in (xi+1.)]
    start=point(0.)
    end=point(2.)
    I={key:float(w@np.array([r[key] for r in rows])) for key in start}
    balance1=abs(end['center']-start['center']-I['first'])
    balance2=abs(end['first']-start['first']-I['second'])
    return dict(K=K,M=M,nq=nq,A0=A0,T=T,interval=[0,2],action=I['action'],local=I['local'],
                fraction=I['local']/I['action'],
                fractions_lost={key:I[key]/I['local'] for key in ('raw','raw_tiny','adapt','faster','slower','balanced','measured')},
                raw_tiny_residual=I['raw_tiny_residual'],measured_residual=I['measured_residual'],
                scaled_C3prime=I['first'],scaled_C3second=I['second'],err1=balance1,err2=balance2,
                max_duality=max(r['duality'] for r in rows))
if __name__=='__main__':
    K,M,nq=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
    data=[]
    for T in (4.,6.,8.,12.):
        d=test(K,M,nq,.3,T)
        print(d,flush=True)
        data.append(d)
    Path('terminals_%d_%d_%d.json'%(K,M,nq)).write_text(json.dumps(data,indent=2)+'\n')
