"""Standalone second calculation of the periodic p3 case. No imports from the
original run. Full lattice, collocation generator, adaptive RK45, SVD, and
endpoint differences of the moment. The lattice resolution is fixed to K=6.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.integrate import solve_ivp
from pathlib import Path
import json
K=6
k=np.arange(-K,K+1)
kx,ky=np.meshgrid(k,k,indexing='ij')
kx,ky=kx.ravel(),ky.ravel()
k2=kx**2+ky**2
n=k2.size
# Collocation with padding. The maximum frequency of U times a derivative is K+1.
N=18
x,y=np.meshgrid(*([2*np.pi*np.arange(N)/N]*2),indexing='ij')
V=np.exp(1j*(x.ravel()[:,None]*kx+y.ravel()[:,None]*ky))
Adv=(V.conj().T@((1j*(np.sin(y.ravel())[:,None]*kx+np.sin(x.ravel())[:,None]*ky))*V))/N**2
assert np.max(abs(Adv.imag))+np.max(abs(Adv+Adv.conj().T))<1e-12
Adv=Adv.real
Adv[abs(Adv)<1e-13]=0
assert np.max(abs(Adv+Adv.T))<1e-12
heat=1-k2
heat[k2==0]=0
M=96
x,y=np.meshgrid(*([2*np.pi*np.arange(M)/M]*2),indexing='ij')
U=np.array([np.sin(y),np.sin(x)])
C=np.array([np.sin(x)*np.cos(y),np.sin(y)*np.cos(x)])
def coeff(z):
    return np.fft.fft2(z,norm='forward')[:,kx,ky].imag
def real(z):
    out=np.zeros((2,M,M),complex);out[:,kx,ky]=1j*z
    return np.fft.ifft2(out,norm='forward').real
def sol(f,A,h,adj=False):
    L=Adv.T if adj else Adv
    def fun(r,z):
        z=z.reshape(2,-1)
        return (heat*z-A*np.exp(-(h-r if adj else r))*(L@z.T).T).ravel()
    run=solve_ivp(fun,(0.,h),f.ravel(),method='RK45',atol=2e-14,rtol=1e-11)
    assert run.success
    return run.y[:,-1].reshape(2,-1)
def longitudinal(a):
    return (a[0]*kx+a[1]*ky)/np.sqrt(np.maximum(1,k2))
def co(t,T):
    A=.3*np.exp(-t)
    return A*real(sol(coeff(U),A,T-t))
def moment(t,T):
    return np.mean(np.linalg.norm(co(t,T),axis=0)**3)*np.exp(3*t)/3
def deriv(t,T):
    h=.002
    return (moment(t-2*h,T)-8*moment(t-h,T)+8*moment(t+h,T)-moment(t+2*h,T))/(12*h)
def val(t,T):
    a=co(t,T);r=T-t;A=.3*np.exp(-t)
    fa=np.linalg.norm(a,axis=0)*a
    back=sol(coeff(fa),A,r,True)
    F=(1.25*A**4-np.exp(-4*r)*np.mean(np.linalg.norm(a,axis=0)**4))/4+1519/150*A*A
    d=np.sqrt(F)*A*A*longitudinal(coeff(U*np.linalg.norm(U,axis=0)))
    z=np.sqrt(F)*longitudinal(back)
    B=A*A/np.sqrt(F)*longitudinal(coeff(C))
    H=np.exp(-3*r)
    # Column rescaling here is only for the orthogonal projection.
    W=np.column_stack([d,z])
    q,_=np.linalg.qr(W)
    loc=np.linalg.norm(q.T@B)**2
    # Regularized calculation uses the original unscaled matrix.
    v,s,_=np.linalg.svd(W*[1,H],full_matrices=False)
    mu=(v.T@B)**2
    assert np.abs(sum(mu)-loc)<1e-15
    values=[B@B,loc,np.exp(3*t)*(B@z)]
    for e in [1e-18,1e-4*np.exp(-6*T),1e-4*min(s[-1]**2,A**2)/(1+A**2)]:
        values.append(sum(mu*e/(s*s+e)))
    return np.array(values)
rows=json.loads(Path('terminals_6_96_16.json').read_text())
out=[]
for ref in rows:
    T=ref['T']
    xi,wt=np.polynomial.legendre.leggauss(16)
    a,l,fp,*loss=wt@np.array([val(t,T) for t in (1+xi)])
    d1=moment(2,T)-moment(0,T)
    d2=deriv(2,T)-deriv(0,T)
    diff=dict(T=T,action_abs=abs(a-ref['action']),local_abs=abs(l-ref['local']),
              first_abs=abs(fp-ref['scaled_C3prime']),first_edge=abs(fp-d1),
              second_edge=abs(d2-ref['scaled_C3second']),
              loss_abs=max(abs(v/l-ref['fractions_lost'][k]) for v,k in zip(loss,['raw_tiny','balanced','measured'])))
    print(diff,flush=True)
    assert max(v for k,v in diff.items() if k!='T')<2e-9
    out.append(diff)
Path('independent.json').write_text(json.dumps(out,indent=2)+'\n')
