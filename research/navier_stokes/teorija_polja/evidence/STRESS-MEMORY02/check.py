"""STRESS-MEMORY02: exact sphere moments and R3 Gaussian full RHS tests.
Time panels are prescribed stress histories, NOT Navier-Stokes evolutions.
"""
import json, math, sys
from fractions import Fraction as F
from random import Random
import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_hermite
from pathlib import Path

def rational():
    rng=Random(261215); checks=0
    for _ in range(3000):
        a=[[F(rng.randint(-8,8),rng.randint(1,8)) for j in range(3)] for i in range(3)]
        R=[[sum(a[i][k]*a[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
        T=sum(R[i][i] for i in range(3)); R2=sum(x*x for row in R for x in row)
        avg1=R2/3
        avg2=F(0)
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    for l in range(3):
                        avg2+=R[i][j]*R[k][l]*F(int(i==j and k==l)+int(i==k and j==l)+int(i==l and j==k),15)
        D=sum((R[i][j]-(T/3 if i==j else 0))**2 for i in range(3) for j in range(3))
        assert avg1-avg2==D/5; checks+=1
        assert 0<=D/5<= (4*T*T-2*R2)/15;checks+=1
    return checks

# P(x) exp(-|x|²/2); x.P = div P = 0 for each field.
swirl=[{(0,1,0):-1},{(1,0,0):1},{}]
isotropic=[{(0,3,1):1,(0,1,3):-1},{(1,0,3):1,(3,0,1):-1},{(3,1,0):1,(1,3,0):-1}]
# even polynomial under inversion; covariance isotropic by cyclic symmetry.
mixed=[{**a,**{k:.35*v for k,v in b.items()}} for a,b in zip(swirl,isotropic)]
def rotate(p):
    return [{(k[2],k[0],k[1]):v for k,v in p[(i-1)%3].items()} for i in range(3)]

def stress(p,k):
    k=np.atleast_2d(k); out=np.zeros((len(k),3,3),complex)
    gauss=np.pi**1.5*np.exp(-np.sum(k*k,axis=1)/4)
    cache=[{d:(-1j)**d*eval_hermite(d,k[:,i]/2)/2**d for d in range(9)} for i in range(3)]
    for i in range(3):
        for j in range(3):
            for a,av in p[i].items():
                for b,bv in p[j].items():
                    out[:,i,j]+=av*bv*cache[0][a[0]+b[0]]*cache[1][a[1]+b[1]]*cache[2][a[2]+b[2]]
    return out*gauss[:,None,None]
def polyval(p,x):
    return np.stack([sum((v*np.prod(x**a,axis=-1) for a,v in c.items()),np.zeros(x.shape[:-1])) for c in p],axis=-1)
def project(R,n):
    f=np.einsum('...ij,...j->...i',R,n);return f-n*np.sum(f*n,axis=-1,keepdims=True)
def dev(R): return R-np.eye(3)*np.trace(R)/3

def gauss_stress(p, k):
    a,w=hermgauss(28);x=np.stack(np.meshgrid(a,a,a,indexing='ij'),axis=-1).reshape(-1,3)
    w=np.prod(np.stack(np.meshgrid(w,w,w,indexing='ij'),axis=-1),axis=-1).ravel()
    v=polyval(p,x);S=np.einsum('ni,nj->nij',v,v); y=np.einsum('n,nij->ij',w*np.exp(-1j*(x@k)),S)
    # M1 upper via Cauchy, and M2 via exact polynomial integration.
    e=np.sum(v*v,axis=1); T=np.dot(w,e);M2=np.dot(w,e*np.sum(x*x,axis=1));return y,T,M2

def main():
    mu,w=leggauss(20);phi=np.arange(48)*2*np.pi/48
    n=np.stack(np.broadcast_arrays(np.sqrt(1-mu[:,None]**2)*np.cos(phi),np.sqrt(1-mu[:,None]**2)*np.sin(phi),mu[:,None]),axis=-1).reshape(-1,3)
    w=np.repeat(w/2/48,48);assert abs(sum(w)-1)<1e-13
    rad=[.5,.25,.125,.0625,.03125,.015625]
    out=[];max_quad=0.;max_sphere=0.;max_violation=0.
    for name,p,even in [('swirl',swirl,True),('isotropic',isotropic,True),('mixed',mixed,False)]:
        R=stress(p,[[0,0,0]])[0].real;_,T,M2=gauss_stress(p,np.zeros(3));M1=np.sqrt(T*M2)
        Q= np.sum(dev(R)**2)/5; actual=np.dot(w,np.sum(abs(project(R,n))**2,axis=1));max_sphere=max(max_sphere,abs(actual-Q)/max(1,Q))
        assert abs(actual-Q)<1e-10*max(1,Q)
        errs=[]
        for k in [np.array([.2,.3,-.4]),np.array([.05,-.02,.08])]:
            q,*_=gauss_stress(p,k); exact=stress(p,[k])[0];err=np.max(abs(q-exact))/max(1,T);max_quad=max(max_quad,err);assert err<2e-12
        for r in rad:
            act=project(stress(p,r*n),n); lead=project(R,n); delta=np.sqrt(np.dot(w,np.sum(abs(act-lead)**2,axis=1)))
            rms=np.sqrt(np.dot(w,np.sum(abs(act)**2,axis=1)))
            cap=r*M1/2 if not even else r*r*M2/4
            max_violation=max(max_violation,delta-cap); assert delta<=cap+1e-10*max(1,T)
            errs.append(dict(r=r,normalized_force_rms=float(rms/T),normalized_remainder=float(delta/T),normalized_bound=float(cap/T)))
        out.append(dict(name=name,trace=float(T),deviator_fraction=float(np.linalg.norm(dev(R))/T),limit_normalized=float(np.sqrt(Q)/T),rows=errs))
    # Prescribed three equal consecutive rotations of a swirl. Exact heat integration at each radius.
    ps=[swirl,rotate(swirl),rotate(rotate(swirl))];Rs=[stress(p,[[0,0,0]])[0].real for p in ps]
    Rbar=sum(Rs);assert np.linalg.norm(dev(Rbar))<1e-12
    Tbar=np.trace(Rbar);M2bar=sum(gauss_stress(p,np.zeros(3))[2] for p in ps)
    time=[]
    for nu in [.003,.08]:
        rows=[]
        for r in rad:
            z=nu*r*r;weights=[np.exp(-z*(2-j))*(-np.expm1(-z))/z for j in range(3)]
            mat=sum(h*stress(p,r*n) for h,p in zip(weights,ps));Rr=sum(h*R for h,R in zip(weights,Rs));act=project(mat,n)
            rms=np.sqrt(np.dot(w,np.sum(abs(act)**2,axis=1)));lead=project(Rr,n);err=np.sqrt(np.dot(w,np.sum(abs(act-lead)**2,axis=1)))
            cap=r*r*M2bar/4;max_violation=max(max_violation,err-cap);assert err<=cap+1e-10*Tbar
            assert rms<=np.linalg.norm(dev(Rr))/np.sqrt(5)+cap+1e-10*Tbar
            rows.append(dict(r=r,normalized_memory_rms=float(rms/Tbar),normalized_bound=float((np.linalg.norm(dev(Rr))/np.sqrt(5)+cap)/Tbar)))
        time.append(dict(nu=nu,rows=rows))
    res=dict(exact_checks=rational(),full_space_fields=3,instantaneous_diagnostics=18,synthetic_memory_diagnostics=12,max_relative_quadrature_defect=max_quad,max_relative_spherical_defect=max_sphere,max_violation=max_violation,fields=out,memory=time,scope='R3 Gaussian exact stress Fourier RHS; prescribed histories not DNS; no continuation claim',global_R3='OPEN')
    Path(sys.argv[1] if len(sys.argv)>1 else 'result.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps({k:v for k,v in res.items() if k not in ('fields','memory')}))
if __name__=='__main__':main()
