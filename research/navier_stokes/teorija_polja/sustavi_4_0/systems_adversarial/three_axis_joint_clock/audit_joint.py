"""Audit rational constant and actual matrix pointwise inequalities."""
from fractions import Fraction as F
import numpy as np
c=F(99,100);d=F(33,200);chi=F(6,25)
lo=F(244,1000);hi=F(245,1000);a_hi=F(409,1000)
assert c* (a_hi-F(1,6))<chi and 6*a_hi**2>1
xstar=F(33,97)
assert 6*xstar*xstar<1
f1p=lambda x:F(515,1000)-F(99,100)*x-F(4545,1000)*x*x
assert f1p(lo)>0>f1p(hi) and hi<xstar
f1_upper=d+F(515,1000)*hi-F(495,1000)*lo**2-F(1515,1000)*lo**3
assert f1_upper<chi
assert F(396,100)**2-4*F(855,100)*F(515,1000)<0
assert d<chi
# Non-probabilistic polynomial proof above handles all matrices; this is a separate numerical adversarial check.
rng=np.random.default_rng(20270101)
A=rng.normal(size=(100000,3,3)); A-=np.trace(A,axis1=-2,axis2=-1)[:,None,None]*np.eye(3)/3
r2=np.sum(A*A,axis=(1,2));A/=np.sqrt(r2)[:,None,None]
r=rng.uniform(0,1,len(A)); A*=r[:,None,None]
S=(A+A.transpose(0,2,1))/2; lam=np.linalg.eigvalsh(S)[:,-1]; w=np.stack([A[:,2,1]-A[:,1,2],A[:,0,2]-A[:,2,0],A[:,1,0]-A[:,0,1]],axis=-1)
m=np.einsum("ni,ni->n",w,w)
P=np.einsum("ni,nij,nj->n",w,S,w)
q=np.trace(A@A,axis1=-2,axis2=-1);T=np.trace(A@A@A,axis1=-2,axis2=-1)
C=2/(3*np.sqrt(6));alpha=1/np.sqrt(6)
shape=2*(lam-alpha*r)**2*(lam+2*alpha*r);align=(lam*m-P)/2
defect=float(chi)*r*r-P+float(c)*T+float(d)*q
assert np.max(abs(P-(C*r**3-shape-align+2*T/3)))<1e-14
assert np.min(defect)>=-1e-14 and np.min(shape)>=-1e-14 and np.min(align)>=-1e-14
# Near the two analytic optimizers, align vorticity to top strain eigenvector.
def A_opt(x,b):
    # r=M=1; strain eigenvalues x, (-x+sqrt(2b-3x^2))/2, (-x-sqrt(...))/2.
    s=np.sqrt(max(0.,2*b-3*x*x));S=np.diag([x,(-x+s)/2,(-x-s)/2])
    w=np.sqrt(2*(1-b))
    O=np.array([[0,0,0],[0,0,-w/2],[0,w/2,0]])
    return S+O
x0=(-.99+np.sqrt(.99**2+4*4.545*.515))/(2*4.545)
for X in [A_opt(x0,1.5*x0*x0),A_opt(alpha,1.)]:
    S=(X+X.T)/2;w=np.array([X[2,1]-X[1,2],X[0,2]-X[2,0],X[1,0]-X[0,1]])
    score=w@S@w-float(c)*np.trace(X@X@X)-float(d)*np.trace(X@X)
    assert score<=float(chi)
    print("near analytic maximum",score)
print("exact rational f1 upper",f1_upper,float(f1_upper),"high branch upper",c*(a_hi-F(1,6)),float(c*(a_hi-F(1,6))))
print("random matrices",len(A),"max realized clock score/r2",np.max((P-float(c)*T-float(d)*q)/(r*r)), "all identities PASS")
