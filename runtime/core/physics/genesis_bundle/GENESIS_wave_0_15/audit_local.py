"""Cross-check local derivatives against original 0.13 gradient Hessian; finite differences for first derivatives."""
import json
import numpy as np
from self_wave import local,m
from unknown_search import hess
rng=np.random.default_rng(151327); err=0.; grad_err=0.
for i in range(80):
    bg=rng.normal(size=(2,2)); bg*=rng.uniform(.1,.96)/np.linalg.norm(bg)
    v=bg[:,0][None,:]; x=bg[:,1][None,:]; p,lx,M,C,L,S=local(v,x)
    b=np.zeros((2,4)); b[:,:2]=bg; H=hess(b,m)
    idx=[0,4]; jdx=[1,5]; err=max(err,np.max(abs(M[0]-H[np.ix_(idx,idx)])),np.max(abs(C[0]-H[np.ix_(idx,jdx)])))
    delta=1e-5
    for j in range(2):
        d=np.zeros((1,2)); d[0,j]=delta
        for k,answer in ((0,p[0,j]),(1,lx[0,j])):
            dp=local(v+d,x)[4] if k==0 else local(v,x+d)[4]
            dm=local(v-d,x)[4] if k==0 else local(v,x-d)[4]
            grad_err=max(grad_err,abs(float((dp-dm)[0]/(2*delta))-answer))
assert err<1e-10 and grad_err<1e-7
print(json.dumps(dict(backgrounds=80,max_hessian_error=err,max_finite_difference_gradient_error=grad_err,status='PASSED'),indent=2))
