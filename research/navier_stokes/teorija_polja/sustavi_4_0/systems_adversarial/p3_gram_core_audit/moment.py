"""Independent 2D3C audit. Real half-space sine/cosine basis, DOP853,
off-grid Gauss-Legendre quadrature, Gram eigensolves. No repo imports."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix
from scipy.fft import fft2,ifft2
from itertools import product
from pathlib import Path
import json,sys
def audit(K,nq,T):
    nu=0.02
    modes=[(i,j) for i in range(K+1) for j in range(-K,K+1) if i or j>0]
    index={p:i for i,p in enumerate(modes)}
    n=len(modes)
    k=np.array(modes).T
    kk=(k**2).sum(axis=0)
    unit=k/np.sqrt(kk)
    def drift(sine):
        m=lil_matrix((n,n))
        for col,(i,j) in enumerate(modes):
            for d,e in product((0,1),(-1,1)):
                x,y=i+d*e,j+(1-d)*e
                factor=(j if d else i)*e/2
                if max(abs(x),abs(y))>K or not factor:continue
                if x<0 or (x==0 and y<0):
                    x,y=-x,-y
                    if sine:factor=-factor
                m[index[x,y],col]+=factor
        m=m.tocsr()
        assert (m+m.T).nnz==0
        return m
    sine=drift(True)
    cosine=drift(False)
    M=12*K+1
    x,y=np.meshgrid(*([2*np.pi*np.arange(M)/M]*2),indexing='ij')
    def sproj(f):
        return -np.sqrt(2)*fft2(f,norm='forward')[...,k[0],k[1]].imag
    def grid(c,sin=True):
        z=np.zeros(c.shape[:-1]+(M,M),complex)
        z[...,k[0],k[1]]=c*np.sqrt(2)*(-1j if sin else 1)
        return ifft2(z,norm='forward').real
    def mean_dot(v,w):
        return np.mean(np.sum(v*w,axis=0))
    def sq(v):return (v*v).sum(axis=0)
    def backward(t,Y):
        u=Y.reshape(n,n)
        return (np.exp(-nu*(T-t))*(sine@u)-nu*kk[:,None]*u).ravel()
    def forward(t,a):
        return -np.exp(-nu*t)*(cosine@a)-nu*kk*a
    if T==1:
        w0=np.cos(x)+np.cos(y)-np.cos(x+y)
    else:
        w0=3*np.cos(x)
    w0=np.sqrt(2)*fft2(w0,norm='forward')[k[0],k[1]].real
    q,wt=np.polynomial.legendre.leggauss(nq)
    times=np.r_[0,T*(1+q)/2,T]
    wt*=T/2
    probes=[(a,p-c-a,c) for p in (4,6,8) for a in range(p+1) for c in range(0,p-a+1,2) if c<p]
    assert len(probes)==47
    if T==2:times=np.unique(np.r_[times,1.,1.5,1.75])
    w=solve_ivp(forward,(0,T),w0,method='DOP853',t_eval=times,rtol=1.e-12,atol=1.e-14)
    Kstar=solve_ivp(backward,(0,T),np.eye(n).ravel(),method='DOP853',
                    t_eval=T-times[::-1],rtol=2.e-11,atol=2.e-13)
    assert w.success and Kstar.success
    W=grid(w.y[:,-1],False)
    U0=np.array([np.sin(y),np.sin(x)])
    b0=-np.array([np.sin(x)*np.cos(y),np.sin(y)*np.cos(x)])
    h0=np.array([-np.cos(x)*np.cos(y)*np.sin(y)+np.sin(x)**2*np.sin(y),
          np.sin(x)*np.sin(y)**2-np.cos(x)*np.cos(y)*np.sin(x)])
    moments=[]; matrices=[]; works=[]; weights=[]; signs={}
    for i,t in enumerate(times):
        L=Kstar.y[:,-1-i].reshape(n,n)
        d=np.exp(-nu*t)
        u=np.concatenate((d*U0,grid(w.y[:,i],False)[None]))
        b=sproj(d**2*b0)
        a=np.concatenate((grid(sproj(d*U0)@L),W[None]))
        g=grid(b@L);h=grid(sproj(d**3*h0)@L)
        r=np.sqrt(sq(u));s=np.sqrt(sq(a))
        J=-mean_dot(r*u[:2],d**2*b0)
        C=np.mean(s**3)/3
        cp=-mean_dot(s*a[:2],g)
        ag=(a[:2]*g).sum(axis=0)
        c2=np.mean(s*sq(g)+np.divide(ag**2,s,out=np.zeros_like(s),where=s>0))-mean_dot(s*a[:2],h)
        # Exact terminal derivatives from the pressure and its advective source.
        if T==2 and t in (1.,1.5,1.75):
            signs[str(t)]={}
            for p in (3,4,6,8):
                cp_p=-np.mean(s**(p-2)*ag)
                c2_p=np.mean(s**(p-2)*sq(g)+(p-2)*s**(p-4)*ag**2)-mean_dot(s**(p-2)*a[:2],h)
                signs[str(t)][str(p)]=[float(cp_p),float(c2_p)]
        X=d*d+np.dot(kk,w.y[:,i]**2)
        F=np.mean(r**4-s**4)/4+2*(149/25-269/300)*nu**2*X
        assert F>0
        moments.append([C,cp,c2,J,np.mean(r**3)/3])
        if T!=1 or i==len(times)-1:continue
        def longitudinal(coeff):
            return (unit*coeff).sum(axis=-2)
        def mono(P):
            du=[]
            for j in (0,1):
                if not P[j]:
                    du.append(np.zeros_like(x));continue
                ans=P[j]
                for l in range(3):ans=ans*a[l]**(P[l]-int(l==j))
                du.append(ans)
            return du
        # The full p4 work replaces relative p4. The span is unchanged.
        tests=sproj(np.array([mono(P) for P in probes]+[s**2*a[:2]]))@L.T
        Z=longitudinal(np.concatenate([tests,sproj(r**2*u[:2])[None]]))
        force=longitudinal(b)
        if i==0:
            s0=np.linalg.svd(Z/np.linalg.norm(Z,axis=1)[:,None],full_matrices=False)
            select=s0[1]>1.e-8*s0[1][0]
            snap=np.sum((s0[2][select]@force)**2)/np.dot(force,force)
            rank=int(select.sum())
        else:
            matrices.append(Z@Z.T);works.append(-Z@force);weights.append(F/nu)
    C,cp,c2,J,L3=np.array(moments).T
    if T==2:
        assert all(v[0]>0>v[1] for v in signs['1.5'].values())
        assert all(v[0]<0 for v in signs['1.75'].values())
        return dict(T=T,K=K,signs=signs)
    err1=abs(C[-1]-C[0]-wt@cp[1:-1])
    err2=abs(cp[-1]-cp[0]-wt@c2[1:-1])
    assert err1<2e-8 and err2<2e-6
    vals=dict(K=K,nodes=nq,T=T,snap=snap,rank=rank,J3=wt@J[1:-1],deltaC3=C[-1]-C[0],
              deltaL3=L3[-1]-L3[0],errC=err1,errCp=err2)
    weights=np.array(weights)
    for name,rho,mod in [('plain',np.ones_like(wt),np.ones_like(wt)),
                         ('weighted',weights,np.ones_like(wt)),('adapted',weights,1/weights)]:
        vals[name]={}
        total=(wt/rho)@(0.5*np.exp(-4*nu*times[1:-1]))
        # Chebyshev and Legendre span exactly the same finite polynomial spaces.
        for degree in (0,4):
            W=np.polynomial.chebyshev.chebvander(q,degree)*mod[:,None]
            G=np.einsum('ia,ib,icd,i->acbd',W,W,matrices,wt*rho,optimize=True).reshape(49*(degree+1),-1)
            m=((wt[:,None]*W).T@works).ravel()
            diag=np.sqrt(np.diag(G))
            D,V=np.linalg.eigh(G/diag[:,None]/diag)
            used=D>1e-12*D[-1]
            assert used.sum()==48*(degree+1)
            est=np.sum((V[:,used].T@(m/diag))**2/D[used])/total
            vals[name][str(degree)]=est
            assert 0<est<=1
    return vals
if __name__=='__main__':
    K,nq,T=map(int,sys.argv[1:4])
    result=audit(K,nq,T)
    out=json.dumps(result,indent=2)
    print(out)
    Path('moment_%d_%d_%d.json'%(K,nq,T)).write_text(out)
