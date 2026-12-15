"""STRESS-ANGULAR03: angular Minkowski cap; Gaussian full-space RHS, not DNS."""
import json, math, sys
from fractions import Fraction as F
from random import Random
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.hermite import hermgauss

def rational():
    rng=Random(26121503); count=0
    for _ in range(3000):
        a=[F(rng.randrange(-9,10),rng.randrange(1,8)) for i in range(3)]
        b=[F(rng.randrange(-9,10),rng.randrange(1,8)) for i in range(3)]
        aa=sum(x*x for x in a); bb=sum(x*x for x in b); ab=sum(x*y for x,y in zip(a,b))
        s=[[a[i]*b[j]+b[i]*a[j] for j in range(3)] for i in range(3)]
        dev=sum((s[i][j]-(2*ab/3 if i==j else 0))**2 for i in range(3) for j in range(3))
        assert dev==2*aa*bb+F(2,3)*ab**2; count+=1
        assert dev/5<=F(8,15)*aa*bb; count+=1
        q=sum((a[i]*a[j]-(aa/3 if i==j else 0))**2 for i in range(3) for j in range(3))
        assert q/5==F(2,15)*aa**2; count+=1
    return count

def cross(w):
    x,y,z=w; return np.array([[0,-z,y],[z,0,-x],[-y,x,0]],float)
def stress(A,c,k):
    k=np.atleast_2d(k); shape=np.eye(3)/2-k[:,:,None]*k[:,None,:]/4
    return np.pi**1.5*np.exp(-np.sum(k*k,axis=1)/4-1j*(k@c))[:,None,None]*(A@shape@A.T)
def gram(A,c,B,d):
    h=(d-c)/2
    return float(np.pi**1.5*np.exp(-np.dot(h,h))*(np.trace(A.T@B)/2-(A@h)@(B@h)))
def proj(S,n):
    y=np.einsum('nij,nj->ni',S,n);return y-n*np.sum(y*n,axis=1)[:,None]
def rms(f,w):return float(np.sqrt(np.dot(w,np.sum(abs(f)**2,axis=1))))
def quad(A,c,k):
    x,w=hermgauss(28); X=np.stack(np.meshgrid(x,x,x,indexing='ij'),axis=-1).reshape(-1,3)
    W=np.prod(np.stack(np.meshgrid(w,w,w,indexing='ij'),axis=-1),axis=-1).ravel()
    v=X@A.T;return np.einsum('n,ni,nj->ij',W*np.exp(-1j*((X+c)@k)),v,v)
def main():
    mu,w=leggauss(24);phi=np.arange(64)*2*np.pi/64
    n=np.stack(np.broadcast_arrays(np.sqrt(1-mu[:,None]**2)*np.cos(phi),np.sqrt(1-mu[:,None]**2)*np.sin(phi),mu[:,None]),axis=-1).reshape(-1,3)
    w=np.repeat(w/128,64); assert abs(sum(w)-1)<1e-13
    states=[(cross([0,0,1]),np.zeros(3)),(cross([1,.3,0]),np.array([.8,-.4,.2])),(cross([0,0,-.8]),np.array([.1,0,0])),(cross([0,0,1.001]),np.zeros(3))]
    radii=[.015625,.0625,.25,.5,1.,2.]; rows=[]; err=0.; vio=0.;pairs=[]; gram_defect=0.; memory=[]
    for i,(A,c) in enumerate(states):
        T=gram(A,c,A,c); R=stress(A,c,[[0,0,0]])[0].real
        oldcap=np.sqrt((4*T*T-2*np.sum(R*R))/15);cap=np.sqrt(2/15)*T
        for k in [np.array([.2,.3,-.4]),np.array([.05,-.02,.08])]:
            err=max(err,float(np.max(abs(quad(A,c,k)-stress(A,c,[k])[0]))/max(1,T)))
        for r in radii:
            act=rms(proj(stress(A,c,r*n),n),w)
            vio=max(vio,act-cap);assert act<=cap+1e-10*T
            rows.append(dict(field=i,r=r,rms=act,cap=float(cap),oldcap=float(oldcap),ratio=act/cap))
    for i in range(len(states)):
        for j in range(i+1,len(states)):
            A,c=states[i];B,d=states[j];T=gram(A,c,A,c);U=gram(B,d,B,d);G=gram(A,c,B,d)
            h=(d-c)/2; x,hw=hermgauss(12); X=np.stack(np.meshgrid(x,x,x,indexing='ij'),axis=-1).reshape(-1,3)
            W=np.prod(np.stack(np.meshgrid(hw,hw,hw,indexing='ij'),axis=-1),axis=-1).ravel()
            Gq=float(np.exp(-h@h)*np.dot(W,np.sum(((X+h)@A.T)*((X-h)@B.T),axis=1)))
            gram_defect=max(gram_defect,abs(G-Gq)/max(1,abs(G)))
            en=max(0,T+U-2*G);an=max(0,(T+U+2*G)/4)
            cap=np.sqrt(8/15*en*an);simple=np.sqrt(2/15)*(np.sqrt(T)+np.sqrt(U))*np.sqrt(en)
            assert cap<=simple+1e-12*max(1,simple)
            for r in radii:
                act=rms(proj(stress(A,c,r*n)-stress(B,d,r*n),n),w)
                vio=max(vio,act-cap);assert act<=cap+1e-10*max(1,simple)
                pairs.append(dict(i=i,j=j,r=r,rms=act,cap=float(cap),simple=float(simple),ratio=act/cap if cap else 0.))
    for nu in [.003,.08]:
        for r in radii:
            z=nu*r*r; f=0; cap=0.
            for i,j in [(0,1),(1,2),(2,3)]:
                A,c=states[i]; B,d=states[j]
                h=np.exp(-z*(2-i))*(-np.expm1(-z))/z
                f=f+h*(stress(A,c,r*n)-stress(B,d,r*n))
                cap+=h*next(q['cap'] for q in pairs if q['i']==i and q['j']==j and q['r']==r)
            act=rms(proj(f,n),w); vio=max(vio,act-cap); assert act<=cap+1e-10*max(1,cap)
            memory.append(dict(nu=nu,r=r,rms=act,cap=float(cap),ratio=act/cap))
    assert err<2e-12 and gram_defect<2e-12
    C0=2/(np.pi*np.sqrt(5)); C1=C0*np.sqrt(2)/3; C2=C0*np.sqrt(2/15)
    coeff=(10/9)*(4/9)**(.8)*C2**(-.8)
    out=dict(exact_checks=rational(),full_space_fields=len(states),single_diagnostics=len(rows),pair_diagnostics=len(pairs),max_relative_quadrature_defect=err,max_gram_defect=gram_defect,synthetic_memory_diagnostics=len(memory),max_violation=max(0,vio),max_single_ratio=max(r['ratio'] for r in rows),max_pair_ratio=max(r['ratio'] for r in pairs),constants=dict(old=float(C0),cov=float(C1),angular=float(C2),pointwise_c=float(coeff)),rows=rows,pairs=pairs,memory=memory,scope='instantaneous analytic R3 swirl fields; no DNS or certified EXIT',global_R3='OPEN')
    Path(sys.argv[1] if len(sys.argv)>1 else 'result.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({k:v for k,v in out.items() if k not in ('rows','pairs','memory')}))
if __name__=='__main__':main()
