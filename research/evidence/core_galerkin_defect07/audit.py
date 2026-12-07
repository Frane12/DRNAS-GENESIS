"""Exact rational finite Fourier Galerkin audit; no PDE trajectory or native SAT.
Real sine-polynomial velocity u has Fourier coefficient i*a(k), a(-k)=-a(k).
All fields below use exact Fraction coefficients (no sampled quadrature).
"""
from fractions import Fraction as F
from itertools import product
import random,json
from pathlib import Path

zero=(F(0),)*3

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(s,a):return tuple(s*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def neg(k):return tuple(-x for x in k)
def proj(k,a):return add(a,mul(-F(dot(k,a),dot(k,k)),k)) if k!=(0,0,0) else a

def accum(out,k,v):out[k]=add(out.get(k,zero),v)
def curl(a):return {k:mul(-1,cross(k,v)) for k,v in a.items()}
def lap(a):return {k:mul(-dot(k,k),v) for k,v in a.items()}
def sym(a):return {k:tuple(tuple(-F(1,2)*(v[i]*k[j]+v[j]*k[i]) for j in range(3)) for i in range(3)) for k,v in a.items()}
def matvec(A,b):return tuple(dot(row,b) for row in A)
def apply(M,w):
    out={}
    for k,A in M.items():
        for l,v in w.items():accum(out,add(k,l),matvec(A,v))
    return out

def inner(a,b):return sum(dot(v,b.get(neg(k),zero)) for k,v in a.items())
def conv_adv(a):
    n={}; tr={}
    for k,u in a.items():
        for l,v in a.items():
            m=add(k,l)
            accum(n,m,mul(-dot(u,l),v))
            tr[m]=tr.get(m,0)+dot(u,l)*dot(v,k)
    return n,tr

def audit(a,K,nu):
    assert all(dot(k,v)==0 and a[neg(k)]==mul(-1,v) and max(map(abs,k))<=K for k,v in a.items())
    w=curl(a); S=sym(a); Sw=apply(S,w); n,tr=conv_adv(a)
    ph={k:-F(dot(k,v),dot(k,k)) for k,v in n.items() if k!=(0,0,0)}
    assert all(ph[k]==F(tr[k],dot(k,k)) for k in ph) and tr.get((0,0,0),0)==0
    H={k:tuple(tuple(-k[i]*k[j]*p for j in range(3)) for i in range(3)) for k,p in ph.items()}
    low=lambda k:max(map(abs,k))<=K
    rhs={k:add(mul(-1,proj(k,n.get(k,zero))),mul(-nu*dot(k,k),a.get(k,zero))) for k in set(a)|set(n) if low(k)}
    R={k:proj(k,v) for k,v in n.items() if not low(k)}
    wt=curl(rhs);St=sym(rhs)
    Pdot=2*inner(wt,Sw)+inner(w,apply(St,w))
    continuum=inner(Sw,Sw)-inner(w,apply(H,w))+nu*(2*inner(lap(w),Sw)+inner(w,apply(sym(lap(a)),w)))
    correction=2*inner(curl(R),Sw)+inner(w,apply(sym(R),w))
    assert Pdot==continuum+correction
    assert inner(lap(w),curl(R))==0 # Qdot is unaffected directly by the omitted modes
    return {'K':K,'nu':str(nu),'modes':len(a),'Pdot':str(Pdot),'continuum_terms':str(continuum),'projection_correction':str(correction),'identity':'PASS'}

def fixture(seed,K):
    r=random.Random(seed)
    modes=[k for k in product(range(-K,K+1),repeat=3) if k> (0,0,0)]
    a={}
    for k in r.sample(modes,6):
        v=cross(k,tuple(r.randint(-3,3) for _ in range(3)))
        if v==zero:continue
        a[k]=v;a[neg(k)]=mul(-1,v)
    return a

if __name__=='__main__':
    rows=[audit(fixture(seed,K),K,F(1,32)) for K in (1,2,3) for seed in range(6)]
    summary={'scope':'exact instantaneous finite Fourier Galerkin identities, synthetic T3 sine fields; not PDE evolution or native CORE','checks':len(rows),'nonzero_projection_defects':sum(F(r['projection_correction'])!=0 for r in rows),'positive':sum(F(r['projection_correction'])>0 for r in rows),'negative':sum(F(r['projection_correction'])<0 for r in rows),'rows':rows}
    print(json.dumps(summary,indent=2))
