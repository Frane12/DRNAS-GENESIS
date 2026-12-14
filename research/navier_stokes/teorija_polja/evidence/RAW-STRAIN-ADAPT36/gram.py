"""Simultaneous Bernstein controls and rational directional bounds for real Fourier pairs."""
from math import isqrt
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'RAW-STRAIN-POWER35'))
from focus import prev,F,Q,rt,up,q2

def root(x):
    r=isqrt(x)
    return r+int(r*r<x)

def sigma(a,b):
    # Upper integer singular value of the two-column matrix [a b].
    x=sum(t*t for t in a)
    y=sum(t*t for t in b)
    z=sum(s*t for s,t in zip(a,b))
    return root((x+y+root((x-y)**2+4*z*z)+1)//2)

def trbound(M):
    # tr(M^16)^(1/16) rounded up via four integer square roots.
    for _ in range(3):
        M=[[sum(x*y for x,y in zip(a,b)) for b in M] for a in M]
    v=sum(x*x for row in M for x in row)
    for _ in range(4):v=root(v)
    return v

def bound(cols,n):
    # Supremum of ||sum C_i z_i|| over arbitrary 2-vectors ||z_i||<=1.
    # An entrywise floor changes the symmetric sum by norm <= n*len(cols).
    W=0
    M=[[0]*n for _ in range(n)]
    for a,b in cols:
        w=sigma(a,b)
        if not w:continue
        W+=w
        for i in range(n):
            for j in range(i+1):
                M[i][j]+=(a[i]*a[j]+b[i]*b[j])//w
    for i in range(n):
        for j in range(i):M[j][i]=M[i][j]
    return min(W,root(W*(trbound(M)+n*len(cols))))

def sym(q,a):
    return tuple(q[i]*a[j]+q[j]*a[i] for i in range(3) for j in range(3))

def bern(pol,q):
    # Four vector controls in units of 1/(3Q), exact for a cubic.
    a,b,c,d=[p.get(q,prev.Z6) for p in pol]
    return [tuple(3*x+i*y+(i*(i-1)//2)*z+3*int(i==3)*w
                  for x,y,z,w in zip(a,b,c,d)) for i in range(4)]

def geometry(pol,g,H):
    assert len(pol)==4
    for p in pol:prev.field_check(p)
    pairs=[q for q in set().union(*pol) if q>prev.neg(q)]
    controls={q:bern(pol,q) for q in pairs}
    ge=He=gs=hs=0
    for j in range(4):
        S=[]; V=[]; total=lap=0
        for q in pairs:
            v=controls[q][j];a,b=v[:3],v[3:]
            val=sigma(a,b)
            k=q2(q)
            total+=root(k*val**2)
            lap+=2*k*val
            S.append((sym(q,a),sym(q,b)))
            V.append((tuple(2*k*x for x in a),tuple(2*k*x for x in b)))
        ge=max(ge,total); He=max(He,lap)
        gs=max(gs,bound(S,9)); hs=max(hs,bound(V,3))
    sc=3*Q
    pair=(min(g,up(F(ge,sc))),min(H,up(F(He,sc))))
    # Trace-free real symmetric 3x3 matrix: op <= sqrt(2/3)*Frob.
    # This g also guarantees Frob <= sqrt(2)*g by construction.
    joint=(min(pair[0],up(rt(F(2,3))*F(gs,sc))),min(pair[1],up(F(hs,sc))))
    return pair,joint

def directional(pol,g,H):
    pair,joint=geometry(pol,g,H)
    # For -Delta v, each strain column is multiplied by |q|^2.
    lap=[{q:tuple(q2(q)*x for x in v) for q,v in p.items()} for p in pol]
    va=prev.refbox(pol)
    gm=up(sum(q2(q)*rt(q2(q))*x/2 for q,x in va.items()))
    hm=up(sum(q2(q)**2*x for q,x in va.items()))
    m=geometry(lap,gm,hm)[1][0]
    return pair,joint,m
