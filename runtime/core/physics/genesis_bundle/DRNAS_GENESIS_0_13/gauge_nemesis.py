"""Independent rational point attack; evaluates directional derivatives directly."""
from fractions import Fraction as R
from math import prod
from random import Random
from time import monotonic
from gauge_domain import parse,encode,encode_matrix
from invariant_domain import poly
from nhc import digest

def attack(t,c=None,limit=32,seconds=1):
    deadline=monotonic()+max(0,seconds)
    n,L,g,_,_=parse(t)
    if c is not None:
        L=poly(c['lagrangian'],3*n,4)
        from gauge_domain import matrix
        if n==2:g=matrix(c['generator'])
    if L is None or (n==2 and g is None):return None,0
    rng=Random(1834);N=3*n
    pts=[[R(1)]*N]+[[R(rng.randint(-3,3),rng.randint(1,3)) for _ in range(N)] for _ in range(max(0,limit-1))]
    tested=0
    for k,z in enumerate(pts[:limit],1):
        if monotonic()>=deadline:break
        tested=k
        grad=[sum((v*e[i]*prod(x**(p-int(j==i)) for j,(x,p) in enumerate(zip(z,e))) for e,v in L.items() if e[i]),R(0)) for i in range(N)]
        if n==2:d=[sum(grad[2*h+i]*g[i][j]*z[2*h+j] for h in range(3) for i in range(2) for j in range(2))]
        else:
            u,v,A,B,ut,vt,At,Bt,ux,vx,Ax,Bx=z
            d=[-v*grad[0]+u*grad[1]-vt*grad[4]+ut*grad[5]-vx*grad[8]+ux*grad[9],grad[2]-v*grad[4]+u*grad[5],grad[3]-v*grad[8]+u*grad[9],grad[6],grad[7]+grad[10],grad[11]]
        for i,a in enumerate(d):
            if a:return {'task_sha256':digest(t),'status':'VARIATIONAL_SYMMETRY_REFUTED','lagrangian':encode(L),'generator':encode_matrix(g),'witness':{'component':i,'point':list(map(str,z)),'value':str(a)}},k
    return None,tested
