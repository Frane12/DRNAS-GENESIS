"""Exact rational Fourier audit for high relative temporal difference growth."""
from fractions import Fraction as Q
from itertools import product

Z=(Q(0),Q(0))
def cadd(x,y): return (x[0]+y[0],x[1]+y[1])
def scale(x,a): return (a*x[0],a*x[1])
def cmul(x,y): return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def dpc(a,k): 
    z=Z
    for x,y in zip(a,k): z=cadd(z,scale(x,y))
    return z
def bil(A,B):
    C={}
    for (p,a),(q,b) in product(A.items(),B.items()):
        k=tuple(x+y for x,y in zip(p,q))
        l=sum(x*x for x in k)
        if not l: continue
        w=dpc(a,q)
        v=tuple(cmul(cmul(w,z),(Q(0),Q(-1))) for z in b)
        z=dpc(v,k)
        v=tuple(cadd(x,scale(z,-Q(ki,l))) for x,ki in zip(v,k))
        C[k]=tuple(cadd(x,y) for x,y in zip(C.get(k,(Z,)*3),v))
    return C
def ip(A,B,min_l=0,power=0):
    out=Q(0)
    for k,a in A.items():
        l=sum(x*x for x in k)
        if k not in B or l<min_l: continue
        out+=l**power*sum(x[0]*y[0]+x[1]*y[1] for x,y in zip(a,B[k]))
    return out

u={}
for k,a,phase in [
    ((1,0,0),(0,1,1),(Q(1),Q(0))),
    ((0,1,0),(1,0,1),(Q(1),Q(0))),
    ((1,1,0),(1,-1,1),(Q(0),Q(1))),
    ((1,0,1),(1,1,-1),(Q(1),Q(0)))]:
    u[k]=tuple(scale(phase,ai) for ai in a)
    assert dpc(u[k],k)==Z
    u[tuple(-x for x in k)]=tuple((x,-y) for x,y in u[k])
N=bil(u,u)
P,Qb=bil(u,N),bil(N,u)
rows=[ip(N,P)+ip(N,Qb), ip(N,P,6)+ip(N,Qb,6),
      ip(N,P,6,1)+ip(N,Qb,6,1)]
assert rows==[Q(356,15),Q(344,45),Q(688,15)],rows
print("exact full, high L2, high H1:",*[str(x) for x in rows])
