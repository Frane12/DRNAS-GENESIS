"""Exact periodic initial moments, using zero Fourier modes of cosine products."""
from fractions import Fraction as F
from itertools import product

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))

def average(waves):
    return F(sum(all(sum(s*k[j] for s,k in zip(signs,waves))==0 for j in range(3))
                 for signs in product((1,-1),repeat=len(waves))),2**len(waves))

def moments(m,cut):
    modes=[((0,0,m),(-F(6,5),0,0)),((m,0,0),(0,-4,0)),
           ((0,m,0),(0,0,-4)),((m,m,0),(0,0,-4))]
    terms=[(k,u,cross(k,u)) for k,u in modes]
    enstrophy=sum(F(dot(w,w),4) for k,u,w in terms)
    pal=sum(F(dot(k,k)*dot(w,w),2) for k,u,w in terms)
    work=F(0)
    for (p,_,v),(q,u,_),(k,_,w) in product(terms,repeat=3):
        if cut is None or dot(q,q)<=cut**2:
            work+=dot(v,u)*dot(q,w)*average((p,q,k))
    return enstrophy,pal,work

if __name__=="__main__":
    z,q,w=moments(1,None)
    assert (z,q,w)==(F(409,25),F(1218,25),16)
    z,q,w=moments(3,None)
    assert (z,q,w)==(9*F(409,25),81*F(1218,25),432)
    assert all(moments(3,k)[2]==0 for k in (1,2))
    assert q/50==F(49329,625) and w>q/50
    print("Z/V, Q/V, W/V, (W-nu Q)/V =",z,q,w,w-q/50)
