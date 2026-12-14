"""Exact scalar Young/shifted Laplacian regression, not PDE certification."""
from fractions import Fraction as F
from random import Random
from math import isqrt

def residual_cap(r0,r1,A,R,L,eta):
    assert min(r0,r1,A,R,L,eta)>=0
    base=r1*R
    if r0==0 or eta==0:
        return base,F(0)
    gap=base-L*r0*A
    t=max(F(0),min(F(1),2*eta*gap/(r0*r0)))
    value=(1-t)*base+t*L*r0*A+t*t*r0*r0/(4*eta)
    assert 0<=value<=base
    return value,t

def check():
    rng=Random(571214); N=6000; active=0; improvements=0
    for _ in range(N):
        n=rng.randrange(1,9)
        q=[rng.randrange(1,15)**2 for _ in range(n)]
        e=[F(rng.randrange(-40,41),rng.randrange(1,41)) for _ in q]
        f=[F(rng.randrange(-40,41),rng.randrange(1,41)) for _ in q]
        A=sum(map(abs,e));R=sum(isqrt(k)*abs(v) for k,v in zip(q,e))
        r0=sum(map(abs,f));r1=sum(isqrt(k)*abs(v) for k,v in zip(q,f))
        L=F(rng.randrange(0,200),rng.randrange(1,8));eta=F(rng.randrange(0,41),rng.randrange(1,200))
        bound,t=residual_cap(r0,r1,A,R,L,eta)
        exact=sum(k*v*w-eta*(k-L)**2*v*v for k,v,w in zip(q,e,f))
        assert exact<=bound<=r1*R,(exact,bound)
        if t:active+=1
        if bound<r1*R:improvements+=1
    assert residual_cap(F(1),F(2),F(1),F(1),F(1),F(1,2))==(F(3,2),F(1))
    assert residual_cap(F(1),F(2),F(1),F(1),F(1),F(1,8))==(F(15,8),F(1,4))
    assert residual_cap(F(0),F(0),F(0),F(0),F(0),F(0))==(F(0),F(0))
    print(dict(cases=N,inequality_checks=2*N,active=active,strict_improvements=improvements,failures=0,scope='abstract rational spectral vectors, not NS simulations'))
if __name__=='__main__':check()
