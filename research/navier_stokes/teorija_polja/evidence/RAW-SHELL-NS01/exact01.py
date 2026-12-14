"""Finite rational checks of the shell inequality, separate from the PDE proof."""
from fractions import Fraction as F
import json
from random import Random

def test():
    rng=Random(661415)
    checks=0
    for j in range(3000):
        k=F(rng.randrange(1,13))
        nu=F(rng.randrange(1,13),rng.randrange(1,60))
        C=nu**2/(16*k)
        x=[F(0)]
        p=[F(0)]
        e=[C]
        h=[F(0)]
        for i in range(j%10):
            z=F(rng.randrange(5,130),16)
            x.append(k*k*z)
            h.append(min(F(1),max(F(0),(z-1)/3)))
            e.append(F(rng.randrange(1,50),rng.randrange(1,50)))
            p.append(F(rng.randrange(-50,51),rng.randrange(1,8)))
        M=sum(e)
        def mean(v):return sum(u*w for u,w in zip(e,v))/M
        r=mean(h)
        m=C/M
        vh=mean([(u-r)**2 for u in h])
        def cov(v):return mean([(u-r)*b for u,b in zip(h,v)])
        assert cov(x)>=k*k*(3*vh+m*r)
        checks+=1
        qdot=2*(cov(p)-nu*cov(x))
        assert qdot==2*mean([(a-r)*(b-nu*d) for a,b,d in zip(h,p,x)])
        checks+=1
        for c in (F(0),mean(p),F(-2),F(2)):
            d2=mean([max(F(0),((a>r)-(a<r))*(b-c))**2 for a,b in zip(h,p)])
            assert max(F(0),cov(p))**2<=vh*d2
            assert qdot+2*nu*k*k*m*r<=d2/(6*nu*k*k)
            checks+=2
    # For eta=1/4, dyadic smooth budget 1/32 yields sharp 1/16.
    eta=F(1,4)
    L=eta*F(1,16)/(1-2*eta)
    assert 2*L==F(1,16) and F(31,5)<9
    return dict(rational_checks=checks+1,failures=0,scope='synthetic scalar controls only')
if __name__=='__main__':
    print(json.dumps(test()))
