"""Rational regression for clipped sliding action and weighted energy tube; not a PDE certificate."""
from fractions import Fraction as F
from random import Random
import json

def run():
    rng=Random(42121); n=2000
    for _ in range(n):
        # Insert a zero at every opposite-sign adjacency; use a fixed rational discount per node.
        z=[F(rng.randint(-9,9),rng.randint(1,7)) for j in range(10)]
        a=[z[0]]
        for v in z[1:]:
            if a[-1]*v<0:a.append(F(0))
            a.append(v)
        q=F(rng.randint(1,9),10); m=rng.randint(1,8)
        allwin=F(0); exc=F(0)
        for j in range(len(a)):
            for i in range(max(0,j-m),j):
                d=q**(j-i);allwin=max(allwin,max(a[j],0)-d*max(a[i],0))
                if a[i]>=0 and a[j]>=0 and all(x>0 for x in a[i+1:j]):
                    exc=max(exc,a[j]-d*a[i])
        assert allwin==exc
        # scalar endpoint tube; arbitrary signs, and positive donor lower bound.
        x,y=[F(rng.randint(-40,40),10) for j in range(2)]
        ex,ey=[F(rng.randint(0,20),10) for j in range(2)]
        xx=x+ex*F(rng.randint(-10,10),10); yy=y+ey*F(rng.randint(-10,10),10)
        assert max(0,max(yy,0)-q*max(xx,0))<=max(0,max(y+ey,0)-q*max(x-ex,0))
        # Weighted quadratic difference bound by Cauchy, squared with exact rationals.
        rho=F(1,16);w=[F(rng.randint(0,10),10) for j in range(5)];v=[F(rng.randint(-10,10),5) for j in w];e=[F(rng.randint(-10,10),5) for j in w]
        # U=w, W=U*arbitrary in [0,1], V=W-rho U
        V=[u*(F(rng.randint(0,10),10)-rho) for u in w]
        p=sum(c*x*x for c,x in zip(w,v));r=sum(c*x*x for c,x in zip(w,e));cross=sum(c*x*y for c,x,y in zip(V,v,e));quad=sum(c*x*x for c,x in zip(V,e))
        assert cross**2<=(1-rho)**2*p*r and abs(quad)<=(1-rho)*r
        assert sum(c*(x+y)**2 for c,x,y in zip(V,v,e))/2-sum(c*x*x for c,x in zip(V,v))/2==cross+quad/2
        # affine nonlinear residual polynomial integration (one scalar component).
        a,b,c=[F(rng.randint(-30,30),7) for j in range(3)]
        f=[a,b-a+c,-c]; exact=sum(x*y/F(i+j+1) for i,x in enumerate(f) for j,y in enumerate(f))
        assert exact==(a*a+a*b+b*b)/3+(a+b)*c/6+c*c/30 and exact>=0
    # No positive excursion, but unclipped action incorrectly becomes positive.
    assert F(-1)-F(1,2)*F(-4)>0
    return {'clipped_action':n,'tube_endpoints':n,'weighted_quadratic':n,'affine_residual_gram':n,'unclipped_negative_control':1,'scope':'ALGEBRA_ONLY','global_R3':'OPEN'}
if __name__=='__main__':print(json.dumps(run(),indent=2))
