"""Outward rational scalar helpers from GLOBAL SYNTHESIS48 audit.py (unchanged formulas)."""
from fractions import Fraction as F
from math import isqrt, factorial
S=10**55
NU=F(1,200); H=F(25,576); DT=H/16
def ceil(q):return -((-q.numerator)//q.denominator)
def rt(q):
    assert q>=0
    n=isqrt((q.numerator*S*S)//q.denominator)
    if n*n*q.denominator<q.numerator*S*S:n+=1
    return F(n,S)
CG=rt(F(4,3)); CP=rt(4*F(22,7)**2/135); CS=F(6,7)
def shift(r):
    z=CS*r
    return z-NU if 3*z<=4*NU else 27*z**4/(256*NU**3)
def k45(r):return min(shift(r),27*(CP*r)**4/(256*NU**3)+NU)
# exp and phi are increasing on R. For |theta|<=2, evaluate Taylor at upper rounded theta.
# exp remainder <= 2*2^45/45!, phi remainder smaller. Exact integer outward arithmetic.
TAIL=ceil(F(2*2**45,factorial(45))*S)
def exp_phi(theta):
    assert abs(theta)<=2
    x=ceil(theta*S)
    assert -2*S<=x<=2*S
    low=high=S; es=S; ps=S
    for n in range(1,45):
        u,v=sorted((low*x,high*x)); den=S*n
        low=u//den; high=-((-v)//den)
        es+=high; ps+=-((-high)//(n+1))
    return F(es+TAIL,S),F(ps+TAIL,S)
def transfer(start,theta,forcing):
    assert start>=0 and forcing>=0
    ex,ph=exp_phi(theta)
    return start*ex+forcing*ph

