"""Reconstruct A22 exact-formula floating values, not an interval or DNS certificate."""
from math import pi, sqrt, exp
def analytic(a, T=1., nu=1.):
    b=1+2*nu*T
    def I(p): return (1-b**(1-p))/(2*nu*(p-1))
    m=pi/2*a*a*I(4)
    m1=3*pi/4*a*I(2.5)
    m2=4*sqrt(pi/2)*a*I(3)
    fm=a*a/6*I(4)
    f0=2*a*a/(3*sqrt(pi))*I(4.5)
    f1=a*a*I(5)
    U=exp(2*m/nu)*fm
    Y=exp(m/nu+m1)*f0
    D=exp(m/nu+2*m1)*(m2*Y+f1)
    return U,Y,D,4*pi*D*D/(3*nu**2)
if __name__=="__main__":
    for a in (.2,.4,.6,.8,2.):
        U,Y,D,C=analytic(a)
        assert (U<.25)==(a<2.)
        print(a,U,Y,D,C,"gate",U<.25)
    U,Y,D,C=analytic(.6)
    assert abs(C-.09638930232576602)<1e-12
    assert abs((C/8**4)*16-C/4**4)<1e-15
    print("FLOATING_FORMULA_REPLAY_ONLY")
