"""Directed rational bounds on two periodic means, uniform for 0 <= t <= .45.

Only integer and Fraction arithmetic is used in the proof. Printed floats
are for readability. No assertion about a nonperiodic or sampled field.
"""
from fractions import Fraction as F
from math import factorial, isqrt

N = 64
D = 10**8


def require(cond):
    if not cond:
        raise ArithmeticError('certificate failed')


def alternating(x, degree, sine):
    if sine:
        return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(degree+1))
    return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(degree+1))


def floor(x):
    return x.numerator//x.denominator


def ceil(x):
    return -floor(-x)


def sin_squared_enclosures():
    # Machin's identity. Odd last index gives a lower partial sum.
    p, q = F(1,5), F(1,239)
    lo = 16*alternating(p,9,False)-4*alternating(q,4,False)
    hi = 16*alternating(p,8,False)-4*alternating(q,5,False)
    lo, hi = F(floor(lo*D),D), F(ceil(hi*D),D)
    bounds = [(0,0)]
    for j in range(1,N):
        # Both endpoints lie in the monotonicity interval of sin.
        require(hi*j < lo*N)
        l = alternating(lo*j/(2*N),7,True)
        h = alternating(hi*j/(2*N),8,True)
        require(0 < l <= h <= 1)
        bounds.append((floor(l*l*D),ceil(h*h*D)))
    return bounds+[(D,D)]


def check():
    # Z >= exp(-.198) > .82. f2(Z) is increasing on this range.
    require(sum((-F(198,1000))**j/factorial(j) for j in range(6))>F(82,100))
    for z in (F(82,100), F(1)):
        fourth = F(35,1000)**4*(1+z)**5/z
        require(fourth < F(84,1000)**4)
        require(fourth > (F(159,1000)-F(45,1000)*(1+z))**4)
    require(F(35,1000)**4*32/F(82,100)<F(88,1000)**4)  # bar < .178
    bounds = sin_squared_enclosures()
    lower = upper = 0
    for (x0,_),(_,x1) in zip(bounds,bounds[1:]):
        for (y0,_),(_,y1) in zip(bounds,bounds[1:]):
            # Entries x,y enclose D*sin^2(angle). g0=sqrt(x+y)/2 in unscaled units.
            g_lo = F(isqrt((x0+y0)*D), 2*D)
            g_hi = F(isqrt((x1+y1)*D)+1, 2*D)
            turn_lo = 1-F(2*x1*y1, D*(x1+y1))
            require(turn_lo >= 0)
            a = F(82,100)*g_lo+F(3,100)
            h = max(F(0), (a-F(204,1000))/(a+F(204,1000)))
            log_lo = 2*(h+h**3/3)
            lower += floor(D*turn_lo*log_lo/g_hi)
            upper += ceil(D*max(F(0), g_hi-F(159,1000)))
    lower = F(lower,N*N*D)
    upper = F(upper,N*N*D)
    require(lower>F(75,100) and upper<F(327,1000))
    require(F(306,189)*upper < F(3,4)*lower)
    require(2*F(19,189) < F(3,4)*lower)
    print('D_a,F/(nu Z) >=',lower,float(lower))
    print('S_F/Z <=',upper,float(upper))
    print('direct/(nu Z) <=',float(F(306,189)*upper-F(3,4)*lower))
    print('mean(K)/(nu Z) <=',float(2*F(19,189)-F(3,4)*lower))


if __name__ == '__main__':
    check()
