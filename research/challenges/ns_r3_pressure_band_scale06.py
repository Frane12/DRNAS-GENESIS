from fractions import Fraction as F
import json
from math import comb

# h = 1-chi on the transition [1,2], q=r/R-1.
p = [0,0,0,0,35,-84,70,-20]
def deriv(a):
    return [i*a[i] for i in range(1,len(a))]
def evalp(a,q):
    return sum((F(x)*q**i for i,x in enumerate(a)), F(0))
p1,p2,p3 = deriv(p),deriv(deriv(p)),deriv(deriv(deriv(p)))
M1,M2,M3=F(35,16),F(105,4),F(210)
Cfar=F(3,2)*M3+9*M2+24*M1+24
Cnear=8*M3+36*M2+48*M1+24
assert Cfar==F(2511,4) and Cnear==2754
assert all(evalp(a,0)==evalp(a,1)==0 for a in (p1,p2,p3))
assert evalp(p,0)==0 and evalp(p,1)==1
n=0
for k in range(1025):
    q=F(k,1024); x=1+q
    h,h1,h2,h3=[evalp(a,q) for a in (p,p1,p2,p3)]
    assert h1==140*q**3*(1-q)**3
    assert h2==420*q**2*(1-q)**2*(1-2*q)
    assert h3==840*q*(1-q)*((1-2*q)**2-q*(1-q))
    assert 0<=h<=1 and 0<=h1<=M1 and abs(h2)<=M2 and abs(h3)<=M3
    # 4*pi*r^4 times the two radial kernel coefficients.
    a=x**3*h3-6*x*x*h2+15*x*h1-15*h
    b=x*x*h2-3*x*h1+3*h
    assert abs(a)+3*abs(b)<=Cnear
    an=-15-a; bn=3-b
    assert abs(an)+3*abs(bn)<=Cnear
    n+=1
scales=0
for s in (F(1),F(2),F(3),F(5,2),F(7),F(16),F(32),F(100)):
    for rho in (F(1,8),F(1,4),F(1,2),F(1),F(2),F(4),F(8)):
        R=rho/s
        # j, O, Q, K, dx dz dt under NS scaling.
        assert s**2*s*s*s**4*s**-3*s**-3*s**-2==1
        assert (s*R)**2==rho**2 and 1/(s*R)==1/rho
        scales+=1
# Omitted cutoff derivative changes the tensor on the annulus.
q=F(1,2); x=1+q; h,h1,h2,h3=[evalp(a,q) for a in (p,p1,p2,p3)]
assert x**3*h3-6*x*x*h2+15*x*h1-15*h != -15*h
# Negative controls: fixed critical radius does not shrink in the rescaled frame;
# omitting j's level scaling destroys invariance.
assert (F(16)*(F(1)/16))**2==1
assert F(2)*2*2*2**4*F(1,2)**8!=1
print(json.dumps({'status':'PASS','transition_fixtures':n,'scaling_fixtures':scales,'negative_controls':3,'far_kernel_L1_bound':str(Cfar),'near_kernel_bound':str(Cnear),'scope':'finite arithmetic only, no PDE simulation or native decision','analytic_review':'PENDING','native_CORE':'NOT_RUN','universal_regularity':'UNKNOWN'}))
