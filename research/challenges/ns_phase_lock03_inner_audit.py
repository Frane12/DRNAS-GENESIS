from fractions import Fraction as Q
from itertools import product
import json
import sympy as sp

r=sp.symbols('r',positive=True)
w=1/(2+r*r)
L=sp.diff(w,r,2)+2/r*sp.diff(w,r)+r/2*sp.diff(w,r)+w/2
assert sp.simplify(-L-w*(sp.Rational(1,4)+(r*r-6)**2/(4*(r*r+2)**2)))==0
assert sp.simplify(w/8-sp.diff(sp.sqrt(w),r)**2-(r*r-2)**2/(8*(r*r+2)**3))==0
xs=[Q(i,16) for i in range(33)]
ds=[Q(i,8) for i in range(17)]
n=0
for x,d,j in product(xs,ds,ds):
    rhs=j/2+(x+x*x/2)*d
    assert rhs>=0 and rhs*rhs>=x*x*d*(j+d)
    assert (x+x*x/2<=1)==((1+x)**2<=3)
    n+=1
assert n==9537
print(json.dumps(dict(status='PASS_EXACT_ALGEBRA_ONLY',symbolic_identities=2,rational_young_fixtures=n,native_CORE='NOT_RUN',independent_continuum_review='PENDING',universal_regularity='UNKNOWN')))
