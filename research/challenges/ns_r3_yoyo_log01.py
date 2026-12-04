"""Arithmetic replay for the conditional logarithmic direction criterion.
Not a continuum proof checker or a trajectory simulation.
"""
from fractions import Fraction as F
from itertools import product
import hashlib
import json
from pathlib import Path
import sympy as s

# HLS L2 -> Lp, interpolation ||m||_(2p')^2 <= C Y^(1-theta) D^theta.
for alpha, p, theta in [(F(1,2),F(3),F(1,2)),(F(1,4),F(12,5),F(5,8))]:
    pp=p/(p-1)
    assert 1/p==F(1,2)-alpha/3
    assert theta==3*(F(1,2)-1/(2*pp))
    assert F(3,2)-theta+(theta-F(1,2))==1
    assert theta-(theta-F(1,2))==F(1,2)
# r^(1/4) sqrt(log(eR/r)) <= sqrt(2) ell^(1/4) sqrt(log(eR/ell)).
# With z=log(ell/r)>=0, L>=1, use 2 exp(z/2)>=2+z>=1+z/L.
log_fixtures=0
for z,L in product([F(j,4) for j in range(65)],range(1,9)):
    assert 2+z>=1+z/L
    log_fixtures+=1
# Young absorption: a sqrt(Y) sqrt(x*L) <= nu*x/4 + a^2*Y*L/nu.
# Test rational square roots and the second term with b=16*a^2*Y/nu^2.
young_fixtures=0
for a,y,v,l,nu in product((F(1,2),F(1),F(2)),(F(1,2),F(1),F(3)),(F(1,4),F(1),F(4)),(F(1),F(2)),(F(1,2),F(1),F(2))):
    Y=y*y; x=v*v; L=l*l
    assert a*y*v*l <= nu*x/4 + a*a*Y*L/nu
    sqrt_b=4*a*y/nu
    assert a*y*x/sqrt_b==nu*x/4
    young_fixtures+=1
# Exact rotating Schwartz reference and pair with nonparallel vorticity.
x,y,z=s.symbols('x y z'); X=s.Matrix([x,y,z]);
P=-s.Matrix([x*(1-z*z)-2*y,y*(1-z*z)+2*x,z*(x*x+y*y-2)])
J=P.jacobian(X)-P*X.T
assert s.expand(s.trace(J))==0
W=s.Matrix([J[2,1]-J[1,2],J[0,2]-J[2,0],J[1,0]-J[0,1]])
w0=W.subs(dict.fromkeys((x,y,z),0)); w1=W.subs({x:s.Rational(1,2),y:0,z:s.Rational(1,2)})
assert w0==s.Matrix([0,0,-4]); assert w1==s.Matrix([-s.Rational(1,2),s.Rational(13,8),-s.Rational(7,2)])
sin2=s.factor(w0.cross(w1).dot(w0.cross(w1))/(w0.dot(w0)*w1.dot(w1)))
assert sin2==s.Rational(185,969)
# Fixed energy u_b=b^(3/2)w(bx), b=l^2; same angles, distances d/b.
scale_fixtures=0
for ell in map(F,(1,2,4,8,16,32,64,128)):
    b=ell**2; amp=ell**3
    assert amp**2*b**-3==1 and amp*b==ell**5
    assert F(1,2)/b**2==F(1,2)*ell**-4
    scale_fixtures+=1
# Normalized energy-clock comparison dL/ds=L^p: p=1 has exp growth,
# p>1 allows blowup at finite s. Check exact p=2,3,4 rational parametrizations
# s=1-h^(p-1), L=1/h, dL/ds=L^p/(p-1).
osgood_fixtures=0
for p,n in product((2,3,4),range(1,33)):
    h=F(1,n); clock=1-h**(p-1); L=1/h
    assert 0<=clock<1
    assert (-1/h**2)/(-(p-1)*h**(p-2))==L**p/(p-1)
    osgood_fixtures+=1
print(json.dumps(dict(arithmetic='PASS',log_envelope_fixtures=log_fixtures,young_fixtures=young_fixtures,scale_fixtures=scale_fixtures,osgood_fixtures=osgood_fixtures,sin2=str(sin2),scope='CONDITIONAL_PDE_AND_INITIAL_FIELD',analytic_review='PENDING',trajectory='NOT_COMPUTED',native_new_decision='NOT_RUN',universal_regularity='UNKNOWN',source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),sort_keys=True))
