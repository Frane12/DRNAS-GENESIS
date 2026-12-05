"""LOCK15: exact perturbation sign certificates; no NS time integration."""
import sympy as s
from fractions import Fraction as F
import json
x,y,z=s.symbols('x y z',real=True); X=(x,y,z); r2=x*x+y*y+z*z
w=s.exp(-r2)*s.Matrix([-y,x,0])
d=s.exp(-r2)*s.Matrix([x*(2*z*z-1),y*(2*z*z-1),2*z*(1-x*x-y*y)])
A=s.exp(-r2)*z*s.Matrix([-y,x,0])
curl=lambda v:s.Matrix([s.diff(v[2],y)-s.diff(v[1],z),s.diff(v[0],z)-s.diff(v[2],x),s.diff(v[1],x)-s.diff(v[0],y)])
div=lambda v:s.trace(v.jacobian(X))
assert all(s.simplify(t)==0 for t in curl(A)-d)
assert s.simplify(div(w))==s.simplify(div(d))==0
assert s.simplify(w.dot(d))==0
assert s.simplify(div(w.jacobian(X)*d+d.jacobian(X)*w))==0
assert s.simplify(d.dot(s.Matrix(X))-s.exp(-r2)*(3*z*z-r2))==0
# Exact Gaussian norm integrals; remove exp(-2 r^2) before moments.
def gaussian(poly):
    p=s.Poly(s.expand(poly),*X)
    return s.simplify(sum(v*s.prod(s.factorial2(k-1)/s.Integer(4)**(k//2) for k in ks) for ks,v in p.terms() if all(k%2==0 for k in ks))*(s.pi/2)**s.Rational(3,2))
norms={}
for name,v in [('w',w),('d',d)]:
    grad=v.jacobian(X)
    lap=s.Matrix([sum(s.diff(q,j,2) for j in X) for q in v])
    norms[name]=[s.simplify(gaussian(s.expand(s.exp(2*r2)*q))) for q in [v.dot(v),sum(t*t for t in grad),lap.dot(lap)]]
base=s.sqrt(2)*s.pi**s.Rational(3,2)
assert norms['w']==[base/8,5*base/8,35*base/8]
assert norms['d']==[7*base/32,63*base/32,693*base/32]
# sqrt(2)<10/7, pi<22/7 and sqrt(pi)<9/5 imply base< (10/7)(22/7)(9/5).
upper=F(10,7)*F(22,7)*F(9,5)
assert F(35,8)*upper<36 and F(5,8)*upper<9
assert F(7,32)*upper<4 and F(63,32)*upper<16 and F(693,32)*upper<196
# Angular integral for dP(w)[d]; A=r f^2, B=J/r^4.
r,c,a,b=s.symbols('r c a b',real=True)
expr=(3*c*c-1)*(a*(1-c*c)+b*(3*c*c-1))+2*b*(2*r*r-3)*c*c*(1-c*c)
assert s.simplify(s.integrate(s.expand(expr)*s.sqrt(1-c*c),(c,-1,1))-s.pi*(-3*a+(4*r*r-1)*b)/16)==0
rp=s.symbols('rp',positive=True)
f=s.exp(-rp*rp)
assert s.simplify(s.diff(rp*f*f,rp)+(4*rp*rp-1)*f*f)==0
# Integration by parts with J'=r^4 f^2 gives dP(w)[d] = pi^2/4 int r^5 f^4 dr.
assert s.integrate(rp**5*f**4,(rp,0,s.oo))==s.Rational(1,64)
# Exact rational lower bound for the LOCK14 Gaussian brake:
# R=int_0^1 t^4/(3+2t^2)^3 dt >=1/625, pi>3.
assert s.integrate(rp**4/125,(rp,0,1))==s.Rational(1,625)
brake_lower=F(45,26*625)
# Algebra in the pressure-recharge Lipschitz estimate.
N,mu=s.symbols('N mu', nonnegative=True)
L1=(8*N*N+6*mu*N)*N*N+2*N*(N*N+mu*N)*2*N
L2=(6*N*N+4*mu*N)*N*N+2*N*(N*N+mu*N)*4*N
assert s.expand(L1+L2)==26*N**4+22*mu*N**3
rows=[]
for mu in [F(1,100),F(1,10),F(1),F(10),F(100)]:
    eps=F(1,10**9)/(1+mu)
    # ||w||_*<=6, ||d||_*<=14, ||w+eps*d||_*<=7; ||w||inf<=1, ||d||inf<=4.
    assert 6+14*eps<=7 and 1+4*eps<=2
    P_lower=eps*F(9,256)-24*eps**2-64*eps**3
    Pprime_upper=-brake_lower+14*eps*(26*7**4+22*mu*7**3)
    assert P_lower>0 and Pprime_upper<0
    rows.append({'viscosity':str(mu),'epsilon':str(eps),'P_lower':str(P_lower),'Pprime_upper':str(Pprime_upper)})
print(json.dumps({'gaussian_squared_norms':{k:[str(q) for q in v] for k,v in norms.items()},'first_variation':'pi^2/256','brake_lower_rational':str(brake_lower),'certified_initial_sign_pairs':rows,'scope':'exact symbolic initial-state integrals and rational sufficient bounds, not a time trajectory','native_CORE':'NOT_RUN','universal_regularity':'UNKNOWN'},indent=2))
