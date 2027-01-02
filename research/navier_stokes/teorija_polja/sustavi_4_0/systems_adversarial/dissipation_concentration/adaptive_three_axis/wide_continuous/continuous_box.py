"""Exact continuous-frequency R^3 test (no periodic grid, no point quadrature).
Unitary Fourier convention. vhat=i*eps*(k cross a)*1_cube.
Compute convolution of polynomial coefficients on each rectangular overlap.
Projector contraction safely bounds full Leray residual, not truncation.
"""
import sympy as s
import itertools,json,math
from fractions import Fraction as F
from method_limits import exp_interval
k=s.symbols('x y z');p=s.symbols('p q r');q=[x-y for x,y in zip(k,p)];a=s.Matrix([1,2,3]);P=s.Matrix(p);Q=s.Matrix(q)
u=P.cross(a);omega=-Q.cross(Q.cross(a));N=u.cross(omega)
polys=[s.Poly(c,*p) for c in N]
def integrate_box(poly,lo,hi):
 result=0
 for ex,coef in poly.terms():
  result+=coef*math.prod((b**(j+1)-a**(j+1))/(j+1) for a,b,j in zip(lo,hi,ex))
 return s.Poly(s.expand(result),*k)
def integral_poly(poly,lo,hi):
 return sum(coef*math.prod((s.Integer(b)**(j+1)-s.Integer(a)**(j+1))/(j+1) for a,b,j in zip(lo,hi,ex)) for ex,coef in poly.terms())
lam=8;eps=F(1,1000);nu=F(1,10000);h=F(1,1000);r2=sum(x*x for x in k);weight=lam**6+r2**3
norm2=0;cells=[];power=0
V=s.Matrix(k).cross(a)
assert s.expand(s.Matrix(k).dot(V))==0
for sign in itertools.product([-1,1],repeat=3):
 lo=[x-1 if z>0 else -1 for x,z in zip(k,sign)];hi=[1 if z>0 else x+1 for x,z in zip(k,sign)]
 vals=[integrate_box(poly,lo,hi).as_expr() for poly in polys]
 l=[0 if z>0 else -2 for z in sign];b=[2 if z>0 else 0 for z in sign]
 v=integral_poly(s.Poly(s.expand(weight*sum(x*x for x in vals)),*k),l,b)
 assert v>=0;norm2+=v;cells.append(str(v))
 power+=integral_poly(s.Poly(s.expand(V.dot(s.Matrix(vals))),*k),[0 if z>0 else -1 for z in sign],[1 if z>0 else 0 for z in sign])
# exact full-space viscous norm squared, unscaled by eps/nu
assert power==0
visc2=integral_poly(s.Poly(s.expand(weight*r2**2*V.dot(V)),*k),[-1]*3,[1]*3)
# Parseval; projection contraction; (2pi)^(-3/2)<1/12 by pi>3.
def sqrtup(x):
 x=F(x);S=1<<60;j=math.isqrt((x.numerator*S*S+x.denominator-1)//x.denominator);return F(j+1,S)
R=h*(eps**2*sqrtup(norm2)/12+nu*eps*sqrtup(visc2))
# |k|<2, |a|<4, |vhat|<=8 eps, support volume=8.
A=F(64,12)*eps*(8+F(24,lam)+F(32,lam**2)+F(16,lam**3))
# b=10/sqrt(6*pi*lambda)<1 for lambda=8.
_,e,_=exp_interval(A*h);den=1-R/A*(e-1);assert den>0
bound=e*R/den;assert bound<F(1,10)
out=dict(status='CERT_PASS_R3_INTERVAL',lambda_=lam,eps=str(eps),nu=str(nu),h=str(h),continuous_octants=8,exact_nonlinear_energy_zero=True,exact_divergence_zero=True,nonlinear_weighted_raw_squared=str(norm2),octant_integrals=cells,viscous_weighted_raw_squared=str(visc2),A_upper=str(A),R_upper=str(R),b_upper='1',error_upper_exact=str(bound),error_upper_display=float(bound),scope='static exact finite-energy Fourier cube trial; not K5 or arbitrary data; whole-space continuous residual enclosure')
json.dump(out,open('continuous_box.json','w'),indent=2);print({k:v for k,v in out.items() if k!='error_upper_exact'})
