import sympy as s
from fractions import Fraction as F
x,y,z=s.symbols('x y z',real=True); r2=x*x+y*y+z*z
U=s.exp(-r2)*s.Matrix([4*x*z,4*y*z,4*(1-x*x-y*y)])
assert s.simplify(sum(s.diff(U[i],v) for i,v in enumerate((x,y,z))))==0
assert s.simplify(U.dot(s.Matrix([x,y,z]))-4*z*s.exp(-r2))==0
r,c=s.symbols('r c',real=True, nonnegative=True)
poly=16*(r**4*(1-c*c)*c*c+(1-r*r*(1-c*c))**2)
angular=s.simplify(4*s.pi*s.integrate(poly,(c,0,1)))
M=s.integrate(r*s.exp(-2*r*r)*angular,(r,0,s.oo))
radial=s.simplify(64*4*s.pi*s.integrate(c**3,(c,0,1))*s.integrate(s.exp(-3*r*r),(r,0,s.oo)))
assert s.simplify(M-32*s.pi/3)==0
assert s.simplify(radial-32*s.pi**s.Rational(3,2)/s.sqrt(3))==0
q=s.symbols('q',real=True)
norm2=s.expand(36*q*q*(1-q*q)+(3-9*q*q)**2)
assert s.expand(norm2-(9-18*q*q+45*q**4))==0
assert s.expand(36-norm2-9*(1-q*q)*(5*q*q+3))==0
# CKN parameters and dimensional balance; gamma=a*sigma+(1-a)*beta.
a,p,Q,R,alpha,beta,sigma,gamma=F(2,3),2,2,3,F(-1,2),F(-1,2),F(-3,4),F(-2,3)
assert gamma==a*sigma+(1-a)*beta
assert F(1,R)+gamma/3==a*(F(1,p)+(alpha-1)/3)+(1-a)*(F(1,Q)+beta/3)
assert min(F(1,p)+alpha/3,F(1,Q)+beta/3,F(1,R)+gamma/3)>0 and 0<=alpha-sigma<=1
# Weight |x|^-2 is in A_(3/2) for n=3.
assert -3<-2<3*(F(3,2)-1)
print('PASS: 10 symbolic/rational assertions; M=',M,'radial cubic integral=',radial)
