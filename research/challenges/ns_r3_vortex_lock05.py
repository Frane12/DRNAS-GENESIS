import sympy as s
from fractions import Fraction as F
x,y,z=s.symbols('x y z',real=True); X=s.Matrix([x,y,z]); r2=X.dot(X)
u=s.exp(-r2)*s.Matrix([-y,x,0]); J=u.jacobian([x,y,z]); adv=s.simplify(J*u)
assert s.simplify(s.trace(J))==0
assert s.simplify(u.dot(X))==0
assert all(s.simplify(v)==0 for v in adv+s.exp(-2*r2)*s.Matrix([x,y,0]))
q=s.simplify(-s.trace(adv.jacobian([x,y,z])))
assert s.simplify(q-(2-4*(x*x+y*y))*s.exp(-2*r2))==0
lap=s.Matrix([sum(s.diff(v,c,2) for c in X) for v in u]); assert s.simplify(lap.dot(X))==0
r,c=s.symbols('r c',real=True); P2=(3*c*c-1)/2
q0=(2-s.Rational(8,3)*r*r)*s.exp(-2*r*r); q2=s.Rational(8,3)*r*r*s.exp(-2*r*r)
assert s.expand(q0+q2*P2-(2-4*r*r*(1-c*c))*s.exp(-2*r*r))==0
p0=-s.integrate(r*q0,(r,0,s.oo)); a0=q0.subs(r,0)/6; a2=-s.integrate(q2/r,(r,0,s.oo))/5
assert (p0,a0,a2)==(-s.Rational(1,6),s.Rational(1,3),-s.Rational(2,15))
poly=s.expand(a0*r2+a2*(3*z*z-r2)/2); H=s.hessian(poly,[x,y,z]); assert H==s.diag(s.Rational(4,5),s.Rational(4,5),s.Rational(2,5))
source=s.expand(1-c*c-2*(a0+a2*P2)); assert s.expand(source+s.Rational(2,5)*P2)==0
assert s.integrate(source,(c,-1,1))==0
assert source.subs(c,0)==s.Rational(1,5) and source.subs(c,1)==-s.Rational(2,5)
# Independent pressure Hessian using the heat kernel.
g=s.exp(-2*r2)
assert s.simplify(q+(s.diff(g,x,2)+s.diff(g,y,2))/4)==0
t=s.symbols('t',positive=True)
gt=(1+8*t)**(-s.Rational(3,2))*s.exp(-2*r2/(1+8*t)); qt=-(s.diff(gt,x,2)+s.diff(gt,y,2))/4
H2=s.diag(*[-s.integrate(s.diff(qt,c,2).subs({x:0,y:0,z:0}),(t,0,s.oo)) for c in X]); assert H2==H
print('PASS: 13 assertion groups; normalized pressure at origin:',p0,'Hessian:',H,'independent heat Hessian:',H2,'radial acceleration/r:',source)
# Arbitrary smooth radial swirl profile: g=f^2, J'=r^4 g.
G=s.Function('g')(r); JJ=s.Function('J')(r); sub={s.diff(JJ,r):r**4*G,s.diff(JJ,r,2):s.diff(r**4*G,r)}
p2=-s.Rational(2,3)*JJ/r**3
assert s.simplify((s.diff(p2,r,2)+2*s.diff(p2,r)/r-6*p2/r**2).subs(sub)+s.Rational(2,3)*r*s.diff(G,r))==0
B2=p2-r*r*G/3; Q2=-s.Rational(2,3)*r*G-s.diff(p2,r).subs(sub)
assert s.simplify(Q2+2*JJ/r**4)==0
assert s.simplify(B2*Q2-(s.Rational(4,3)*JJ**2/r**7+s.Rational(2,3)*JJ*G/r**2))==0
assert s.simplify(B2*Q2-s.Rational(10,3)*JJ**2/r**7-s.diff(JJ**2/(3*r**6),r).subs(sub))==0
assert s.integrate(P2**2,(c,-1,1))==s.Rational(2,5)
print('PASS: 5 further assertion groups for arbitrary radial profiles, angular norm and flux sign')
