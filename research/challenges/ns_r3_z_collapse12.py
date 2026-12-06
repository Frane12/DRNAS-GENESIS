import sympy as s
from fractions import Fraction as F
import json
m,k,c=s.symbols('m k c',real=True)
W=(1-m*m)*(3-15*m*m)
G=3*m*(1-m*m)**2
assert s.expand(s.diff(G,m)-W)==0
assert s.integrate(W,(m,0,1))==0
assert s.integrate(W*m*m,(m,0,1))==-s.Rational(16,35)
assert s.integrate(3*m*m*(1-m*m),(m,0,1))==s.Rational(2,5)
base=3*m*m*(1-m*m)
expr=base+3*(k-1)*m*m*(1-m*m)**2/(1+(k-1)*m*m)
target=3*k*m*m*(1-m*m)/(1+(k-1)*m*m)
assert s.cancel(expr-target)==0
assert s.cancel(s.diff(target,k)-3*m*m*(1-m*m)**2/(1+(k-1)*m*m)**2)==0
assert s.solve(s.Rational(2,5)-s.Rational(16,35)*c,c)==[s.Rational(7,8)]
n=0
for a in range(1,33):
 for b in range(1,33):
  K=F(a,b)
  for i in range(33):
   t=F(i,32); d=1+(K-1)*t*t
   v=3*K*t*t*(1-t*t)/d
   assert d>0 and 0<=v<=3*(1-t*t)
   assert min(K,1)*3*t*t*(1-t*t)<=v
   assert v<=max(K,1)*3*t*t*(1-t*t)
   n+=1
n2=0
for a in range(-32,33):
 for b in range(1,33):
  C=F(a,b); H=F(2,5)-F(16,35)*C
  assert (H>0)==(C<F(7,8)) and (H==0)==(C==F(7,8))
  n2+=1
x,y,z,vx,vy,vz=s.symbols('x y z vx vy vz',real=True)
r=s.Matrix([x,y,z]); v=s.Matrix([vx,vy,vz]); r2=r.dot(r); rv=r.dot(v); vv=v.dot(v)
f=r2**(-s.Rational(1,2))
D=lambda g:sum(v[i]*s.diff(g,q) for i,q in enumerate([x,y,z]))
P=105*z*z*rv**2-15*r2*(rv**2+z*z*vv+4*z*vz*rv)+3*r2**2*(vv+2*vz*vz)
assert s.simplify(s.diff(D(D(f)),z,2)*r2**s.Rational(9,2)-P)==0
assert s.expand(P.subs({vx:-y,vy:x,vz:0})-r2*(3*r2-15*z*z)*(x*x+y*y))==0
print(json.dumps({'status':'PASS','ellipsoid_rational_fixtures':n,'angular_shape_threshold_fixtures':n2,'angular_moment':'-16/35','exponential_threshold':'7/8','scope':'symbolic and rational algebra only, no PDE time integration','native_CORE':'NOT_RUN','independent_continuum_review':'PENDING','universal_regularity':'UNKNOWN'}))
