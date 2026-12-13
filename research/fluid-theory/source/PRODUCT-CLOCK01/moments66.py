"""Independent exact physical-space moment check for Gaussian curls."""
import sympy as s
from itertools import product
x=s.Matrix(s.symbols('x y z'));e=[s.eye(3)[:,i] for i in range(3)]
c=[s.Matrix([0,0,0]),s.Matrix([1,0,0]),s.Matrix([0,1,1])];sigma=[s.Integer(1),s.Integer(1),s.Rational(3,2)];A=s.symbols('A',real=True)
u=[];curl=[]
for j in range(3):
 p=-(x-c[j])/sigma[j]**2;v=p.cross(e[j]);u.append(v)
 # curl of v*gaussian = curl(v)*gaussian + p cross v*gaussian
 cv=s.Matrix([s.diff(v[2],x[1])-s.diff(v[1],x[2]),s.diff(v[0],x[2])-s.diff(v[2],x[0]),s.diff(v[1],x[0])-s.diff(v[0],x[1])]);curl.append(cv+p.cross(v))
def integrate(poly,i,j):
 vi=sigma[i]**2;vj=sigma[j]**2;var=vi*vj/(vi+vj);m=(vj*c[i]+vi*c[j])/(vi+vj)
 pol=s.Poly(s.expand(poly.subs(dict(zip(x,x+m)), simultaneous=True)),*list(x))
 val=0
 for powers,coef in pol.terms():
  if any(k%2 for k in powers):continue
  val+=coef*s.prod(s.factorial2(k-1)*var**(k//2) if k else 1 for k in powers)
 return s.simplify(A*A*(2*s.pi*var)**s.Rational(3,2)*s.exp(-(c[i]-c[j]).dot(c[i]-c[j])/(2*(vi+vj)))*val)
U=G=0
for i,j in product(range(3),repeat=2):
 U+=integrate(u[i].dot(u[j]),i,j);G+=integrate(curl[i].dot(curl[j]),i,j)
D=s.Rational(13,4);B=2*A*A*s.Rational(3,2)**3*(2*s.pi/D)**s.Rational(3,2)*s.exp(-3/(2*D))/D**2
assert s.simplify(U-s.Rational(7,2)*A*A*s.pi**s.Rational(3,2)-B)==0
assert s.simplify(G-s.Rational(20,3)*A*A*s.pi**s.Rational(3,2)-(7/D-3/D**2)*B)==0
print('9 ordered pairs, direct curl: both symbolic moment defects exactly zero')
