import sympy as s
from fractions import Fraction as F
from math import comb
from random import Random
import json
r,c,A,B=s.symbols('r c A B',real=True)
P2=(3*c*c-1)/2
pr=s.Rational(2,3)*A+(-s.Rational(2,3)*A+2*B)*P2
expr=pr**2+4*B**2*c*c*(1-c*c)-A*(1-c*c)*(pr+2*B*c*c)
assert s.expand(expr-(-A*B*(1-c*c)**2+B**2*(5*c**4-2*c*c+1)))==0
angular=s.integrate(s.expand(expr)*s.sqrt(1-c*c),(c,-1,1))
assert s.simplify(angular-s.pi*(9*B**2-5*A*B)/16)==0
# Exact independent radial integrals; f=(1-r^2)^k inside r=1, zero outside.
rows=[]
for k in range(3,9):
 f=(1-r*r)**k
 J=s.integrate(s.expand(r**4*f**2),r)
 assert J.subs(r,0)==0
 # Direct integrate actual pressure gradient squared minus centrifugal work.
 aa=r*f**2;bb=s.cancel(J/r**4)
 # Angular expression evaluated independently by polynomial moments.
 p0r=s.Rational(2,3)*aa; p2=-s.Rational(2,3)*J/r**3
 p2r=s.diff(p2,r)
 pr0=p0r+p2r*P2; pc0=3*c*p2
 direct=s.Poly(s.expand(pr0**2+(1-c*c)*pc0**2/r**2-aa*(1-c*c)*(pr0-c*pc0/r)),c)
 def cm(j):
  if j%2:return 0
  n=j//2;return s.Rational(comb(2*n,n),2*4**n*(n+1))
 d=s.expand(2*r**3*f*sum(v*cm(j) for (j,),v in direct.terms()))
 direct_val=s.integrate(d,(r,0,1))
 L=s.integrate(s.expand(f*J**2/r**5),(r,0,1)); R=s.integrate(s.expand(f**3*J),(r,0,1))
 formula=(9*L-5*R)/8
 assert s.simplify(direct_val-formula)==0
 assert 0<L and 0<R and 13*L<=5*R and formula<0
 rows.append({'k':k,'pressure_work_derivative_over_pi_squared':str(formula),'approx':float(formula),'tradeoff_ratio':float(L/R),'bound':str(-s.Rational(5,26)*R)})
# Log-coordinate scale exponents: the two integrals both reduce to unweighted ds.
alpha=s.Rational(6,5); decay=5-2*alpha
assert decay==s.Rational(13,5)
assert -alpha+2*decay-4==0 and -3*alpha+decay+1==0
# Additional check on general momentum pressure work material derivative (local jets).
# Let j=m*u, Du/Dt=a. For m>0 the derivative of j is m*a+u*(u.a)/m.
rng=Random(1407)
for i in range(512):
 u=s.Matrix([rng.randrange(-9,10) for _ in range(3)]);a=s.Matrix([rng.randrange(-9,10) for _ in range(3)]);p=s.Matrix([rng.randrange(-9,10) for _ in range(3)])
 m2=u.dot(u)
 if m2==0:continue
 # pressure contribution after multiplying by m, no square roots needed
 a=-p
 dj=m2*a+u*u.dot(a)
 assert -dj.dot(p)==m2*p.dot(p)+u.dot(p)**2
print(json.dumps({'angular_symbolic_checks':2,'exact_radial_profiles':rows,'log_coordinate_checks':2,'local_jet_cases':512,'scope':'initial-state pressure work and algebra, not PDE trajectory','global_regularity':'UNKNOWN'},indent=2))
