import sympy as s
from fractions import Fraction as F
from random import Random
import json
r=s.symbols('r', positive=True)
x,y,z=s.symbols('x y z', real=True)
X=s.Matrix([x,y,z]); R=s.sqrt(X.dot(X))
a=s.Matrix([s.Function(f'a{i}')(R) for i in range(3)])
u=a.cross(X)
J=u.jacobian([x,y,z])
assert s.simplify(s.trace(J))==0
assert s.simplify(u.dot(X))==0
assert all(s.simplify(v)==0 for v in J*u-a.cross(a.cross(X)))
# r^2 Y2, with Y2 a degree-2 harmonic on the sphere.
A=s.Matrix([[2,3,5],[3,-7,11],[5,11,5]])
assert s.trace(A)==0
Y2=(X.T*A*X)[0]/R**2
h=s.Function('h')
expr=h(R)*Y2
lap=lambda f:sum(s.diff(f,c,2) for c in X)
assert s.simplify(lap(expr)-Y2*(s.Subs(s.diff(h(r),r,2),r,R)+2*s.Subs(s.diff(h(r),r),r,R)/R-6*h(R)/R**2))==0
# Componentwise radial equations: Q and I are abstract smooth scalar coefficients.
Q=s.Function('Q')(r); I=s.Function('I')(r)
p2=-I/r**3
sub={s.diff(I,r):r**4*Q,s.diff(I,r,2):s.diff(r**4*Q,r)}
assert s.simplify((s.diff(p2,r,2)+2*s.diff(p2,r)/r-6*p2/r**2).subs(sub)+r*s.diff(Q,r))==0
assert s.simplify(-r*Q-s.diff(p2,r).subs(sub)+3*I/r**4)==0
assert s.simplify((I**2/r**7+I*Q/(2*r**2)-s.Rational(5,2)*I**2/r**7-s.diff(I**2/(4*r**6),r)).subs(sub))==0
# Explicit exact local sign reversal with disjoint inner and thin outer rotation shells.
j=s.integrate(r**4*(1-4*r*r)**8,(r,0,s.Rational(1,2)))
eps=j/100
t=s.symbols('t')
k=s.integrate(eps*(1+eps*t)**4*(1-t*t)**8,(t,-1,0))
assert 0<j<s.Rational(1,160) and 0<k<=j/100
Qz=s.diag(-s.Rational(1,3),-s.Rational(1,3),s.Rational(2,3)); Qx=s.diag(s.Rational(2,3),-s.Rational(1,3),-s.Rational(1,3))
I1=j*Qz+k*Qx
S=s.trace(I1*I1)+s.trace(I1*Qx)/2
assert S<0
# Exact rational angular moment checks for arbitrary symmetric trace-free matrices.
def mat(rng):
    a,b,c,d,e=[rng.randint(-12,12) for _ in range(5)]
    return [[a,b,c],[b,d,e],[c,e,-a-d]]
def dot(A,B):return sum(A[i][k]*B[i][k] for i in range(3) for k in range(3))
def moment(ids):
    cnt=[ids.count(i) for i in range(3)]
    if any(v%2 for v in cnt):return F(0)
    return F(1,5) if 4 in cnt else F(1,15)
rng=Random(601)
for _ in range(512):
    A,B=mat(rng),mat(rng)
    integ=sum(F(A[i][j]*B[k][l])*moment([i,j,k,l]) for i in range(3) for j in range(3) for k in range(3) for l in range(3))
    assert integ==F(2,15)*dot(A,B)
# NS scaling exponents in dmu=r^-2 dx; all terms of the derivative bound have exponent 4.
Xscale,Yscale,Zscale,Hscale=F(2,3),F(5,6),F(11,6),F(8,3)
assert 2*Xscale+Yscale+Zscale==2*Xscale+Hscale==4
# Uniform remainder/excess ledger for piecewise-constant derivative over rational times.
for _ in range(512):
    dt=[F(rng.randint(1,9),16) for i in range(8)]
    q=[F(rng.randint(-9,9),4) for i in range(8)]
    F0=F(rng.randint(-9,9),4); T=sum(dt); flux=F0; signed=F(0); budget=max(F0,0)*T
    for i,(d,v) in enumerate(zip(dt,q)):
        signed+=flux*d+v*d*d/2
        budget+=max(v,0)*d*(sum(dt[i+1:])+d/2)
        flux+=v*d
    assert signed<=budget
print(json.dumps({'symbolic_groups':8,'exact_positive_local_feed_derivative_witness':True,'angular_moment_fixtures':512,'time_budget_fixtures':512,'scale_check':True,'j':str(j),'k_over_j_approx':float(k/j),'sphere_product_approx':float(S),'scope':'algebra and initial-state identities; no PDE trajectory'},indent=2))
