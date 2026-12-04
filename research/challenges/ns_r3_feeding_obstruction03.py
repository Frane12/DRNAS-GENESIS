"""FEEDING-OBSTRUCTION03: exact initial-field replay, not trajectory certification."""
import sympy as s
from collections import defaultdict

x, y, z, c = s.symbols('x y z c', real=True)
X = s.Matrix([x, y, z])
V = s.Matrix([x*(1-z*z)-c*y, y*(1-z*z)+c*x, z*(x*x+y*y-2)])
J = V.jacobian(X)-V*X.T
assert s.expand(s.trace(J)) == 0
q = s.expand(s.trace(J*J))
origin = dict.fromkeys((x,y,z), 0)
A = J.subs(origin)
S = (A+A.T)/2
B = A.T*A

def df(n):
    return s.factorial2(n) if n >= 0 else 1

m = defaultdict(lambda: 0)
for (i,j,k), val in s.Poly(s.expand((x*x+y*y-2*z*z)*q), x,y,z).terms():
    if any(n%2 for n in (i,j,k)):
        continue
    m[(i+j+k)//2-1] += val*df(i-1)*df(j-1)*df(k-1)/df(i+j+k+1)
m = {j:s.factor(v) for j,v in m.items() if s.expand(v) != 0}
assert m == {1:8*(c*c+3)/15, 2:-s.Rational(32,105), 3:-s.Rational(8,105)} or all(s.expand(m[j]-v)==0 for j,v in {1:8*(c*c+3)/15,2:-s.Rational(32,105),3:-s.Rational(8,105)}.items()) and set(m)=={1,2,3}
h = s.factor(s.Rational(3,2)*sum(v*s.factorial(j-1) for j,v in m.items()))
k = s.factor(s.trace(B)/30)
f = s.factor((s.trace(B*S)+h)/15)
D = s.Matrix([s.expand(sum(s.diff(v,t,2)-2*t*s.diff(v,t)+(t*t-1)*v for t in (x,y,z))) for v in V])
L = D.jacobian(X).subs(origin)
d = s.factor(s.trace(A.T*L)/15)
assert s.expand(h-4*(7*c*c+15)/35)==0
assert s.expand(k-(c*c+3)/15)==0
assert s.expand(f-2*(49*c*c-75)/525)==0
assert s.expand(d+2*(5*c*c+21)/15)==0
assert L == s.Matrix([[-7,5*c,0],[-5*c,-7,0],[0,0,14]])
assert (h.subs(c,0),k.subs(c,0),f.subs(c,0)) == (s.Rational(12,7),s.Rational(1,5),-s.Rational(2,7))
K,F,Dv = k.subs(c,2),-f.subs(c,2),d.subs(c,2)
assert (K,F,Dv) == (s.Rational(7,15),-s.Rational(242,525),-s.Rational(82,15))
assert -F/K == s.Rational(242,245) and Dv/K == -s.Rational(82,7)
assert F/Dv == s.Rational(121,1435)
mu=s.symbols('mu', nonnegative=True)
Ar=-A.subs(c,2); Lr=-L.subs(c,2)
W=-Ar*Ar+mu*Lr  # Hessian pressure symmetric, irrelevant to antisymmetric part.
omega=Ar[1,0]-Ar[0,1]
assert s.expand((W[1,0]-W[0,1])/omega-(2-5*mu))==0
for ell in (1,2,3,4,8,16,32,64):
    b=ell**2; amp=ell**3; rate=ell**5
    assert amp**2 == b**3 and amp*b == rate
    assert s.Rational(b*b,rate)==s.Rational(1,ell)
print('FEEDING_OBSTRUCTION03_EXACT PASS', 'H=',h,'K=',k,'F=',f,'viscous=',d,'reversed_c2=',(K,F,Dv),'mu_threshold=',F/Dv)
print('SCOPE: INITIAL_FIELD_ARITHMETIC; uniform local time argument analytic; independent review PENDING; trajectory NOT_COMPUTED; universal regularity UNKNOWN')
