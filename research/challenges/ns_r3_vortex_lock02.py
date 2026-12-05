import sympy as s
from fractions import Fraction as F
x,y,z=s.symbols('x y z', real=True); X=s.Matrix([x,y,z]); B=s.diag(-s.Rational(1,2),-s.Rational(1,2),1); r2=X.dot(X); c=s.Function('c'); f=s.Function('f'); ez=s.Matrix([0,0,1])
def curl(v): return s.Matrix([s.diff(v[2],y)-s.diff(v[1],z),s.diff(v[0],z)-s.diff(v[2],x),s.diff(v[1],x)-s.diff(v[0],y)])
def div(v): return sum(s.diff(v[i],X[i]) for i in range(3))
def zero(v): return all(s.simplify(a)==0 for a in v)
A=-X.cross(B*X)/3; V=curl(c(r2)*A); R=f(r2)*ez.cross(X)
assert zero(curl(A)-B*X)
assert s.simplify(div(V))==0
assert s.simplify(div(R))==0
expected=2*f(r2)*ez+2*s.Subs(s.Derivative(f(s.Symbol('q')),s.Symbol('q')),s.Symbol('q'),r2)*(r2*ez-z*X)
assert zero(curl(R)-expected)
assert zero(curl(B*X))
assert s.trace(B)==0
for N in range(1,129):
    radii=[F(1,4**j) for j in range(N)]
    core=radii[-1]/128
    assert 64*core<radii[-1]
    assert all(2*b<a for a,b in zip(radii,radii[1:]))
    sq=sum(r*r for r in radii)
    assert sq == F(16,15)*(1-F(1,16**N)) and sq<F(16,15)
print('PASS: 6 exact symbolic identities, 128 nested support and geometric time-budget fixtures')
