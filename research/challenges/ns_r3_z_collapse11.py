#!/usr/bin/env python3
"""Exact symbolic algebra only; no time integration or universal PDE certificate."""
import json
import sympy as s
x,y,z,a=s.symbols('x y z a', real=True)
R=s.Symbol('R',positive=True)
t=s.Symbol('t',real=True)
xyz=(x,y,z)
r=s.sqrt(x*x+y*y+z*z)
f=s.Function('f')
F=s.Function('F')
u=a*f(r)*s.Matrix([-y,x,0])
A=u.jacobian(xyz)
q_expected=-2*a*a*f(r)**2-2*a*a*f(r)*s.diff(f(R),R).subs(R,r)*(x*x+y*y)/r
assert s.simplify(s.trace(A))==0
assert s.simplify(s.trace(A*A)-q_expected)==0
P=3*t*t-1
avg=lambda g:s.integrate(s.expand(g),(t,-1,1))/2
assert avg(P)==0
assert avg(P*P)==s.Rational(4,5)
assert avg(P*(1-t*t))==-s.Rational(4,15)
J=s.simplify(avg(P*(-2*a*a*f(R)**2-2*a*a*R*f(R)*s.diff(f(R),R)*(1-t*t))))
assert J==8*a*a*R*f(R)*s.diff(f(R),R)/15
Hdev=-s.Rational(4,15)*a*a
Hzz=s.Rational(2,3)*a*a+Hdev
Hxx=(2*a*a-Hzz)/2
H=s.diag(Hxx,Hxx,Hzz)
assert H==s.diag(4,4,2)*a*a/5
Sdot=s.diag(a*a,a*a,0)-H
assert Sdot==s.diag(1,1,-2)*a*a/5
assert Sdot*s.Matrix([0,0,2*a])==s.Matrix([0,0,-4*a**3/5])
v=a*F(x*x+y*y,z)*s.Matrix([-y,x,0])
A=v.jacobian(xyz)
S=(A+A.T)/2
w=s.Matrix([s.diff(v[2],y)-s.diff(v[1],z),s.diff(v[0],z)-s.diff(v[2],x),s.diff(v[1],x)-s.diff(v[0],y)])
assert s.simplify(s.trace(A))==0
assert s.simplify((w.T*S*w)[0])==0
for l in range(7):
    assert avg(P*s.legendre(l,t))==(s.Rational(2,5) if l==2 else 0)
print(json.dumps({'status':'PASS','quadrupole':str(J),'Hzz':str(Hzz),'strain_derivative':str(Sdot),'central_vorticity_second_derivative':'-4*a^3/5','pure_swirl_production':'0','legendre_checks':7,'scope':'symbolic algebra only; no PDE trajectory or native certificate','native_CORE':'NOT_RUN','independent_continuum_review':'PENDING','universal_regularity':'UNKNOWN'}))
