"""Exact invariant identities for the far-field proof, no choice of eigenbasis."""
import sympy as sp
from pathlib import Path
import json
s,q,m,n,k,d=sp.symbols('s q m n k d')
# s=x.x, q=x.Mx, m=x.M^2x, n=x.M^3x. h=-15 q x +6 s Mx
rho=225*q*q*s-180*s*q*q+36*s*s*m
xh=-9*q*s
vh=-15*q*q+6*s*m
Mh2=225*q*q*q-180*q*s*m+36*s*s*n
# D=105 q xx' -30 s (xv'+vx') -15s q I +6 s^2 M, v=Mx
Dh_x=sp.expand(105*q*xh-30*s*vh+225*s*q*q)
Dh_v=sp.expand(-30*s*xh-90*s*s*q-90*s*s*q)
Dh_Mv=36*s**3
hDh=sp.expand(105*q*xh**2-60*s*xh*vh-15*s*q*rho+6*s**2*Mh2)
assert sp.expand(rho-45*q*q*s).coeff(s,1)==0
assert Dh_x==-270*s*q**2-180*s**2*m and Dh_v==90*s*s*q and Dh_Mv==36*s**3
assert sp.expand(hDh-(Dh_x*xh+Dh_v*vh+Dh_Mv*(-15*q*m+6*s*n)))==0
assert sp.expand(hDh-1080*q**3*s**2).coeff(s,2)==0
assert sp.expand(hDh).coeff(s,0)==sp.expand(hDh).coeff(s,1)==0
C=sp.Rational(105,225)*d*(d-1)+4*k*sp.Rational(-270,-15*45)*d+4*k*(k-1)*sp.Rational(1080,45**2)
assert sp.expand(15*C-7*d*(d-1)-24*k*d-32*k*(k-1))==0
for p in range(3,101):
    assert all(C.subs({k:i,d:p-2*i})>0 for i in range(1+p//2))
# Direct differentiation of the harmonic potential with a general traceless M.
x,y,z,a,b,c,f,g=sp.symbols('x y z a b c f g')
X=sp.Matrix([x,y,z]);M=sp.Matrix([[a,b,c],[b,f,g],[c,g,-a-f]])
S=X.dot(X);V=M*X;Q=X.dot(V)
H=6*S*V-15*Q*X
D=105*Q*X*X.T-30*S*(V*X.T+X*V.T)-15*S*Q*sp.eye(3)+6*S**2*M
der=sp.Matrix([sp.diff(3*Q*S**sp.Rational(-5,2),j) for j in X])
assert all(sp.cancel(t)==0 for t in (S**sp.Rational(7,2)*der-H))
assert all(sp.cancel(t)==0 for t in (S**sp.Rational(9,2)*der.jacobian(X)-D))
assert sp.expand(sp.trace(D))==0
out=dict(rho=str(rho),Dh_coefficients=list(map(str,[Dh_x,Dh_v,Dh_Mv])),hDh=str(hDh),coefficient=str(C),trace="0")
print(out)
Path('identities.json').write_text(json.dumps(out,indent=2))
