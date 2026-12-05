"""LOCK19: exact annular pressure probe and stress ledger, not a PDE solver."""
import sympy as s
from fractions import Fraction as F
from random import Random
import json
r,z=s.symbols('r z', positive=True)
psi=525*r**2*(r-1)**4*(2-r)**4
q=s.diff(psi,r)+2*psi/r
A=s.integrate(z**3*psi.subs(r,z),(z,1,r))
B=s.integrate(psi.subs(r,z)/z**2,(z,r,2))
h=s.expand(-s.Rational(2,5)*A/r**3+s.Rational(3,5)*r**2*B)
hin=r**2/2
hout=-s.Rational(2,5)*A.subs(r,2)/r**3
assert s.integrate(psi/r**2,(r,1,2))==s.Rational(5,6)
assert s.simplify(s.diff(h,r,2)+2*s.diff(h,r)/r-6*h/r**2+q)==0
for k in range(3):
    assert s.simplify(s.diff(h-hin,r,k).subs(r,1))==0
    assert s.simplify(s.diff(h-hout,r,k).subs(r,2))==0
assert s.simplify(s.diff(hout,r,2)+2*s.diff(hout,r)/r-6*hout/r**2)==0
# Exact independent Green reconstruction, with source rather than integrated psi.
I=s.integrate(z**4*q.subs(r,z),(z,1,r))
J=s.integrate(q.subs(r,z)/z,(z,r,2))
assert s.simplify(h-(I/r**3+r**2*J)/5)==0
# Probe divergence and inner Hessian for a general trace-free symmetric tensor.
x,y,zz=s.symbols('x y zz',real=True); X=s.Matrix([x,y,zz]); rr=s.sqrt(X.dot(X))
a,b,c,d,e=s.symbols('a b c d e',real=True)
S=s.Matrix([[a,b,c],[b,d,e],[c,e,-a-d]])
Y=(X.T*S*X)[0]/rr**2
f=s.Function('f'); phi=f(rr)*X/rr*Y
div=sum(s.diff(phi[i],X[i]) for i in range(3))
assert s.simplify(div-(s.Subs(s.diff(f(r),r),r,rr)+2*f(rr)/rr)*Y)==0
assert s.hessian((X.T*S*X)[0]/2,(x,y,zz))==S
# Exterior homogeneous degree -5 Hessian; differentiate in space, then scale.
lam=s.symbols('lam',positive=True)
H=s.hessian((X.T*S*X)[0]/rr**5,(x,y,zz))
assert all(s.simplify(v.subs({x:lam*x,y:lam*y,zz:lam*zz},simultaneous=True)-lam**-5*v)==0 for v in H)
# Isotropic stress cancellation: three cyclic rotations of a diagonal axisymmetric stress.
A0,B0=s.symbols('A0 B0',real=True); C=s.diag(A0,A0,B0)
R=s.Matrix([[0,0,1],[1,0,0],[0,1,0]])
assert C+R*C*R.T+R**2*C*(R**2).T==(2*A0+B0)*s.eye(3)
# Exact rational scaling/normalized ledger tests: r=l^2,E*=v^2,h=k*r^(5/2)/sqrt(E*).
rng=Random(1907)
for i in range(512):
    l=F(rng.randint(1,30),rng.randint(1,30)); v=F(rng.randint(1,30),rng.randint(1,30)); k=F(rng.randint(1,20),rng.randint(1,20)); nu=F(rng.randint(1,20),rng.randint(1,20)); epsroot=F(rng.randint(1,20),rng.randint(20,40)); tv=F(rng.randint(0,30),7)
    radius=l*l; E=v*v; htime=k*l**5/v; eshellroot=epsroot*v; Re=v/(nu*l)
    lhs=(l**5*(2+tv)*eshellroot/htime+epsroot**2*E+nu*l*eshellroot)/E
    rhs=(2+tv)*epsroot/k+epsroot**2+epsroot/Re
    assert lhs==rhs
    # Rearranged direction-variation lower bound, C=1 abstract normalized control.
    beta=rhs
    assert k*(beta-epsroot**2)/epsroot-2-k/Re==tv
print(json.dumps({'probe_normalization':str(s.integrate(psi/r**2,(r,1,2))),'exterior_coefficient':str(s.simplify(hout*r**3)),'boundary_matching_orders':[0,1,2],'pressure_ode_and_independent_green':'PASS','divergence_inner_hessian_far_scaling':'PASS','cyclic_isotropy':'PASS','rational_normalized_ledgers':512,'scope':'exact probe algebra and rational scaling only, not a fluid trajectory or proof checker','universal_regularity':'UNKNOWN'},indent=2))
