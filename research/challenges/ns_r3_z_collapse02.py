#!/usr/bin/env python3
"""Exact symbolic replay only; no PDE trajectory or native certificate."""
import sympy as S
import json

x,y,z=S.symbols('x y z',real=True)
h,nu,a=S.symbols('h nu a',positive=True)
r2=x*x+y*y
p1=11*nu/(2*h*h)*(z*z-r2/2)
p3=-3*nu/h**4*(z**4-3*z*z*r2+3*r2*r2/8)
phi=p1+p3; xyz=(x,y,z)
U=a*S.Matrix([-y,x,0])*S.exp(-(r2+z*z)/h**2)
V=S.Matrix([S.diff(phi,j) for j in xyz]); u=U+V
def curl(v): return S.Matrix([S.diff(v[2],y)-S.diff(v[1],z),S.diff(v[0],z)-S.diff(v[2],x),S.diff(v[1],x)-S.diff(v[0],y)])
def lap(v): return v.applyfunc(lambda q:sum(S.diff(q,j,2) for j in xyz))
def check(v,label):
    if not v: raise AssertionError(label)
w=curl(u)
w_t=u.jacobian(xyz)*w-w.jacobian(xyz)*u+nu*lap(w)
axis={x:0,y:0}
rate=S.simplify((w_t[2]/w[2]).subs(axis))
hdot=S.simplify(h**3/4*S.diff(rate,z,2).subs(z,0))
check(S.simplify(sum(S.diff(phi,j,2) for j in xyz))==0,'harmonic potential')
check(S.simplify(sum(S.diff(U[i],j) for i,j in enumerate(xyz)))==0,'solenoidal swirl')
check(S.simplify(rate-(nu/h**2-10*nu*z**2/h**4-24*nu*z**4/h**6))==0,'axis rate')
check(S.simplify(rate.subs(z,0)-nu/h**2)==0,'positive growth')
check(S.simplify(hdot+5*nu/h)==0,'negative width rate')
check(S.simplify(S.diff(S.log(w[2].subs(axis)),z,2).subs(z,0)+2/h**2)==0,'initial axial curvature')
wU=curl(U)
P=S.simplify(wU/(2*a*S.exp(-(r2+z*z)/h**2)))
Q=P-S.Matrix([0,0,1])
check(S.simplify(Q.dot(Q)-r2*(r2+z*z)/h**4)==0,'Gaussian norm identity')
for m,part in [(1,p1),(3,p3)]:
    vm=S.Matrix([S.diff(part,j) for j in xyz])
    A=vm.cross(S.Matrix(xyz))/(m+2)
    check(all(S.simplify(i)==0 for i in curl(A)-vm),'compact extension')
q,R,H,M=S.symbols('q R H M',positive=True)
t=S.Symbol('t',real=True);r=S.symbols('r',positive=True)
check(S.integrate(S.Abs(t),(t,-q,q))==q*q,'angular integral')
check(S.simplify(3*M/2*S.integrate(q**2/r**3,(r,R,S.oo))-3*M*q**2/(4*R**2))==0,'slab constant')
check(S.simplify(S.Rational(3,2)*S.integrate(H*r/2,(r,0,R))-3*H*R**2/8)==0,'parity constant')
print(json.dumps({'status':'PASS','axis_rate':str(S.expand(rate)),'h_z_rate':str(hdot),'slab_constant':'3/4','inner_parity_constant':'3/8','scope':'symbolic identities only; analytic proof review pending','native_CORE':'NOT_RUN','universal_regularity':'UNKNOWN'}))
