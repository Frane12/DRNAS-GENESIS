#!/usr/bin/env python3
"""Exact identity and finite arithmetic replay, not a continuum theorem checker."""
from fractions import Fraction as Q
from itertools import product
import json
import sympy as S


def need(ok, label):
    if not ok:
        raise AssertionError(label)


def main():
    t = S.symbols('t', real=True)
    r, R = S.symbols('r R', positive=True)
    angular = 2*S.pi*S.integrate(t*t*(1-t*t), (t,-1,1))
    need(angular == 8*S.pi/15, 'angular factor')
    near = S.simplify((3/(4*S.pi))**2*angular*S.integrate(1,(r,0,R)))
    far = S.simplify((3/(4*S.pi))**2*angular*S.integrate(r**-4,(r,R,S.oo)))
    need(S.simplify(near-3*R/(10*S.pi))==0, 'near factor squared')
    need(S.simplify(far-1/(10*S.pi*R**3))==0, 'far factor squared')
    f,d,v = S.symbols('f d v',real=True)
    # v = sin^2(theta); d = r f'(r). Squared vorticity divided by a^2.
    need(S.expand((2*f+d*v)**2+d*d*v*(1-v)-(4*f*f*(1-v)+(2*f+d)**2*v))==0,'radial swirl identity')
    x,y,z,a,s,nu=S.symbols('x y z a s nu',real=True)
    xyz=(x,y,z)
    u=S.Matrix([-a*y-s*x/2,a*x-s*y/2,s*z])
    def curl(q):
        return S.Matrix([S.diff(q[2],y)-S.diff(q[1],z),S.diff(q[0],z)-S.diff(q[2],x),S.diff(q[1],x)-S.diff(q[0],y)])
    w=curl(u)
    need(sum(S.diff(u[i],j) for i,j in enumerate(xyz))==0,'local divergence')
    need(w==S.Matrix([0,0,2*a]),'flat core vorticity')
    lap=w.applyfunc(lambda q:sum(S.diff(q,j,2) for j in xyz))
    need(u.jacobian(xyz)*w-w.jacobian(xyz)*u+nu*lap==S.Matrix([0,0,2*a*s]),'full initial curl derivative')
    V=S.Matrix([-s*x/2,-s*y/2,s*z])
    need(all(S.simplify(i)==0 for i in curl(V.cross(S.Matrix(xyz))/3)-V),'compact potential identity')
    count=0
    for i,j,k in product(range(17),repeat=3):
        F=Q(i,16); d=-Q(j,16); v=Q(k,16)
        sq=4*F*F*(1-v)+(2*F+d)**2*v
        need(0<=sq<=4,'radial cutoff maximum')
        if F<1: need(sq<4,'strict exterior maximum')
        count+=1
    # Finite check only: Jhat=J/(10*pi), near bound squared=3*R*Jhat.
    cases=0; exceeded=0
    for i,j,k in product(range(1,17),range(17),range(17)):
        r=Q(i,8); jhat=Q(j,8); D=Q(k,8)
        q=3*r*jhat; gap=D*D-q
        need((gap>=0)==(D*D>=q),'absorption comparison')
        exceeded+=gap<0;cases+=1
    print(json.dumps({'status':'PASS','near_squared':str(near),'far_squared':str(far),'radial_cutoff_fixtures':count,'absorption_fixtures':cases,'nonabsorbed_fixtures':exceeded,'flat_core_initial_growth':'2*a*s','scope':'symbolic identities and finite arithmetic only; no PDE trajectory or native certificate','native_CORE':'NOT_RUN','independent_continuum_review':'PENDING','universal_regularity':'UNKNOWN'}))

if __name__=='__main__': main()
