#!/usr/bin/env python3
"""Independent algebraic replay of signed determinant and axial shape factors."""
import json
from fractions import Fraction as F
import sympy as sp

x,y,z=sp.symbols('x y z',real=True)
xyz=(x,y,z)
r=sp.Matrix(xyz)
def curl(v):
    return sp.Matrix([sp.diff(v[2],y)-sp.diff(v[1],z),sp.diff(v[0],z)-sp.diff(v[2],x),sp.diff(v[1],x)-sp.diff(v[0],y)])
def curlg(v):
    return (curl(v)-2*r.cross(sp.Matrix(v))).applyfunc(sp.expand)
def diff_g(v):
    return (v.jacobian(xyz)-2*v*r.T).applyfunc(sp.expand)
def moment(poly, coeff):
    p=sp.Poly(sp.expand(poly),*xyz)
    acc=0
    for powers,c in p.terms():
        if any(n%2 for n in powers): continue
        acc+=c*sp.prod(sp.factorial2(n-1)/sp.Integer(2*coeff)**(n//2) for n in powers)
    return sp.simplify(acc)
def test(potential):
    U=curlg(sp.Matrix(potential)); A=diff_g(U); S=(A+A.T)/2; W=curlg(U)
    assert sp.expand(sp.trace(A))==0
    a=moment((W.T*S*W)[0],3); b=moment(S.det(method="domain-ge"),3)
    assert a!=0 and a+4*b==0
    return [str(a),str(b)]
results=[test(f) for f in [(x*z+y,y*z,x*y+x),(2*x*z+y,y*z,x*y+x),(x*z+y,2*y*z,x*y+x),(x*z+2*y,y*z,x*y-x),(x*z+y,y*z,2*x*y+x),(x*z-y,y*z,x*y+x)]]
cases=balanced=0
for l1 in range(-24,1):
    for l2 in range(l1,25):
        l3=-l1-l2
        if l3<l2 or l3>24: continue
        norm=l1*l1+l2*l2+l3*l3
        if norm==0: continue
        det=l1*l2*l3
        mu=F(max(0,-2*det),norm)
        assert 0<=mu<=max(l2,0)
        if l2>0:
            ratio=F(l2,l3)
            assert mu==l2*(1+ratio)/(1+ratio+ratio*ratio)
            assert F(2,3)*l2<=mu<=l2
            for d in [F(1,4),F(1,2),F(3,4),F(1)]:
                if ratio>=d:
                    assert mu<=(1+d)/(1+d+d*d)*l2
                    balanced+=1
        else: assert mu==0
        assert -4*det==2*mu*norm-4*max(0,det)
        cases+=1
assert cases==312 and balanced==199 and F(1,F(2,3)**2)==F(9,4)
print(json.dumps({'status':'PASS','gaussian_integrals_normalized':results,'eigenvalue_triples':cases,'balanced_ratio_checks':balanced,'equal_positive_axis_threshold':'9/4','scope':'exact algebraic checks only; no NS time integration','native_CORE':'NOT_RUN','independent_continuum_review':'PENDING','universal_regularity':'UNKNOWN'}))
