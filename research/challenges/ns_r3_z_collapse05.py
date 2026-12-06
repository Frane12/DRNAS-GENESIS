#!/usr/bin/env python3
"""Symbolic and rational replay; not a PDE solver or continuum certificate."""
from fractions import Fraction as Q
import json
import sympy as S

x,y,z,h,a=S.symbols('x y z h a', real=True)
xyz=(x,y,z); zero={v:0 for v in xyz}
R=h*h+x*x+y*y+z*z
u=a*S.Matrix([-y,x,0])/R
w=S.Matrix([S.diff(u[2],y)-S.diff(u[1],z),S.diff(u[0],z)-S.diff(u[2],x),S.diff(u[1],x)-S.diff(u[0],y)])
assert S.simplify(sum(S.diff(u[i],v) for i,v in enumerate(xyz)))==0
expected=2*a*S.Matrix([x*z,y*z,h*h+z*z])/R**2
assert all(S.simplify(k)==0 for k in w-expected)
assert S.simplify(sum(S.diff(w[2],v,2) for v in xyz).subs(zero))==-20*a/h**4
assert (u.jacobian(xyz)*w).subs(zero).applyfunc(S.simplify)==S.zeros(3,1)
assert u.subs(zero)==S.zeros(3,1)
assert w.subs(zero).applyfunc(S.simplify)==S.Matrix([0,0,2*a/h**2])
# Test the rational pointwise annular lower bounds for the explicit halo.
cases=0
for i in range(65):
    q=Q(i,64) # h^2/r^2
    for j in range(16,65):
        v=Q(j,64) # squared directional cosine (or sine)
        assert 2*(q+v)/(1+q)**2>=Q(1,8)
        assert v/(1+q)**2>=Q(1,16)
        cases+=1
# Heat kernel scaling and optimization: R=(U/Lambda)^(2/5).
for p,expected_power in [(Q(1),Q(1)),(Q(6,5),Q(1,2))]:
    beta=Q(1,2)+Q(3,2)*(1-1/p)
    assert beta<1 and 2*(1-beta)==expected_power
# u3 low smoothing and bounded-amplitude residual interpolation powers.
assert (1-Q(1,5),Q(1,5))==(Q(4,5),Q(1,5))
assert (Q(2,3)+Q(2,15),Q(1,3)-Q(2,15))==(Q(4,5),Q(1,5))
assert (Q(4,15),Q(1,3)-Q(4,15))==(Q(4,15),Q(1,15))
print(json.dumps({'status':'PASS','annular_rational_pairs':cases,'annular_inequalities':2*cases,'curl_at_origin':'2*a/h^2','laplace_curl_at_origin':'-20*a/h^4','stretch_at_origin':0,'scope':'symbolic identities and finite arithmetic only','native_CORE':'NOT_RUN','independent_continuum_review':'PENDING','universal_regularity':'UNKNOWN'}))
