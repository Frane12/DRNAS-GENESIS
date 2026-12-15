"""Independent physical-space curl moments and rational product-restart checks."""
from fractions import Fraction as F
from math import isqrt, factorial
from itertools import product
import json
from pathlib import Path
import sympy as s

x=s.Matrix(s.symbols('x y z'))
centers=[s.Matrix([0,0,0]),s.Matrix([1,0,0]),s.Matrix([0,1,1])]
var=[s.Integer(1),s.Integer(1),s.Rational(9,4)]
axes=[s.eye(3)[:,i] for i in range(3)]
vel=[]; vort=[]
for i in range(3):
    r=x-centers[i]; v=var[i]; a=axes[i]
    vel.append(-r.cross(a)/v)
    vort.append(r*r.dot(a)/v**2+a*(2/v-r.dot(r)/v**2))
    assert s.simplify(sum(s.diff(vel[i][k],x[k])-r[k]*vel[i][k]/v for k in range(3)))==0

def moment(poly,i,j):
    vi,vj=var[i],var[j]; vv=vi*vj/(vi+vj)
    mu=(vj*centers[i]+vi*centers[j])/(vi+vj)
    p=s.Poly(s.expand(poly.subs(dict(zip(x,x+mu)),simultaneous=True)),*list(x))
    total=0
    for powers,c in p.terms():
        if any(k%2 for k in powers): continue
        total+=c*s.prod(s.factorial2(k-1)*vv**(k//2) if k else 1 for k in powers)
    return s.simplify(total*(2*s.pi*vv)**s.Rational(3,2)*s.exp(-(centers[i]-centers[j]).dot(centers[i]-centers[j])/(2*(vi+vj))))

U=sum(moment(vel[i].dot(vel[j]),i,j) for i,j in product(range(3),repeat=2))
G=sum(moment(vort[i].dot(vort[j]),i,j) for i,j in product(range(3),repeat=2))
D=s.Rational(13,4); B=2*s.Rational(3,2)**3*(2*s.pi/D)**s.Rational(3,2)*s.exp(-3/(2*D))/D**2
assert s.simplify(U-s.Rational(7,2)*s.pi**s.Rational(3,2)-B)==0
assert s.simplify(G-s.Rational(20,3)*s.pi**s.Rational(3,2)-(7/D-3/D**2)*B)==0

def sqrt_up(q,den=10**18):
    n=isqrt(q.numerator*den**2//q.denominator)
    if F(n,den)**2<q:n+=1
    assert F(n,den)**2>=q
    return F(n,den)

lo,hi=F(333,106),F(355,113); d=F(13,4); a=F(1,5); nu=F(2,25)
z=F(3)/(2*d); assert 0<z<1
exp_upper=sum((-z)**k/F(factorial(k)) for k in range(19))
b=2*a*a*F(3,2)**3*(2*hi/d)*sqrt_up(2*hi/d)*exp_upper/d**2
u0=F(7,2)*a*a*hi*sqrt_up(hi)+b
g0=F(20,3)*a*a*hi*sqrt_up(hi)+(7/d-3/d**2)*b
w0=u0*g0
cases=[]
for name,threshold,r in [('Miller_2020',27648*lo**4*nu**4,F(2)),('DRNAS_SYNTHESIS49',691200*lo**2*nu**4,F(283,100))]:
    ratio=(1+r)**4*w0/threshold
    assert ratio<1
    cases.append(dict(name=name,relative_error=str(r),upper_product_ratio=float(ratio),base_ratio=float(w0/threshold),threshold_lower=float(threshold),amplitude_equivalent=float(a*(1+r)),strict=True))
# Rational polynomial proof regression: q=z^4>=1, (q+1)/q^(3/4) minimum 4/3^(3/4).
# Raise to the fourth power: 27(q+1)^4-256q^3=(q-3)^2*(27q^2+14q+3).
q=s.symbols('q'); assert s.expand(27*(q+1)**4-256*q**3-(q-3)**2*(27*q**2+14*q+3))==0
for n in range(1,1001):
    qv=F(n,37)+1
    assert 27*(qv+1)**4-256*qv**3>=0
# Exact rational per-panel restart test: if B^2(h+delta)^2<Wc, no hit forces g>delta.
# Test implication on positive rational grids without roots; not a PDE trajectory.
count=0
for bv,hv,dv,gv in product([F(1,2),F(1),F(2)],[F(0),F(1,4),F(1)],[F(0),F(1,3),F(1)],[F(0),F(1,4),F(1,3),F(1),F(2)]):
    if gv<=dv:
        assert bv*bv*(hv+gv)**2<=bv*bv*(hv+dv)**2
        count+=1
out=dict(scope='exact physical Gaussian moments and rational scalar regressions; no DNS or full residual certificate',symbolic_moment_defects=[0,0],gaussian_pairs=9,solenoidal_checks=3,U_upper=float(u0),G_upper=float(g0),U_exact_upper=str(u0),G_exact_upper=str(g0),cases=cases,product_polynomial_checks=1000,panel_implications=count,global_R3='OPEN')
Path('result.json').write_text(json.dumps(out,indent=2)+'\n')
print('PRODUCT_WINDOW_FINAL',json.dumps(out,separators=(',',':')))
