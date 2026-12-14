"""Exact checks for the two-balance obstruction, plus the marker constants.
The curve of fields checked here is NOT a Navier-Stokes solution.
"""
from pathlib import Path
import sympy as sp
import json
from fractions import Fraction as R
import math
a,l,nu,e,y,x,p=sp.symbols('a l nu e y x p',positive=True)
d=nu*y/e
astar=nu*(x+y**2/(2*e))/p
g=p*(a-astar)/y
da=a*g*l**2/2
dl=l*(g+d)*l**2
def dt(z):return sp.factor(da*sp.diff(z,a)+dl*sp.diff(z,l))
E=e*a**2/l;Y=y*a**2*l;X=x*a**2*l**3;P=p*a**3*l**3
assert sp.factor(dt(E)+nu*Y)==0
assert sp.factor(dt(Y)-2*(P-nu*X))==0
exponent=2*d*y/(p*astar)
log_L=2*sp.log(a)+exponent*(sp.log(a-astar)-sp.log(a))
assert sp.factor(sp.diff(log_L,a)*da-dl/l)==0
assert sp.factor(dt(a*l*l)/(a*l*l)-(sp.Rational(5,2)*g+2*d)*l**2)==0
A=(X**3/Y)**sp.Rational(1,4)
assert sp.factor(A-a*l**2*(x**3/y)**sp.Rational(1,4))==0
# For a full 6/5 moment the factor is a^(6/5) l^(-3/5).
assert sp.simplify(sp.powsimp(A**sp.Rational(4,5)/Y*a**sp.Rational(6,5)*l**sp.Rational(-3,5)))==x**sp.Rational(3,5)/y**sp.Rational(6,5)
# Independent Gaussian moments for v = -u of gauss06.
r,s,t=sp.symbols('r s t',real=True)
q=r**2+s**2
coords=[r,s,t];origin={r:0,s:0,t:0}
f=sp.exp(-q-t*t)
v=f*sp.Matrix([s+r*(1-2*t**2)/4,-r+s*(1-2*t**2)/4,-t*(1-q)/2])
D=v.jacobian(coords)
w=sp.Matrix([D[2,1]-D[1,2],D[0,2]-D[2,0],D[1,0]-D[0,1]])
assert sp.simplify(sp.trace(D))==0 and v.subs(origin)==sp.zeros(3,1)
assert w.subs(origin)==sp.Matrix([0,0,-2]) and D[2,2].subs(origin)==-sp.Rational(1,2)
assert sum((w.diff(z,2) for z in coords),sp.zeros(3,1)).subs(origin)==sp.Matrix([0,0,20])
def integrate(z,n):
    poly=sp.Poly(sp.expand(z/f**n),*coords)
    return sp.factor(sum(c*sp.prod(sp.factorial2(k-1)/(2*sp.Integer(n))**(k//2) if k%2==0 else 0
         for k in indices) for indices,c in poly.terms())*(sp.pi/n)**sp.Rational(3,2))
vals={e:integrate(v.dot(v)/2,2),y:integrate(w.dot(w),2),x:integrate(sum(b*b for b in w.jacobian(coords)),2),p:integrate(w.dot(D*w),3)}
assert vals[p]==(sp.pi/3)**sp.Rational(3,2)/54 and all(z>0 for z in vals.values())
cert={'moments':{str(k):str(z) for k,z in vals.items()},'threshold_over_nu':float((astar/nu).subs(vals)),
      'P_over_YX_3_4':float((p/(y*x)**sp.Rational(3,4)).subs(vals)),'power':float(exponent.subs(vals)),
      'exact_energy_and_enstrophy':True,'NS_solution':False,'reason':'Opposite vorticity log rate at the origin.'}
# For H <= 1/8: sqrt(2H) <= 1/2, 2H <= 1/4, log(2)<3/4, 1-exp(-1)>3/5.
# The strict gaps follow e.g. from 1+1+1/2+1/6>5/2 and 1+3/4+(3/4)^2/2>2.
assert R(3,5)-R(1,4)>R(1,3)
for i in range(1001):
    J=R(i,20);delta=1/(8*(1+J))
    assert delta*(2*J+R(1,2)+R(1,4)+R(3,4))<=R(1,4)
cert['lower_marker_volume_fraction_strict']=str(R(3,5)-R(1,4))
cert['sample_J_count']=1001
Path('balance08.json').write_text(json.dumps(cert,indent=2,allow_nan=False)+'\n')
print(cert)
