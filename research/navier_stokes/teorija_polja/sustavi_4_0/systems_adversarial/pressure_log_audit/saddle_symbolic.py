"""Exact Poisson, NS ansatz and signed pressure-work check on the 2π torus."""
import json
from pathlib import Path
import sympy as s
x,y,t,nu,a,A=s.symbols('x y t nu a A',real=True,positive=True)
v=a*s.exp(-nu*t)
u=s.Matrix([v*s.sin(y),v*s.sin(x),A*s.Function('w')(x,y,t)])
p=v**2*s.cos(x)*s.cos(y)
c=s.Matrix([sum(u[j]*s.diff(u[i],z) for j,z in enumerate([x,y])) for i in range(3)])
assert s.simplify(c[0]+s.diff(p,x))==0
assert s.simplify(c[1]+s.diff(p,y))==0
assert s.simplify(-s.diff(p,x,2)-s.diff(p,y,2)-sum(s.diff(u[i],z)*s.diff(u[j],v2) for i,v2 in enumerate([x,y]) for j,z in enumerate([x,y])))==0
w=s.cos(x)-s.cos(x+y)
f=s.sin(x)*s.sin(y)*(s.cos(x)+s.cos(y))
mean=lambda F:s.integrate(s.integrate(s.expand_trig(F),(x,-s.pi,s.pi)),(y,-s.pi,s.pi))/(4*s.pi**2)
J=s.simplify(mean(w**2*f))
Z=s.simplify((a*a+ A*A*mean(s.diff(w,x)**2+s.diff(w,y)**2))/2)
assert J==s.Rational(1,8) and Z==a*a/2+3*A*A/4
out={'horizontal_momentum':'PASS','poisson':'PASS','instantaneous_J':'a^3*A^2/8',
     'initial_Z':str(Z),'vertical_equation':'w_t + v(sin(y) w_x + sin(x) w_y) = nu Delta w',
     'note':'periodic mean; exact at t=0; this is not a finite-record verification'}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
