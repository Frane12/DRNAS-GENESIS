import sympy as s
import json
from pathlib import Path
a,m,l,k=s.symbols('a m l k', positive=True)
v=s.symbols('v'); P=l*a**3-k*a+m
E=P/a; acc=l*a-m/(2*a**2)
K=12*((acc/a)**2+((E+k)/a**2)**2)
x=s.symbols('x', nonnegative=True)
checks={
'energy_derivative_matches_acceleration':s.simplify(s.diff(E,a)-2*acc)==0,
'dust_conservation':s.simplify(s.diff(3*m/a**3,a)*v+3*v/a*(3*m/a**3))==0,
'curvature_formula':s.simplify(K-(24*l**2+12*l*m/a**3+15*m**2/a**6))==0,
'curvature_monotone_in_density':s.diff(24*l**2+12*l*x+15*x*x,x)==12*l+30*x,
'curvature_bound_at_2lambda':s.simplify((24*l**2+12*l*x+15*x*x).subs(x,2*l)-108*l*l)==0,
'cubic_minimum_discriminant':s.simplify(4*(k/(3*l))**3*l*l-4*k**3/(27*l))==0,
'positive_acceleration_iff_SEC_negative':s.simplify(6*acc/a+(3*m/a**3-6*l))==0,
}
assert all(checks.values()),checks
Path('constraint_symbolic_results.json').write_text(json.dumps(checks,indent=2));print(checks)
