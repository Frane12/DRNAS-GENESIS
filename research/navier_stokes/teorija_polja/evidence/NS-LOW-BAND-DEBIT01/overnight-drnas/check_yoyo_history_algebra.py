"""Exact algebra/exponent audit only; not a PDE solver or regularity certificate."""
from sympy import symbols, sqrt, Rational as R, simplify, gamma, pi, integrate, oo, exp
x,y,d,e = symbols("x y d e", real=True)
checks = {}
def eq(name,l,r):
    checks[name] = simplify(l-r)==0
    assert checks[name], name
eq("angle square", R(1,2)*x*x+32*y*y-8*x*y, R(1,2)*(x-8*y)**2)
eq("delay gradient Young square", x*x/16+8*y*y-sqrt(2)*x*y, (x/4-2*sqrt(2)*y)**2)
eq("combined derivative Cauchy", 4*(3*d*d+e*e)-(3*d+e)**2, 3*(d-e)**2)
eq("delta omega Young square", x*x/16+R(400,9)*y*y-R(10,3)*x*y,(x/4-R(20,3)*y)**2)
eq("real remaining stock",R(1,6)-R(1,16)-R(1,16),R(1,24))
eq("real remaining angle",1-R(1,2),R(1,2))
eq("g2 delayed scaling", R(4,7)*R(9,2),R(18,7))
eq("g delayed scaling", R(4,7)*R(7,2),2)
eq("g low scaling",R(2,7)*7,2)
eq("g2 low scaling",R(2,7)*9,R(18,7))
eq("weighted delayed D scaling",-4+2+R(4,7),-R(10,7))
eq("all phase B clock M exponent", -R(4,3)*R(3,4)-R(4,3)*R(1,4),-R(4,3))
eq("all phase B clock Z exponent",-R(2,3)*R(3,4)+R(7,3)*R(1,4),R(1,12))
eq("M^-2 comparison", -2+R(4,3),-R(2,3))
eq("delay pressure: extract AD M power",-R(4,3)+R(4,9),-R(8,9))
eq("delay pressure: extract AD Z power",R(2,9)-R(1,6),R(1,18))
eq("delay pressure: M and Z bound",-R(8,9)+R(1,18),-R(5,6))
eq("time Holder",R(1,3)+R(1,6)+R(1,2),1)
a=symbols('a',positive=True)
r=symbols('r',positive=True)
for m in (2,3):
    eq(f"heat Gaussian radial m={m}",4*pi*integrate(r**(2*m+2)*exp(-a*r*r),(r,0,oo)),2*pi*gamma(m+R(3,2))*a**(-m-R(3,2)))
print(f"{len(checks)}/{len(checks)} exact symbolic identities passed.")
for c in checks: print("PASS",c)
print("Scope: checks algebra only. The analytic note contains the full estimates; recent nonlinear forcing interactions remain open.")
