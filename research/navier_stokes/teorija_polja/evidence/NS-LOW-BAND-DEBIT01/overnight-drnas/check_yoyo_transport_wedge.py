"""Exact symbolic checks for the pressure far-input wedge and low-transport scaling.
These are algebraic checks, not a proof of universal regularity."""
from sympy import symbols, Rational as R, simplify, integrate, pi
checks={}
def eq(name,l,r):
    checks[name]=simplify(l-r)==0
    assert checks[name], name
l,p,r=symbols('Lambda p r',positive=True)
# Directional pressure angular integral and velocity bound
th=symbols('theta', real=True)
from sympy import sin, cos
eq("directional angular integral",2*pi*integrate(cos(th)**2*sin(th),(th,0,pi)),4*pi/3)
eq("velocity-output pressure coefficient",(R(1,1)/(2*pi)**3)*(4*pi/3)*R(1,5),1/(30*pi**2))
eq("far-wedge endpoint radial moment",integrate(r**4,(r,l,l*(p/l)**R(2,5))),(l**3*p**2-l**5)/5)
eq("wedge coefficient",R(1,1)/(6*pi**2)*R(1,5),1/(30*pi**2))
# Cutoff exponent and real K rate.
eq("velocity cutoff M power",R(4,3)-R(4,3),0)
eq("velocity cutoff Z power",R(2,3)+R(1,3),1)
eq("velocity cutoff advancing record growth",(R(4,3)+R(2,3))/5,R(2,5))
eq("h times low Lipschitz cutoff",-R(4,7)+R(8,35)*R(5,2),0)
eq("scaled cutoff exponent",-R(2,7)+R(8,35),-R(2,35))
eq("weighted delay initial term",-2+R(4,7),-R(10,7))
eq("weighted overlapping delay windows",-2+R(8,7),-R(6,7))
eq("large gradient low output",7*R(2,7),2)
eq("large Laplace-curl low output",9*R(2,7),R(18,7))
eq("pressure delay Holder reciprocals",R(1,3)+R(1,6)+R(1,12)+R(5,12),1)
eq("reference Fourier g2 interpolation power",R(2,7)*2*R(7,2),2)
eq("reference Fourier g3 interpolation power",R(2,7)*2*R(9,2),R(18,7))
print(f"{len(checks)}/{len(checks)} exact symbolic identities passed; recent HH response still open.")
for name in checks: print("PASS",name)
