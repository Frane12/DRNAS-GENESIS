import sympy as s
from fractions import Fraction as F
r,tau,nu=s.symbols('r tau nu',positive=True)
phi=s.erf(r/(2*s.sqrt(nu*tau)))/r
assert s.simplify(-s.diff(phi,tau)+nu*(s.diff(phi,r,2)+2*s.diff(phi,r)/r))==0
z=s.symbols('z',positive=True)
assert s.simplify(s.diff(s.erf(z)-2*z*s.exp(-z*z)/s.sqrt(s.pi),z)-4*z*z*s.exp(-z*z)/s.sqrt(s.pi))==0
x,y,zz=s.symbols('x y zz',real=True)
X=(x,y,zz); rr=x*x+y*y+zz*zz
w=s.exp(-rr)*s.Matrix([-y,x,0]); J=w.jacobian(X)
assert s.simplify(s.trace(J))==0
assert s.simplify(sum(J[i,j]**2 for i in range(3) for j in range(3))-s.exp(-2*rr)*(2-4*(x*x+y*y)+4*rr*(x*x+y*y)))==0
def gaussian(poly):
    p=s.Poly(s.expand(poly),*X)
    total=0
    for powers,c in p.terms():
        if any(k%2 for k in powers): continue
        total+=c*s.prod(s.factorial2(k-1)/4**(k//2) for k in powers)
    return s.simplify(total*(s.pi/2)**s.Rational(3,2))
E=gaussian(x*x+y*y)/2
D=gaussian(2-4*(x*x+y*y)+4*rr*(x*x+y*y))
assert s.simplify(E-(s.pi/2)**s.Rational(3,2)/4)==0
assert s.simplify(D-10*E)==0
assert s.simplify(w.dot(s.Matrix(X)))==0
h=4*s.pi*r*r*s.exp(-2*r*r)*(2+s.Rational(8,3)*(r**4-r**2))
assert s.simplify(s.integrate(h/r,(r,0,s.oo))-2*s.pi)==0
a=1/s.sqrt(20)
plateau=s.simplify((s.sqrt(20)*s.integrate(h,(r,0,a))+s.integrate(h/r,(r,a,s.oo)))/10)
assert 0<float(plateau.evalf())<float(s.pi/5)
for j in range(1,257):
    R0=F(j+7,j+1); rho=R0*F(j,2*j+1); mid=(R0+rho)/2
    assert 1/rho-1/R0==(1/rho-1/mid)+(1/mid-1/R0)
for j in range(1,257):
    D0=F(j+1,j+2); d1=D0*F(j%13+1,15); d2=d1*F(j%11+1,13)
    delta0=1-2*d1/D0; delta1=1-2*d2/d1
    assert (1-delta0)*(1-delta1)==4*d2/D0
print('E_w =',E,' D_w =',D,' D/E =',s.simplify(D/E))
print('plateau (unit A) =',plateau, 'approx',plateau.evalf(16))
print('PASS: 8 exact symbolic identities, 1 evaluated plateau diagnostic, 512 rational ledger fixtures')
