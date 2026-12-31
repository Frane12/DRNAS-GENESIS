"""Exact invariant, angular moment, heat-profile checks. Enclosures with mpmath.iv."""
import sympy as s
from mpmath import iv
import json
from pathlib import Path
a,v1,v2,h1,h2,z,k,l,lam=s.symbols('a v1 v2 h1 h2 z k l lam', real=True)
v=s.Matrix([v1,v2]);h=s.Matrix([h1,h2]);M=s.Matrix([[z,k],[l,-a-z]])
A=s.Matrix([[a,v1,v2],[h1,z,k],[h2,l,-a-z]])
An=A[:,0];Atn=A.T[:,0]
F=lambda M: s.trace(M.T*M)
tracefree=(M+M.T)/2+a*s.eye(2)/2
skew=(M-M.T)/2
D=F(A)+Atn.dot(Atn)
weighted_null=s.trace(A*A)+An.dot(Atn)
squares=s.Rational(5,2)*(1+lam)*a*a+(2-9*lam**2/4)*v.dot(v)+(h+3*lam*v/2).dot(h+3*lam*v/2)+(1+lam)*F(tracefree)+(1-lam)*F(skew)
assert s.expand(D+lam*weighted_null-squares)==0
assert s.expand((s.Rational(5,2)*(1+lam)*a*a+(2-9*lam**2/4)*v.dot(v)).subs(lam,s.Rational(5,9))-(47*Atn.dot(Atn)+93*a*a)/36)==0
# Angular fourth moment in dimension 3 for independent uniform theta,phi.
ev=[z,k,-z-k];tr2=sum(x*x for x in ev);tr4=sum(x**4 for x in ev)
assert s.expand(2*tr4-tr2**2)==0
assert s.expand((tr2**2+2*tr4)/75-s.Rational(2,75)*tr2**2)==0
# Gaussian heat comparison, general viscosity.
x,y,z,t,L,nu,B=s.symbols('x y z t L nu B',positive=True)
a=1+4*nu*t;b=1+4*nu*t/L**2
f=B*s.exp(-(x*x+y*y)/a-z*z/(L*L*b))/(a*a*s.sqrt(b))
V=s.Matrix([-y*f,x*f,0]);coords=[x,y,z]
assert s.simplify(s.trace(V.jacobian(coords)))==0
for comp in V:
    assert s.simplify(s.diff(comp,t)-nu*sum(s.diff(comp,d,2) for d in coords))==0
q=f*f*a/4
res=V.jacobian(coords)*V-s.Matrix([s.diff(q,d) for d in coords])
assert all(s.simplify(v)==0 for v in res[:2])
assert s.simplify(res[2]-f*f*a*z/(L*L*b))==0
r=s.symbols('r',positive=True)
surf=s.integrate(2*s.pi*r**4*s.exp(-3*r**2),(r,0,s.oo))
height=2*s.integrate(s.exp(-3*z*z/L**2),(z,0,s.oo))
assert s.simplify(surf*height-s.pi**2*L/36)==0
resint=s.pi*a/6 * 2*s.integrate(z**3*s.exp(-6*z*z/(L*L*b)),(z,0,s.oo))
assert s.simplify(B**6/(a**9*L**6*b**6)*resint-s.pi*B**6/(216*a**8*L**2*b**4))==0
assert s.simplify(s.integrate(a**(-s.Rational(8,3)),(t,0,s.oo))-s.Rational(3,20)/nu)==0
# Constants and explicit example enclosures from analytic upper bounds.
iv.dps=35
I=iv.mpf;pi=iv.pi
S=I(2)**(I(2)/3)/(iv.sqrt(3)*pi**(I(2)/3))
C4=4*(1+iv.sqrt(2))**2*(I(2)/75)**(I(1)/4)
P=(I(2)/3)**(I(8)/9)*C4**(I(2)/9)
rho=iv.sqrt(47*93)/18
R=2*rho/(3*S*P);Q=I(12)/(I(25)**(I(1)/3))
assert R>I('4.99219') and R<I('4.99220')
out=dict(S=str(S),C4=str(C4),P=str(P),rho=str(rho),R=str(R),Q=str(Q),examples=[])
for eta,L,d in [(1,1000,'.4'),(2,125,'.01'),(2,1000,'.03'),(1,4000000,'.4'),(10,10**18,'0')]:
    E=iv.exp((1+2*Q)*eta/4)
    V=eta*(pi**2*L/36)**(I(1)/3)
    residual=(1+Q)*pi**(I(1)/3)*eta**2/(40*I(L)**(I(2)/3))
    Y=E*(I(d)+residual)
    assert Y<R and V-I(d)>R
    out['examples'].append(dict(amplitude=eta,L=L,radius=d,Y_over_nu=str(Y),norm_lower_over_nu=str(V-I(d)),integral_upper=str(residual)))
Path('certificate.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
