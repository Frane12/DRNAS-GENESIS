"""LOCK16: exact initial-state and scaling controls, not a PDE solver."""
import sympy as s
from fractions import Fraction as F
import json
x,y,z=s.symbols('x y z',real=True); X=s.Matrix([x,y,z]); r2=X.dot(X); f=s.exp(-r2)
w=f*s.Matrix([-y,x,0]); d=f*s.Matrix([x*(2*z*z-1),y*(2*z*z-1),2*z*(1-x*x-y*y)])
lap=lambda u:s.Matrix([sum(s.diff(a,c,2) for c in X) for a in u])
adv=lambda u:u.jacobian([x,y,z])*X
zero=lambda v:all(s.simplify(a)==0 for a in v)
assert s.simplify(s.trace(w.jacobian([x,y,z])))==0
assert s.simplify(s.trace(d.jacobian([x,y,z])))==0
assert s.simplify(w.dot(d))==0
assert zero(lap(w)+8*w+2*adv(w))
assert zero(lap(d)+12*d+2*adv(d))
assert s.simplify(s.trace((w.jacobian([x,y,z])*d+d.jacobian([x,y,z])*w).jacobian([x,y,z])))==0
# Exact independent angular integral for the pressure-work first variation.
r,c,A,B=s.symbols('r c A B',real=True)
expr=(3*c*c-1)*(A*(1-c*c)+B*(3*c*c-1))+2*B*(2*r*r-3)*c*c*(1-c*c)
assert s.simplify(s.integrate(expr*s.sqrt(1-c*c),(c,-1,1))-s.pi*(-3*A+(4*r*r-1)*B)/16)==0
rp=s.symbols('rp',positive=True)
P1=s.pi**2/4*s.integrate(rp**5*s.exp(-4*rp**2),(rp,0,s.oo))
assert P1==s.pi**2/256
# Cylindrical Gaussian dissipation and cubic norm; integrate polynomial Gaussian moments.
rho=s.symbols('rho',nonnegative=True)
m=rho*s.exp(-rho*rho-z*z)
D=s.simplify(2*s.pi*s.integrate(s.integrate(s.expand(2*rho*m*(s.diff(m,rho)**2+s.diff(m,z)**2)+m**3/rho),(z,-s.oo,s.oo)),(rho,0,s.oo)))
W=s.simplify(2*s.pi*s.integrate(s.integrate(rho*m**3,(z,-s.oo,s.oo)),(rho,0,s.oo)))
assert D==s.pi**2/6 and W==s.pi**2/36
# For heat flow a=1+4s: P(a)=a^-7 P(eps/a), first heat derivative is -32 P1 eps+o(eps).
a,eps=s.symbols('a eps',positive=True)
assert s.diff(a**-7*(eps/a)*P1,a).subs(a,1)*4==-32*P1*eps
assert s.diff(a**(-s.Rational(11,2))*D,a).subs(a,1)*4==-22*D
# LOCK14 bound |P'_w| <= (5*pi^2/8) R <= pi^2/216, R=int t^4/(3+2t^2)^3 dt <=1/135.
t=s.symbols('t',nonnegative=True)
assert s.integrate(t**4/27,(t,0,1))==s.Rational(1,135)
# Pressure cancellation and actual heat renewal, exact scales R=1/n^2 and A=n.
# P scales A^4 R^2; heat derivative scales A^4. Negative copy changes both signs.
rows=[]
for n in range(2,130):
 R=F(1,n*n); amp=F(n)
 assert amp**4*R**2==1
 assert amp**4>1
 # choose Gaussian dissipative component R=n^-3, A=n, nu=1.
 R2=F(1,n**3); assert amp**3*R2==1
 lower=22*F(1,6)*amp**3/R2-F(1,216)*amp**5*R2
 assert lower>0
 if n in [2,4,8,16,32,64,128]:rows.append({'n':n,'pressure_heat_recharge_multiplier':str(amp**4-1),'dissipative_loss_over_pi_squared':'1/6','net_growth_derivative_lower_over_pi_squared':str(lower)})
print(json.dumps({'P_first_variation':str(P1),'heat_P_first_variation':str(-32*P1),'D_w':str(D),'W_w':str(W),'heat_D_derivative':str(-22*D),'scaling_cases':128,'selected_scaling_rows':rows,'scope':'symbolic initial Gaussian identities and rational scaling; no NS time trajectory or finite-separation certificate','native_CORE':'NOT_RUN','universal_regularity':'UNKNOWN'},indent=2))
