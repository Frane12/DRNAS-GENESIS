"""LOCK21: exact annular energy transport first variations and scaling checks."""
import sympy as s
from fractions import Fraction as F
import json
from random import Random
r,c,z=s.symbols('r c z',real=True)
P2=(3*c*c-1)/2
assert s.integrate(P2,(c,-1,1))==0
assert s.integrate(P2**2,(c,-1,1))==s.Rational(2,5)
assert s.integrate(c*c*(1-c*c),(c,-1,1))==s.Rational(4,15)
x=r-2
chi=1-10*x**3+15*x**4-6*x**5
assert s.factor(s.diff(chi,r))==-30*(r-3)**2*(r-2)**2
for end,val in [(2,1),(3,0)]:
 assert chi.subs(r,end)==val
 for j in (1,2):assert s.diff(chi,r,j).subs(r,end)==0
# Integrate exact polynomials by their coefficients, avoiding quadrature.
def integ(p,a,b):
 return sum(v*(s.Integer(b)**(k+1)-s.Integer(a)**(k+1))/(k+1) for (k,),v in s.Poly(s.expand(p),r).terms())
rows=[]
for k in range(3,9):
 f=(1-r*r/16)**k
 g=s.expand(f*f)
 J=s.integrate(s.expand(r**4*g),r)
 assert J.subs(r,0)==0
 p2=s.cancel(-s.Rational(2,3)*J/r**3)
 assert s.expand(s.diff(p2,r,2)+2*s.diff(p2,r)/r-6*p2/r**2+s.Rational(2,3)*r*s.diff(g,r))==0
 B2=s.expand(p2-r*r*g/3)
 # Surface flux first variation, divided by pi.
 flux=s.Rational(8,5)*integ(s.diff(chi,r)*r**3*f*B2,2,3)
 # Independently integrate momentum work using radial and polar gradients.
 work=s.Rational(-8,5)*(integ(r**2*(r*f*s.diff(B2,r)+(3*f+r*s.diff(f,r))*B2),0,2)+integ(chi*r**2*(r*f*s.diff(B2,r)+(3*f+r*s.diff(f,r))*B2),2,3))
 assert flux==work and flux>0
 rows.append({'profile_k':k,'first_variation_over_pi':str(flux),'approx':float(flux)})
# Full divergence and orthogonality of polynomial perturbation (one nontrivial profile).
x,y,z=s.symbols('x y z',real=True); X=(x,y,z)
f=(1-(x*x+y*y+z*z)/16)**3
w=s.Matrix([-y*f,x*f,0]); A=z*w
d=s.Matrix([s.diff(A[2],y)-s.diff(A[1],z),s.diff(A[0],z)-s.diff(A[2],x),s.diff(A[1],x)-s.diff(A[0],y)])
assert s.expand(s.trace(w.jacobian(X)))==0
assert s.expand(s.trace(d.jacobian(X)))==0
assert s.expand(w.dot(d))==0
assert s.expand(d.dot(s.Matrix(X))-f*(2*z*z-x*x-y*y))==0
assert s.expand(s.trace((w.jacobian(X)*d+d.jacobian(X)*w).jacobian(X)))==0
# Exact fractional powers via epsilon=q^20; M=m^5. Remote term epsilon^(13/10) M^(2/5).
rng=Random(2105)
for i in range(512):
 q=F(rng.randint(1,9),rng.randint(10,30)); m=F(rng.randint(1,30),rng.randint(1,30)); a=F(rng.randint(1,9),rng.randint(1,9))
 eps=q**20; M=m**5; G=a**4/eps
 assert q**15 * (a/q**5)**3 == a**3 # eps^(3/4) G^(3/4)
 assert (q**26*m**2)**10==eps**13*M**4
 # Example epsilon=q^20, mu=q^40, kappa=1, D_shell=epsilon^-1.
 mu=q**40; Ds=1/eps; loss=mu*Ds
 assert loss==eps and loss<1
 # Re * epsilon^(2/5) = q^-32 (diverges as q->0).
 assert q**8/mu==q**-32
print(json.dumps({'exact_radial_flux_profiles':rows,'pressure_cross_source':'PASS','pressure_ode_and_independent_momentum_work':'PASS','cutoff_matching_orders':[0,1,2],'rational_exponent_cases':512,'scope':'initial-state first variations and exact algebra; no NS time trajectory or full theorem verification','universal_regularity':'UNKNOWN'},indent=2))
