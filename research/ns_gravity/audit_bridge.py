"""NS-GRAV-06 reference; local mathematical/numerical audit, not NHC."""
import numpy as np
import sympy as S
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erfcx

C = np.sqrt(np.pi/2)
M = lambda v: np.exp(-v*v/2)/np.sqrt(2*np.pi)

def shear(K):
    if not 0 < K < C:
        raise ValueError('isolated shear branch requires 0<K<sqrt(pi/2)')
    a = brentq(lambda a:C/K*erfcx(a/(np.sqrt(2)*K))-1,0,1,xtol=1e-14)
    return a-1

def jeans(k):
    if not 0 < k < 1:
        raise ValueError('positive growth branch requires 0<k<1')
    z = brentq(lambda z:1-z*C*erfcx(z/np.sqrt(2))-k*k,0,2/k,xtol=1e-13)
    return k*z

def check(ok,msg):
    if not ok: raise RuntimeError(msg)

z=S.symbols('z'); c=S.symbols('c1:5')
a=1+sum(c[i-1]*z**i for i in range(1,5))
p=S.Poly(S.expand(sum((-1)**n*S.factorial2(2*n-1)*z**n*S.series(a**(-2*n-1),z,0,5-n).removeO() for n in range(5))-1),z)
sol={}
for i in range(1,5): sol[c[i-1]]=S.solve(p.nth(i).subs(sol),c[i-1])[0]
check(list(sol.values())==[-1,1,-4,27],'BGK expansion')
k=S.symbols('k',real=True)
A2=S.Matrix([[0,-k],[k,-1]])
A3=S.Matrix([[0,-k,0],[k,-1,-k],[0,2*k,-1]])
for A,W,Q in [(A2,S.eye(2),S.diag(0,2)),(A3,S.diag(1,1,S.Rational(1,2)),S.diag(0,2,1))]:
    check(A.T*W+W*A==-Q,'moment energy identity')
s=S.symbols('s'); check(S.expand(A3.charpoly(s).as_expr()-(s*(s+1)**2+k*k*(3*s+1)))==0,'three-moment dispersion')
for A,expected in [(A2,-1),(A3,1)]:
    d=S.symbols('d'); expr=A.charpoly(s).as_expr().subs({s:-z+d*z*z,k:S.sqrt(z)},simultaneous=True)
    check(S.solve(S.expand(expr).coeff(z,2),d)==[expected],'moment correction sign')
err_s=0;err_g=0
for K in np.linspace(.025,1.23,100):
    rate=shear(K); a0=1+rate
    val=quad(lambda v:M(v)*a0/(a0*a0+K*K*v*v),-np.inf,np.inf,epsabs=1e-11,epsrel=1e-11)[0]
    err_s=max(err_s,abs(val-1))
    check(-K*K<rate<0,'shear ordering')
for k0 in np.linspace(.05,.99,100):
    rate=jeans(k0)
    val=quad(lambda v:M(v)*v*v/(rate*rate+k0*k0*v*v),-np.inf,np.inf,epsabs=1e-11,epsrel=1e-11)[0]
    err_g=max(err_g,abs(val-1))
    check(0<rate<np.sqrt(1-k0*k0),'Jeans ordering')
check(max(err_s,err_g)<1e-8,'quadrature residual')
print('BGK coefficients:',sol,'quadrature max residual:',err_s)
print('Jeans quadrature max residual:',err_g)
print('K, NS rate, BGK rate, relative reduction in damping')
for K in [.1,.3,.5,.8,1.,1.2,1.25]: print(K,-K*K,shear(K),1+shear(K)/(K*K))
print('k/kJ, fluid Jeans growth, kinetic Jeans growth')
for k0 in [.1,.3,.5,.7,.9,.99]: print(k0,np.sqrt(1-k0*k0),jeans(k0))
print('PASS: 100+100 quadrature controls; exact series and moment identities; research only')
