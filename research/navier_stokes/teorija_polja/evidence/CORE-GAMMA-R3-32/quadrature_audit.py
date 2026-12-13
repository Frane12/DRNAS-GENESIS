"""Independent floating quadrature of projected Gaussian inner products (not a proof)."""
from scipy.integrate import quad
from math import pi, exp, sqrt
from pathlib import Path
import json
from r3_32 import qjets,Q
# Integrate actual angular projection, not its pre-integrated value 2/15.
angular=2*pi*quad(lambda z:z*z*(1-z*z),-1,1,epsabs=1e-13,epsrel=1e-13)[0]
def inner(a,b,L=0,j=0):
    return (a*b)**2.5*angular*quad(lambda r:r**(4+2*j)*exp(-((a+b)/2+L)*r*r),0,float('inf'),epsabs=1e-12,epsrel=1e-12)[0]
checks=[]
for w in (1,1.08,1.16,2,10):
    for j in (0,1):
        n= sqrt(inner(w/2,w/2,j=j))*w**-5
        f=(pi**3/(800 if j==0 else 32))**.25*w**(-(15+2*j)/4)
        checks.append(dict(type='projected residual',w=w,j=j,quadrature=n,closed=f,abs_error=abs(n-f)))
for A in (.22,1,2):
    for L in (.09,.25,.5,1,2):
        wv=1+2*L; b=wv/(wv+1)
        n2=A**4*inner(.5,.5,L)
        cross=-2/(wv+1)*A**4*wv**-2.5*inner(.5,b)
        corr=-(n2+cross)/(A*A*pi**1.5/2)
        ref=float(qjets(Q(str(A)),Q(str(L)))['q2_nonlinear'][0])
        checks.append(dict(type='initial curvature correction',A=A,L=L,quadrature=corr,closed=ref,abs_error=abs(corr-ref)))
assert max(x['abs_error'] for x in checks)<1e-11
out=dict(scope='floating radial/angular quadrature only, not interval certification',count=len(checks),maximum_absolute_error=max(x['abs_error'] for x in checks),checks=checks)
(Path(__file__).parent/'quadrature_audit.json').write_text(json.dumps(out,indent=2))
print(out['count'],out['maximum_absolute_error'])
