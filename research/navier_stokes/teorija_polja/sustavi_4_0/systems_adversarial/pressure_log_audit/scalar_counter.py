"""A scalar ledger satisfying the listed algebra but not the proposed cap, not an NS flow."""
from pathlib import Path
import json
import sympy as s
d=s.Rational(269,300);ell=s.Rational(219,6725);beta=s.Rational(149,25)
t=s.symbols('t',real=True, nonnegative=True)
phi=1/s.sqrt(1-t);kappa=s.Rational(1,2)
zcoef=(1-kappa)/(4*(beta-d));Z=zcoef*phi;L4=kappa*phi
bb=cc=s.S.One;G=bb*phi**3;D=cc*phi**3;alpha=s.Rational(1,2)+ell*bb+cc
chi=4*d*alpha*phi**3
v2=chi/(4*d**2);J=chi/(2*d)
assert s.simplify(L4+4*(beta-d)*Z-phi)==0
assert s.simplify(s.diff(phi,t)-(J-d*v2-ell*G-D))==0
X=s.factor(zcoef**2)
a=s.factor(2*alpha);b=2*bb;c=2*cc
assert a==1+ell*b+c and a>1 and X>0
C=s.factor(4*d*alpha/kappa**s.Rational(3,4))
p=s.symbols('p',positive=True)
assert s.simplify(C*(kappa*p)**s.Rational(3,4)*(p**3)**s.Rational(3,4)-4*d*alpha*p**3)==0
out={'X_each_record':str(X),'a_j_over_log2':str(a),'b_j_over_log2':str(b),
     'c_j_over_log2':str(c),'holder_constant_sufficient':str(C),'all_scalar_checks':'PASS',
     'status':'COUNTEREXAMPLE TO SCALAR INFERENCE, NOT A SOLUTION OF NAVIER-STOKES'}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
