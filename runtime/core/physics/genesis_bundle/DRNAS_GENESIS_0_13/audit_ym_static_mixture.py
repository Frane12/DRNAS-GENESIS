"""Independent exact truncated generating-function expansion at z=0.
log F(z)=-az+sum b(exp(-tz)-1); coefficients through z^2.
Certifies arithmetic and positivity prerequisites only, not full propagator physics.
"""
from fractions import Fraction as F
from nhc import digest
from nhc_schema import rational

def verify(t,c):
 if type(t) is not dict or set(t)!={'jumps'} or type(t['jumps']) is not list or len(t['jumps'])>16 or c['task_sha256']!=digest(t):return False
 a=F(c['a']);linear=-a;quadratic=F(0);positive=a>0
 for row in t['jumps']:
  if type(row) is not list or len(row)!=2:return False
  b,h=(F(rational(q)) for q in row);linear-=b*h;quadratic+=b*h**2/2;positive=positive and b>0 and h>0
 return -linear==F(c['formal_mean'])==1 and 2*quadratic==F(c['formal_variance']) and c['status']==('STATIC_MIXTURE_PARAMETERS_VALID' if positive else 'STATIC_MIXTURE_PARAMETERS_INVALID')
