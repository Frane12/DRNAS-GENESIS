"""Independent algebra for YM139 squared objective. No numerical or physical claims."""
from fractions import Fraction as F
from nhc import digest
from nhc_schema import rational

def verify(t,c):
 if type(t) is not dict or set(t)!={'bound'} or c['task_sha256']!=digest(t):return False
 b=F(rational(t['bound']));a,d,z=map(F,c['witness_squared']);m=F(c['maximum_squared'])
 if min(a,d,z)<0 or a+d+z!=1:return False
 # On a+d+z=1, objective=ad/3+z(a+d)/4.
 # ad<= (a+d)^2/4, with equality iff a=d. Upper envelope in z is
 # q(z)=1/12+z/12-z^2/6=3/32-(z-1/4)^2/6.
 A=F(-1,6);B=F(1,12);C=F(1,12);vertex=-B/(2*A);maximum=C+B*vertex+A*vertex**2
 attained=a*d/3+z*(a+d)/4
 return A<0 and 0<=vertex<=1 and m==maximum==attained and F(c['gap'])==b-m and c['status']==('TIDAL_BOUND_VALID' if b>=m else 'TIDAL_BOUND_COUNTEREXAMPLE')
