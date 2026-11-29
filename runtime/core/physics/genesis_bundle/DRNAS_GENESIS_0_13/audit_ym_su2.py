"""Independent exact Pauli matrix commutator evaluation (not a cross product check)."""
import sympy as s
from nhc import digest
from nhc_schema import rational
T=[s.Matrix([[0,1],[1,0]])/2,s.Matrix([[0,-s.I],[s.I,0]])/2,s.diag(1,-1)/2]
def mat(v):
 if type(v) is not list or len(v)!=3:raise ValueError('vector')
 return sum((s.Rational(rational(x))*a for x,a in zip(v,T)),s.zeros(2))
def verify(t,c):
 if type(t) is not dict or set(t)!={'A_mu','A_nu','d_mu_A_nu','d_nu_A_mu','g'} or c['task_sha256']!=digest(t):return False
 g=s.Rational(rational(t['g']))
 if g==0:return False
 a,b,p,q=(mat(t[k]) for k in ('A_mu','A_nu','d_mu_A_nu','d_nu_A_mu'))
 # [D_mu,D_nu]=-i*g*(partial_mu A_nu-partial_nu A_mu)-g^2*[A_mu,A_nu]
 comm=-s.I*g*(p-q)-g*g*(a*b-b*a)
 expected=mat(c['components'])
 return c['status']=='SU2_LOCAL_CURVATURE' and all(s.expand(x)==0 for x in comm+s.I*g*expected)
