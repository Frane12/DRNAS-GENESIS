"""Independent Fraction checker, no SymPy or numerical eigensolver."""
from fractions import Fraction as Q
from fourier_audit import build_field, lie, add, mul, scale, diff, dot, digest
import math

def pd(M):
 M=[r[:] for r in M]; n=len(M)
 for k in range(n):
  p=M[k][k]
  if p<=0:return False
  for i in range(k+1,n):
   for j in range(k+1,n):M[i][j]-=M[i][k]*M[k][j]/p
 return True

def verify(t,c):
 try:
  if c['task_sha256']!=digest(t):return False
  f,d=build_field(t); n=len(f); nu=Q(t['nu']); assert nu>0
  e=[Q(dot(v,v),4) for b in t['basis'] for v in b]; z=[e[2*i+j]*dot(k,k) for i,k in enumerate(t['modes']) for j in range(2)]
  basis=[tuple(2*int(i==j) for i in range(n)) for j in range(n)]; E=dict(zip(basis,e)); Z=dict(zip(basis,z)); S=lie(Z,f)
  D=[2*nu*z[i]*dot(t['modes'][i//2],t['modes'][i//2]) for i in range(n)]
  assert not lie(E,f) and lie(E,d)==scale(Z,-2*nu) and lie(Z,d)==dict(zip(basis,[-v for v in D]))
  if c['kind']=='lower_bound_witness':
   pt=list(map(Q,c['point'])); lam=Q(c['scale']); b=Q(c['bound']); assert len(pt)==n and lam>0 and b>0
   ev=lambda p:sum(v*math.prod(a**i for a,i in zip(pt,e)) for e,v in p.items())
   ee,zz,ss,dd=ev(E),ev(Z),ev(S),-ev(lie(Z,d)); assert ee>0 and zz>0 and dd>0
   return b==(ss*lam-dd)/(4*nu*ee*zz*lam*lam)
  assert c['kind']=='quartic_sextic_monotonicity' and c['scope']=='finite_odd_sine_galerkin' and Q(c['sixth_crossover'])==1
  b=Q(c['b']); assert b>0
  # Complete squares using Euler identity for S, then verify PSD via Schur complement.
  L=[scale(diff(S,i),Q(1,3)) for i in range(n)]
  total={}
  for i,p in enumerate(L):total=add(total,mul({tuple(int(j==i) for j in range(n)):Q(1)},p))
  assert total==S
  m=scale(mul(E,Z),4*nu)
  assert all(v>0 and all(i%2==0 for i in e) and sum(e)==4 for e,v in m.items())
  B={tuple(i//2 for i in e):v for e,v in m.items()}
  assert all(set(p)<=set(B) for p in L)
  A=[[4*b*D[i]*int(i==j)-sum(L[i].get(k,0)*L[j].get(k,0)/v for k,v in B.items()) for j in range(n)] for i in range(n)]
  if not pd(A):return False
  # Verify the sextic correction exactly in the algebra of E and Z.
  # V6 - V4 = b*E + (b/3)*E^3 - b*E^2.
  # Lie derivative uses E_dot = -2*nu*Z.
  delta=add(add(scale(E,b),scale(mul(mul(E,E),E),b/3)),scale(mul(E,E),-b))
  one={(0,)*n:Q(1)}; em1=add(E,scale(one,-1))
  expected=scale(mul(Z,mul(em1,em1)),-2*nu*b)
  return lie(delta,[add(a,v) for a,v in zip(f,d)])==expected
 except (AssertionError,ValueError,KeyError,TypeError,ZeroDivisionError,IndexError,OverflowError):return False
