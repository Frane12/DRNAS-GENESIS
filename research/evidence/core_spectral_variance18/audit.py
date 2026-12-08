"""Finite rational projection identities, NOT native CORE, NOT global NS proof.
See #291 SPECTRAL-VARIANCE18 for continuum derivation.
"""
from fractions import Fraction as F
from itertools import product
import sympy as s
ks=[-5,-2,1,3,7]
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
scale=lambda a,c:[c*x for x in a]
sub=lambda a,b:[x-y for x,y in zip(a,b)]
count=rank1=0
for w0 in product(range(-1,2),repeat=5):
 if not any(w0):continue
 w=list(map(F,w0)); om=[k*x for k,x in zip(ks,w)]; j=[k*k*x for k,x in zip(ks,w)]
 M0=dot(w,w); M1=dot(w,om); M2=dot(om,om); M3=dot(j,om); M4=dot(j,j)
 delta=M0*M2-M1*M1
 if delta:
  a=(M2*M2-M1*M3)/delta; b=(M0*M3-M1*M2)/delta
 else:a=M2/M0;b=F(0);rank1+=1
 B=[a*x+b*y for x,y in zip(w,om)]; A=sub(j,B)
 assert dot(A,w)==dot(A,om)==dot(A,B)==0
 assert dot(B,B)>=M2*M2/M0
 for n0 in ([1,2,-1,0,3],[-1,0,2,1,-2], [0,1,0,1,0]):
  n=list(map(F,n0)); t0=dot(n,w);t1=dot(n,om)
  if delta: c=(M2*t0-M1*t1)/delta;d=(M0*t1-M1*t0)/delta
  else:c=t0/M0;d=F(0)
  R=sub(n,[c*x+d*y for x,y in zip(w,om)])
  assert dot(R,w)==dot(R,om)==0
  for nu in [F(1,32),F(1,8),F(1)]:
   L=dot(j,R)-nu*M4
   r=sub(A,scale(R,1/(2*nu)))
   assert L==dot(R,R)/(4*nu)-nu*dot(r,r)-nu*dot(B,B)
   assert dot(A,R)**2<=dot(A,A)*dot(R,R)
   count+=1
print('exact projection/square fixtures',count,'rank-one fields',rank1)
x,y,z=s.symbols('x y z',real=True)
u=s.Matrix([s.sin(z),s.sin(x),s.sin(y)])
def curl(v): return s.Matrix([s.diff(v[2],y)-s.diff(v[1],z),s.diff(v[0],z)-s.diff(v[2],x),s.diff(v[1],x)-s.diff(v[0],y)])
om=curl(u);j=curl(om); N=u.cross(om)
assert s.simplify(j-u)==s.zeros(3,1)
assert s.simplify(j.dot(N))==0
assert curl(N).subs({x:0,y:0,z:0})==s.ones(3,1)
print('actual periodic same-radius mixed-helicity field: Lamb work J dot N=0 pointwise (integrated P=0), curl nonlinear at origin=',curl(N).subs({x:0,y:0,z:0}))
