"""Exact compact-support scaling obstruction for X5, independent of Galerkin synthesis.
Integrals on [-1,1]^3; extension by zero; periodic domain [-pi,pi]^3.
"""
import sympy as s
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import json, math
from pathlib import Path
x=s.symbols('x'); m=5
# separable fields: (coefficient, monomial powers, derivative orders)
@lru_cache(None)
def poly(p,d): return s.Poly(s.diff(x**p*(1-x*x)**m,x,d),x)
@lru_cache(None)
def integ(factors):
 p=s.Poly(1,x)
 for a,b in factors:p*=poly(a,b)
 return sum((Q(str(c))*Q(2,e[0]+1) for e,c in p.terms() if e[0]%2==0),Q(0))
def integral(*fields):
 total=Q(0)
 for terms in product(*fields):
  v=math.prod(t[0] for t in terms)
  if v:
   for j in range(3):
    v*=integ(tuple(sorted((p[j],d[j]) for _,p,d in terms)))
    if not v:break
  total+=v
 return total
def diff(f,i):return [(c,p,tuple(a+int(j==i) for j,a in enumerate(d))) for c,p,d in f]
def neg(f):return [(-c,p,d) for c,p,d in f]
def curl(A):return [diff(A[(i+2)%3],(i+1)%3)+neg(diff(A[(i+1)%3],(i+2)%3)) for i in range(3)]
def balances(A):
 u=curl(A); w=curl(u)
 E=sum(integral(f,f) for f in u)/2
 Z=sum(integral(f,f) for f in w)/2
 P=sum(integral(diff(f,j),diff(f,j)) for f in w for j in range(3))
 S=sum(integral(w[i],w[j],diff(u[i],j)) for i in range(3) for j in range(3))
 return E,Z,P,S
# small deterministic search of separable polynomial vector potentials
candidates=[[(0,0,0),(1,1,0),(1,0,1)],[(0,1,1),(1,0,1),(1,1,0)],[(0,0,0),(0,0,0),(1,1,0)],[(0,2,0),(0,0,2),(2,0,0)],[(1,1,0),(0,1,1),(1,0,1)]]
rows=[]
for ps in candidates:
 A=[[(Q(i+1),p,(0,0,0))] for i,p in enumerate(ps)]
 E,Z,P,S=balances(A); rows.append(dict(powers=ps,S=str(S)))
 if S:
  if S<0:A=[neg(f) for f in A]; S=-S
  break
assert S>0 and E>0 and Z>0 and P>0
# u_delta(x) = lambda U(x/delta); volume averages divide by V=(2pi)^3.
# Optimal lambda=2 nu P/(S delta), necessary b >= V S^2 /(16 nu^2 E Z P delta^3).
base=S*S/(16*E*Z*P)
nu=Q(1,100)
scales=[]
for n in [1,2,4,8,16,32,64]:
 delta=Q(1,n); amp=2*nu*P/(S*delta); bound_over_volume=base/(nu*nu*delta**3)
 # independent direct evaluation of derivative at half the necessary bound
 ev=amp**2*delta**3*E; zv=amp**2*delta*Z; sv=amp**3*S; pv=amp**2/delta*P
 assert sv-nu*pv-4*(bound_over_volume/2)*nu*ev*zv>0
 assert sv-nu*pv-4*bound_over_volume*nu*ev*zv==0
 scales.append(dict(N_scale=n,delta=str(delta),amplitude=float(amp),b_lower_bound=float(bound_over_volume)*(2*math.pi)**3,b_over_volume_exact=str(bound_over_volume)))
out=dict(potential=[[(str(c),p,d) for c,p,d in f] for f in A],bump_degree=m,shape_search=rows,integrals={k:str(v) for k,v in zip(['E','Z','P','S'],[E,Z,P,S])},integrals_float={k:float(v) for k,v in zip(['E','Z','P','S'],[E,Z,P,S])},base_over_volume_exact=str(base),nu=str(nu),scales=scales,scope='Compactly supported C^3 or better divergence-free field; exact polynomial integration. Smooth approximation by periodic mollification and Fourier truncation preserves strict counterexample. N_scale is inverse support width, not Fourier cutoff. No full PDE regularity claim.')
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
