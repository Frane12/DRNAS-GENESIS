"""Independent Fraction Fourier and polynomial verifier; no SymPy."""
from fractions import Fraction as Q
import json,hashlib
from itertools import product

def digest(t):return hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def add(p,q):
 r=p.copy()
 for e,c in q.items():r[e]=r.get(e,Q(0))+c
 return {e:c for e,c in r.items() if c}
def mul(p,q):
 r={}
 for a,c in p.items():
  for b,d in q.items():
   e=tuple(i+j for i,j in zip(a,b));r[e]=r.get(e,Q(0))+c*d
 return {e:c for e,c in r.items() if c}
def scale(p,c):return {e:v*c for e,v in p.items() if v*c}
def parse(p,n):
 r={}
 for c,e in p:
  assert len(e)==n and all(type(i)==int and 0<=i<=6 for i in e);r=add(r,{tuple(e):Q(c)})
 return r
def diff(p,i):
 return {tuple(v-int(j==i) for j,v in enumerate(e)):c*e[i] for e,c in p.items() if e[i]}
def lie(p,f):
 r={}
 for i,g in enumerate(f):r=add(r,mul(diff(p,i),g))
 return r
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def build_field(t):
 K=list(map(tuple,t['modes']));B=t['basis'];n=2*len(K);nu=Q(t['nu']);assert nu>=0 and t['boundary']=='periodic_3D_2pi' and t['ansatz']=='odd_sine_galerkin'
 assert len(B)==len(K) and len(set(K))==len(K) and all(k!=(0,0,0) and tuple(-v for v in k) not in K for k in K)
 for k,b in zip(K,B):assert len(b)==2 and all(dot(k,v)==0 and dot(v,v)>0 for v in b) and dot(*b)==0
 xs=[tuple(int(i==j) for i in range(n)) for j in range(n)]; f=[{} for _ in range(n)];d=[{} for _ in range(n)]
 # Compute directly the inner products of the convective term with each output sine.
 for o,h in enumerate(K):
  for a,w in enumerate(B[o]):
   out=2*o+a;d[out]={xs[out]:-nu*dot(h,h)} if nu else {}
   for i,k in enumerate(K):
    for j,l in enumerate(K):
     weight=0
     for sign in (-1,1):
      z=tuple(v+sign*u for v,u in zip(k,l))
      if z==h:weight+=1
      if z==tuple(-v for v in h):weight-=1
     if not weight:continue
     for p,u in enumerate(B[i]):
      for q,v in enumerate(B[j]):
       c=-Q(weight*dot(u,l)*dot(v,w),2*dot(w,w));e=tuple(v+w for v,w in zip(xs[2*i+p],xs[2*j+q]));f[out]=add(f[out],{e:c})
 return f,d

def direct_stretching(t,pt):
 # Independent physical-space formula: omega=cos(k.x)*(k cross U), grad u=cos(k.x)*U tensor k.
 K=t['modes']; B=t['basis']; U=[tuple(sum(Q(pt[2*i+j])*b[j][a] for j in range(2)) for a in range(3)) for i,b in enumerate(B)]
 def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
 W=[cross(k,u) for k,u in zip(K,U)]; S=Q(0)
 for i,k in enumerate(K):
  for j,l in enumerate(K):
   for m,h in enumerate(K):
    count=sum(all(a*k[d]+b*l[d]+c*h[d]==0 for d in range(3)) for a,b,c in product((-1,1),repeat=3))
    S+=Q(count,8)*dot(W[i],l)*dot(W[m],U[j])
 D=-Q(t['nu'])*sum(dot(k,k)*dot(w,w) for k,w in zip(K,W))/2
 return S,D

def verify(t,c):
 try:
  assert c['task_sha256']==digest(t);f,d=build_field(t);n=len(f);p=parse(c['density'],n);assert p and all(sum(e)==2 for e in p)
  if c['kind']=='inviscid_quadratic_invariant':return not lie(p,f) and not parse(c['lie'],n)
  if c['kind']=='viscous_nonincreasing':
   L=lie(p,[add(a,b) for a,b in zip(f,d)]);return L==parse(c['lie'],n) and all(v<0 and all(i%2==0 for i in e) for e,v in L.items()) and all(v>0 and all(i%2==0 for i in e) for e,v in p.items())
  if c['kind']=='positive_enstrophy_derivative':
   z={tuple(2*int(i==j) for i in range(n)):Q(dot(k,k)*dot(v,v),4) for j,(k,v) in enumerate((k,v) for k,b in zip(t['modes'],t['basis']) for v in b)};assert p==z
   pt=list(map(Q,c['point']));assert len(pt)==n
   import math
   ev=lambda p:sum(v*math.prod(a**i for a,i in zip(pt,e)) for e,v in p.items())
   a=ev(lie(p,f));b=ev(lie(p,d));return (a,b)==direct_stretching(t,pt) and a==Q(c['stretching']) and b==Q(c['viscous']) and a+b==Q(c['total']) and a+b>0
  return False
 except (AssertionError,ValueError,KeyError,TypeError,ZeroDivisionError,IndexError):return False
