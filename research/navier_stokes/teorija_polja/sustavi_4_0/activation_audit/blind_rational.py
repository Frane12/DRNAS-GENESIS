
import numpy as np
from fractions import Fraction as F
import math,json
from math import comb
klist=[(1,0,0),(0,1,0),(1,1,0),(0,0,1),(1,0,1),(0,1,1),(1,1,1),(2,1,-1)]
rng=np.random.default_rng(20261229)
Z0=(F(0),F(0))
def plus(a,b):return(a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[0],-a[1])
def sub(a,b):return plus(a,neg(b))
def scal(a,s):return (a[0]*s,a[1]*s)
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cj(a):return(a[0],-a[1])
def imag(a):return(-a[1],a[0])
def vsum(v):
 z=Z0
 for a in v:z=plus(z,a)
 return z
def dot(v,k):return vsum([scal(a,q) for a,q in zip(v,k)])
def proj(v,k):
 q2=sum(i*i for i in k)
 return tuple(sub(a,scal(dot(v,k),F(q,q2))) for a,q in zip(v,k)) if q2 else tuple(v)
def cross(v,w):return tuple(sub(mul(v[(i+1)%3],w[(i+2)%3]),mul(v[(i+2)%3],w[(i+1)%3])) for i in range(3))
def curl(v,k):return tuple(imag(sub(scal(v[(i+2)%3],k[(i+1)%3]),scal(v[(i+1)%3],k[(i+2)%3]))) for i in range(3))
def inner(a,b,pow=0):
 return sum(sum(sum(k0*k0 for k0 in k)**pow*mul(cj(x),y)[0] for x,y in zip(v,b.get(k,(Z0,)*3))) for k,v in a.items())
def add(a,b,c=1):
 for k,v in b.items():
  a[k]=tuple(plus(x,scal(y,c)) for x,y in zip(a.get(k,(Z0,)*3),v))
 return a
def conv(a,b):
 v={}
 for k,u in a.items():
  for j,w in b.items():
   h=tuple(x+y for x,y in zip(k,j))
   z=cross(u,curl(w,j))
   v[h]=tuple(plus(x,y) for x,y in zip(v.get(h,(Z0,)*3),z))
 return {k:proj(z,k) for k,z in v.items()}
u={}
for k in klist:
 re=rng.integers(-4,5,3);im=rng.integers(-4,5,3)
 z=proj([(F(int(a)),F(int(b))) for a,b in zip(re,im)],k)
 u[k]=z;u[tuple(-x for x in k)]=tuple(cj(x) for x in z)
p=inner(u,conv(u,u),1)
if p<0:u={k:tuple(neg(a) for a in v) for k,v in u.items()};p=-p
U=inner(u,u);A=inner(u,u,2);nu=p/(4*A)
j=[u]
for m in range(5):
 n={}
 for l in range(m+1):add(n,conv(j[l],j[m-l]),comb(m,l))
 add(n,{k:tuple(scal(x,-nu*sum(q*q for q in k)) for x in v) for k,v in j[m].items()})
 n={k:v for k,v in n.items() if any(x[0] or x[1] for x in v)}
 j.append(n)
 print('jet',m+1,len(n),flush=True)
zd=[sum(comb(m,l)*inner(j[l],j[m-l],1) for l in range(m+1)) for m in range(6)]
s=1/math.sqrt(float(U))
print('EXACT',json.dumps({'U_raw':str(U),'P_raw':str(p),'A2_raw':str(A),'nu_raw':str(nu),'scale':s,'Zjets_raw':[str(x) for x in zd],'Zjets_normalized':[float(x)*s**(m+2) for m,x in enumerate(zd)]}))
