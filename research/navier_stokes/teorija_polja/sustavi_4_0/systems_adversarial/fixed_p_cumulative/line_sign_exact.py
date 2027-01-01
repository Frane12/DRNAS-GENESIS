"""Exact Gaussian-integer Fourier arithmetic, normalized torus means.
Full pressure from Poisson stress, no evolution or future information."""
from fractions import Fraction
from itertools import product
modes=[
 ((1,0,0),(0,2,0),(0,0,-2)),
 ((0,1,0),(1,0,2),(0,0,-2)),
 ((0,0,1),(-1,1,0),(-1,-2,0)),
 ((1,1,0),(-1,1,3),(-1,1,-1)),
 ((1,0,1),(0,-2,0),(-2,-1,2)),
 ((0,1,1),(-2,1,-1),(1,0,0)),
 ((1,-1,1),(2,4,2),(-4,-1,3))]
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def neg(x):return tuple(-a for a in x)
def ca(a,b):return (a[0]+b[0],a[1]+b[1])
def cm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cs(a,n):return (a[0]*n,a[1]*n)
def csum(xs):
 r=(0,0)
 for x in xs:r=ca(r,x)
 return r
def conv(a,b):
 r={}
 for k,x in a.items():
  for l,y in b.items():
   j=add(k,l);r[j]=ca(r.get(j,(0,0)),cm(x,y))
 return {k:x for k,x in r.items() if x!=(0,0)}
def sumdict(ds):
 r={}
 for d in ds:
  for k,x in d.items():r[k]=ca(r.get(k,(0,0)),x)
 return {k:x for k,x in r.items() if x!=(0,0)}
def deriv(d,i):return {k:cs(cm(x,(0,1)),k[i]) for k,x in d.items() if k[i]}
u=[{} for _ in range(3)]
for k,re,im in modes:
 assert sum(a*b for a,b in zip(k,re))==sum(a*b for a,b in zip(k,im))==0
 for j in range(3):
  u[j][k]=(re[j],im[j]);u[j][neg(k)]=(re[j],-im[j])
w=[sumdict([deriv(u[(i+2)%3],(i+1)%3),{k:cs(x,-1) for k,x in deriv(u[(i+1)%3],(i+2)%3).items()}]) for i in range(3)]
m=sumdict([conv(x,x) for x in w]); I4=conv(m,m)[(0,0,0)]
stress=[[(conv(u[i],u[j])) for j in range(3)] for i in range(3)]
U=[[conv(m,conv(w[i],w[j])) for j in range(3)] for i in range(3)]
num=Fraction(0); imaginary=Fraction(0)
ks=set().union(*(set(d) for row in stress for d in row))
for k in ks:
 q=sum(x*x for x in k)
 if q==0:continue
 pnum=cs(csum(cs(stress[i][j].get(k,(0,0)),k[i]*k[j]) for i,j in product(range(3),repeat=2)),-1)
 f=csum(cs(U[i][j].get(neg(k),(0,0)),k[i]*k[j]) for i,j in product(range(3),repeat=2))
 v=cm(pnum,f);num+=Fraction(v[0],q);imaginary+=Fraction(v[1],q)
assert imaginary==0 and I4[1]==0 and num>0
print("I4",I4[0],"P numerator",num,"P normalized",num/I4[0],float(num/I4[0]))
