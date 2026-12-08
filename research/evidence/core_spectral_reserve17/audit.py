import sympy as s
from sympy import QQ_I as C
from random import Random
from fractions import Fraction as F
import json
from itertools import product
x,y,z=s.symbols('x y z',real=True); X=(x,y,z)
p=s.Matrix([(1-2*z*z)*x,(1-2*z*z)*y,-2*z*(1-x*x-y*y)])
def D(f,j):return s.diff(f,X[j])-2*X[j]*f
def curl(v):return s.Matrix([D(v[(i+2)%3],(i+1)%3)-D(v[(i+1)%3],(i+2)%3) for i in range(3)])
def moment(f,k):
 return s.factor(sum(c*s.prod(s.factorial2(n-1)/(s.Integer(2)*k)**(n//2) if n else 1 for n in exps) for exps,c in s.Poly(s.expand(f),*X).terms() if not any(n%2 for n in exps)))
G=s.Matrix(3,3,lambda i,j:D(p[i],j));w=curl(p);J=curl(w)
assert s.expand(s.trace(G))==0
assert all(s.expand(J[i]+sum(D(D(p[i],j),j) for j in range(3)))==0 for i in range(3))
P=moment(w.dot(G*w),3);rot=moment(J.dot(p.cross(w)),3)
assert P==rot==s.Rational(32,27)
assert moment(J.dot(J),2)==moment(sum(D(w[i],j)**2 for i in range(3) for j in range(3)),2)==s.Rational(693,8)
assert moment(p.dot(J),2)==moment(w.dot(w),2)==s.Rational(63,8)
# exact T^3 Fourier controls, volume-normalized integrals
zero=C(0); iv=C(0,1); V0=(zero,)*3
add=lambda a,b:tuple(x+y for x,y in zip(a,b))
scale=lambda a,c:tuple(c*x for x in a)
dot=lambda a,b:sum((x*y for x,y in zip(a,b)),zero)
cross=lambda a,b:tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
conj=lambda a:tuple(C(x.x,-x.y) for x in a)
neg=lambda k:tuple(-i for i in k)
norm=lambda k:sum(i*i for i in k)
def proj(k,v):return add(v,scale(k,-dot(k,v)/C(norm(k)))) if norm(k) else v
def ip(a,b):
 t=sum((dot(conj(a.get(k,V0)),b.get(k,V0)) for k in a.keys()|b.keys()),zero)
 assert t.y==0,t
 return s.Rational(str(t.x))
def plus(a,b):return {k:add(a.get(k,V0),b.get(k,V0)) for k in a.keys()|b.keys()}
def mul(a,c):return {k:scale(v,c) for k,v in a.items()}
def cp(v):return C(int(s.numer(v)))/C(int(s.denom(v)))
def field(seed):
 r=Random(seed); modes=[(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(1,1,1)]
 a={}
 for k in modes:
  v=proj(k,tuple(C(r.randrange(-2,3),r.randrange(-2,3)) for i in range(3)))
  a[k]=v;a[neg(k)]=conj(v)
 return a
shear={(0,1,0):(C(1),zero,zero),(0,-1,0):(C(1),zero,zero)}
beltrami={(0,0,1):(C(1),iv,zero),(0,0,-1):(C(1),-iv,zero)}
strict_p=strict_t=0; checks=0; fields=0; examples=[]
for i,u in enumerate([shear,beltrami]+[field(i) for i in range(16)]):
 omega={k:scale(cross(k,v),iv) for k,v in u.items()};j={k:scale(v,C(norm(k))) for k,v in u.items()}
 raw={}
 for k,v in u.items():
  for l,ww in omega.items():
   m=add(k,l);raw[m]=add(raw.get(m,V0),cross(v,ww))
 n={k:proj(k,v) for k,v in raw.items()}; grad=plus(raw,mul(n,C(-1)))
 assert ip(n,grad)==0 and ip(n,u)==0
 if i<2:assert ip(n,n)==0
 for kcut2 in [0,1,2,4,8]:
  high=lambda a:{k:v for k,v in a.items() if norm(k)>kcut2}
  uh,nh,jh,gh,rh=map(high,[u,n,j,grad,raw]); ds=[{k:scale(v,iv*C(k[d])) for k,v in uh.items()} for d in range(3)]
  assert all(ip(jh,d)==0 for d in ds)
  M=s.Matrix(3,3,lambda i,j:ip(ds[i],ds[j]));b=s.Matrix([ip(d,nh) for d in ds]);co,params=M.gauss_jordan_solve(b);co=co.subs({v:0 for v in params})
  trans={}
  for d,c in zip(ds,co):trans=plus(trans,mul(d,cp(c)))
  res=plus(nh,mul(trans,C(-1)))
  assert all(ip(res,d)==0 for d in ds)
  assert ip(jh,res)==ip(jh,nh)
  assert ip(rh,rh)==ip(gh,gh)+ip(trans,trans)+ip(res,res)
  strict_p+=int(bool(ip(gh,gh)>0));strict_t+=int(bool(ip(trans,trans)>0))
  for nu in [s.Rational(1,32),s.Rational(1,8),s.Rational(1)]:
   Fh=ip(jh,nh)-nu*ip(jh,jh)
   rem=plus(jh,mul(res,cp(-1/(2*nu))))
   assert Fh==ip(res,res)/(4*nu)-nu*ip(rem,rem)
   checks+=1
  if i>=2 and kcut2==1 and ip(trans,trans)>0 and len(examples)<2:examples.append({'seed':i-2,'raw':str(ip(rh,rh)),'pressure':str(ip(gh,gh)),'translation':str(ip(trans,trans)),'remaining':str(ip(res,res))})
 fields+=1
print(json.dumps({'R3_gaussian':{'P_and_rotational':str(P),'Q':str(moment(J.dot(J),2)),'Z':str(moment(w.dot(w)/2,2))},'periodic_fields':fields,'band_controls':fields*5,'square_checks':checks,'strict_pressure':strict_p,'strict_translation':strict_t,'examples':examples}))
