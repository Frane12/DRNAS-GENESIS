#!/usr/bin/env python3
"""Exact Gaussian-rational Fourier arithmetic for an admissible periodic field."""
from sympy.polys.domains import QQ_I
from fractions import Fraction
import json
from pathlib import Path
out=Path(__file__).parent
rows=[((1,0,0),[0,-2,1],[0,0,-1]),((0,1,0),[-2,0,-1],[-1,0,0]),((1,1,0),[-2,2,2],[-2,2,-3]),((0,0,1),[-1,1,0],[0,2,0]),((1,0,1),[-2,-1,2],[2,3,-2])]
z=QQ_I(0);I=QQ_I(0,1);one=QQ_I(1);zero=(0,0,0)
def add(*ps):
 r={}
 for p in ps:
  for k,v in p.items():r[k]=r.get(k,z)+v
 return {k:v for k,v in r.items() if v}
def sm(p,a):return {k:v*a for k,v in p.items() if v*a}
def mul(p,q):
 r={}
 for k,v in p.items():
  for l,w in q.items():
   j=tuple(a+b for a,b in zip(k,l));r[j]=r.get(j,z)+v*w
 return {k:v for k,v in r.items() if v}
def dx(p,i):return {k:v*I*k[i] for k,v in p.items() if k[i]}
def lap(p):return {k:-v*sum(a*a for a in k) for k,v in p.items()}
def integ(p):
 v=p.get(zero,z);assert not v.y;return v.x
def ip(p,q):return integ(mul(p,q))
def norm(v):return sum(ip(p,p) for p in v)
u=[{} for _ in range(3)]
for k,a,b in rows:
 assert sum(i*j for i,j in zip(k,a))==sum(i*j for i,j in zip(k,b))==0
 for i in range(3):
  u[i][k]=QQ_I(a[i],-b[i])/QQ_I(2);u[i][tuple(-x for x in k)]=QQ_I(a[i],b[i])/QQ_I(2)
A=[[dx(u[i],j) for j in range(3)] for i in range(3)]
S=[[sm(add(A[i][j],A[j][i]),one/2) for j in range(3)] for i in range(3)]
omega=[add(A[2][1],sm(A[1][2],-one)),add(A[0][2],sm(A[2][0],-one)),add(A[1][0],sm(A[0][1],-one))]
Sw=[add(*(mul(S[i][j],omega[j]) for j in range(3))) for i in range(3)]
X=norm(omega);X2=sum(norm([dx(w,i) for i in range(3)]) for w in omega);K=X2/X
P=sum(ip(omega[i],Sw[i]) for i in range(3));alpha=P/X
q=add(*(mul(A[i][j],A[j][i]) for i in range(3) for j in range(3)));assert integ(q)==0
p={k:v/sum(a*a for a in k) for k,v in q.items() if k!=zero}
pw=-sum(integ(mul(mul(omega[i],omega[j]),dx(dx(p,i),j))) for i in range(3) for j in range(3))/X
c=-sum(integ(mul(S[j][k],mul(dx(omega[i],j),dx(omega[i],k)))) for i in range(3) for j in range(3) for k in range(3))/X
from sympy.polys.domains import QQ
nu=QQ(1,100);D=nu**2*(norm([lap(w) for w in omega])/X-K*K)
R=norm(Sw)/X-QQ(3,2)*alpha**2+pw+2*nu*c-2*D
Q=R-alpha**2/2; b=alpha-nu*K
assert X>0 and P>0 and pw<0 and b>0 and Q>0 and R>0
vals=dict(X=X,P=P,alpha=alpha,K=K,pw=pw,b=b,c=c,D=D,R=R,Q=Q,Zdot=X*b,Somega2_over_X=norm(Sw)/X)
res={k:{"rational":str(v),"decimal":float(v)} for k,v in vals.items()}
(out/'results.json').write_text(json.dumps(dict(modes=rows,nu='1/100',results=res),indent=2)+'\n')
print(json.dumps(res,indent=2))
