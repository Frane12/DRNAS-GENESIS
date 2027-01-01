"""Exact Gaussian-rational Fourier fixture (no Galerkin truncation)."""
import sympy as s
from collections import defaultdict
I=s.I;R=s.Rational;zero=(0,0,0)
def add(*a):
 o=defaultdict(lambda:s.S.Zero)
 for d in a:
  for k,v in d.items():o[k]+=v
 return {k:s.expand(v) for k,v in o.items() if v!=0}
def scale(a,x):return {k:s.expand(v*x) for k,v in a.items() if v*x!=0}
def mul(a,b):
 o=defaultdict(lambda:s.S.Zero)
 for p,x in a.items():
  for q,y in b.items():o[tuple(x+y for x,y in zip(p,q))]+=x*y
 return {k:s.expand(v) for k,v in o.items() if s.expand(v)!=0}
def trig(j,kind):
 p=tuple(int(i==j) for i in range(3));n=tuple(-i for i in p)
 return {p:-I/2,n:I/2} if kind=='sin' else {p:R(1,2),n:R(1,2)}
def d(a,j):return {k:I*k[j]*v for k,v in a.items() if k[j]}
u=[trig(1,'sin'),trig(2,'sin'),add(trig(0,'sin'),scale(mul(trig(0,'cos'),trig(1,'sin')),-1))]
A=[[d(u[i],j) for j in range(3)] for i in range(3)];S=[[scale(add(A[i][j],A[j][i]),R(1,2)) for j in range(3)] for i in range(3)]
w=[add(A[2][1],scale(A[1][2],-1)),add(A[0][2],scale(A[2][0],-1)),add(A[1][0],scale(A[0][1],-1))]
qs=add(*(mul(S[i][j],S[i][j]) for i in range(3) for j in range(3)))
qr=scale(add(*(mul(x,x) for x in w)),R(-1,2));q=add(qs,qr)
expected=scale(mul(mul(trig(0,'cos'),trig(1,'cos')),trig(2,'cos')),-2);assert q==expected
shells=defaultdict(lambda:[s.S.Zero]*3)
for k in qs.keys()|qr.keys():
 n=sum(x*x for x in k)
 if not n:continue
 a,b=qs.get(k,s.S.Zero),qr.get(k,s.S.Zero)
 shells[n][0]+=s.expand(a*s.conjugate(a))/n;shells[n][1]+=s.expand(b*s.conjugate(b))/n;shells[n][2]+=s.expand(a*s.conjugate(b)+b*s.conjugate(a))/n
out={}
for n,(a,b,c) in sorted(shells.items()):
 out[str(n)]=[str(s.expand(x)) for x in (a,b,c,a+b+c)]
assert out['3']==['1/24','1/24','1/12','1/6']
assert all(out[str(n)][-1]=='0' for n in (4,5,8))
print(out)
import json
open('exact_fixture.json','w').write(json.dumps(out,indent=2)+'\n')
