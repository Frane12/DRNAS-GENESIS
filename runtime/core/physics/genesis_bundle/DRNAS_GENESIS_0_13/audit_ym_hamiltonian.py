"""Independent exact Fraction polynomial arithmetic; no SymPy or generator import."""
from fractions import Fraction as F
from nhc import digest
from nhc_schema import rational
Z=(0,0,0,0)
def add(*ps):
 r={}
 for p in ps:
  for m,c in p.items():r[m]=r.get(m,F(0))+c
 return {m:c for m,c in r.items() if c}
def scale(p,c):return {m:v*c for m,v in p.items() if v*c}
def mul(p,q):
 r={}
 for a,c in p.items():
  for b,d in q.items():
   m=tuple(i+j for i,j in zip(a,b));r[m]=r.get(m,F(0))+c*d
 return {m:c for m,c in r.items() if c}
def derivative(p,i):
 r={}
 for m,c in p.items():
  if m[i]:n=list(m);n[i]-=1;r[tuple(n)]=c*m[i]
 return r
def encode(p):return [[str(c),list(m)] for m,c in sorted(p.items())]
def verify(t,c):
 if type(t) is not dict or set(t)!={'terms','k','omega'} or c['task_sha256']!=digest(t):return False
 rows=t['terms'];k=F(rational(t['k']));w=F(rational(t['omega']))
 if type(rows) is not list or not 1<=len(rows)<=7 or k<0 or w<=0:return False
 P={}
 for row in rows:
  if type(row) is not list or len(row)!=3 or any(type(q) is not int for q in row):return False
  a,b,d=row;m=(a,b,0,0)
  if min(a,b)<0 or a+b not in (2,3) or d not in (-1,1) or m in P:return False
  P[m]=F(d)
 H=add({(2,0,0,0):F(1,2),(0,2,0,0):w*w/2,(0,0,2,0):F(1,2),(0,0,0,2):F(1,2)},scale(mul(P,P),k))
 f=[{(0,0,1,0):F(1)},{(0,0,0,1):F(1)},scale(derivative(H,0),-1),scale(derivative(H,1),-1)]
 lie=add(*(mul(derivative(H,i),q) for i,q in enumerate(f)))
 return c['status']=='HAMILTONIAN_CONSERVATION' and c['field']==[encode(q) for q in f] and c['lie']==encode(lie)==[]
