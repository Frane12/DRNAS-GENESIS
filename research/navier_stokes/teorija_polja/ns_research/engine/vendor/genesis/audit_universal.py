"""Independent certificate checker: Fraction only, no SymPy or search imports."""
from fractions import Fraction as Q
import hashlib,json

def mat(x):
 if any(type(v) not in (str,int) for r in x for v in r):raise ValueError('not rational string or integer')
 return [[Q(v) for v in r] for r in x]
def eye(n):return [[Q(i==j) for j in range(n)] for i in range(n)]
def tr(A):return list(map(list,zip(*A)))
def add(A,B,sgn=1):return [[a+sgn*b for a,b in zip(x,y)] for x,y in zip(A,B)]
def mm(A,B):return [[sum(a*b for a,b in zip(r,c)) for c in tr(B)] for r in A]
def pd(A):
 n=len(A)
 if not n or any(len(r)!=n for r in A) or A!=tr(A):return False
 B=[r[:] for r in A]
 for i in range(n):
  p=B[i][i]
  if p<=0:return False
  for j in range(i+1,n):
   for k in range(i+1,n):B[j][k]-=B[j][i]*B[i][k]/p
 return True

def inv(A):
 n=len(A);B=[a+b for a,b in zip(A,eye(n))]
 for i in range(n):
  j=next(j for j in range(i,n) if B[j][i]);B[i],B[j]=B[j],B[i];p=B[i][i];B[i]=[x/p for x in B[i]]
  for j in range(n):
   if i!=j:
    p=B[j][i];B[j]=[x-p*y for x,y in zip(B[j],B[i])]
 return [r[n:] for r in B]
def canonical(t):
 if set(t)=={'A'}:return mat(t['A']),'continuous','identity'
 if set(t)=={'B'}:return mat(t['B']),'discrete','identity'
 if set(t)=={'M','D','K'}:
  M,D,K=[mat(t[k]) for k in ('M','D','K')];n=len(M)
  assert pd(M) and all(len(A)==n and all(len(r)==n for r in A) for A in (D,K));I=inv(M);X=mm(I,K);Y=mm(I,D)
  return [[Q(0)]*n+r for r in eye(n)]+[[-x for x in a+b] for a,b in zip(X,Y)],'continuous','first_order_lift'
 raise ValueError('domain')
def verify(t,c):
 try:
  if c['task_sha256']!=hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest():return False
  A,d,l=canonical(t);n=len(A)
  if c['domain']!=d or c['transform']!=l or not 1<=n<=8 or any(len(r)!=n for r in A):return False
  if c['status']=='CERTIFIED_STABLE':
   P=mat(c['P'])
   if len(P)!=n or not pd(P):return False
   X=mm(tr(A),P);Y=mm(P,A)
   Z=[[-x for x in row] for row in add(X,Y)] if d=='continuous' else add(P,mm(X,A),-1)
   return pd(Z)
  if c['status']=='CERTIFIED_NOT_STRICTLY_STABLE':
   if c.get('method')=='quadratic_stability_test':
    if n!=2:return False
    trc=A[0][0]+A[1][1];det=A[0][0]*A[1][1]-A[0][1]*A[1][0]
    m=[-trc,det] if d=='continuous' else [1-trc+det,1+trc+det,1-det]
    return list(map(Q,c['margins']))==m and any(x<=0 for x in m)
   a,b=map(Q,c['e']);v=list(map(Q,c['v_re']));w=list(map(Q,c['v_im']))
   if len(v)!=n or len(w)!=n or not any(v+w):return False
   if not (a>=0 if d=='continuous' else a*a+b*b>=1):return False
   return all(sum(x*y for x,y in zip(row,v))==a*vi-b*wi and sum(x*y for x,y in zip(row,w))==b*vi+a*wi for row,vi,wi in zip(A,v,w))
  return False
 except (KeyError,ValueError,TypeError,ZeroDivisionError,IndexError,StopIteration,AssertionError):return False
