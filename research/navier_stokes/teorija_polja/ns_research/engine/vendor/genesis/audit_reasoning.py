"""Independent exact certificate verifier: no SymPy or solver imports."""
import hashlib,json,itertools,math
from fractions import Fraction as Q
from audit_universal import canonical,eye,mm,add,inv,pd

def parse(a,n,cap=12):
 d={}
 for c,e in a:
  if type(c) not in (int,str) or len(str(c))>10000 or len(e)!=n or any(type(i)!=int or i<0 for i in e) or sum(e)>cap:raise ValueError('term')
  e=tuple(e);d[e]=d.get(e,Q(0))+Q(c)
 return {e:c for e,c in d.items() if c}
def plus(a,b):
 r=a.copy()
 for e,c in b.items():r[e]=r.get(e,Q(0))+c
 return {e:c for e,c in r.items() if c}
def mul(a,b):
 r={}
 for e,c in a.items():
  for f,d in b.items():
   g=tuple(i+j for i,j in zip(e,f));r[g]=r.get(g,Q(0))+c*d
 return {e:c for e,c in r.items() if c}
def scale(p,c):return {e:v*c for e,v in p.items() if v*c}
def evaluate(p,pt):return sum(c*math.prod(v**i for v,i in zip(pt,e)) for e,c in p.items())
def det(a):
 a=[r[:] for r in a];out=Q(1);n=len(a)
 for i in range(n):
  j=next((j for j in range(i,n) if a[j][i]),None)
  if j is None:return Q(0)
  if j!=i:a[i],a[j]=a[j],a[i];out=-out
  p=a[i][i];out*=p
  for j in range(i+1,n):
   v=a[j][i]/p
   for k in range(i+1,n):a[j][k]-=v*a[i][k]
 return out

def bern(p,b):
 n=len(b);D=[max((e[i] for e in p),default=0) for i in range(n)];q={}
 for e,c in p.items():
  for k in itertools.product(*(range(j+1) for j in e)):
   v=c*math.prod(math.comb(j,i)*l**(j-i)*(h-l)**i for i,j,(l,h) in zip(k,e,b));q[k]=q.get(k,Q(0))+v
 return all(sum(v*math.prod(Q(math.comb(i,j),math.comb(d,j)) for i,j,d in zip(k,e,D)) for e,v in q.items() if all(i>=j for i,j in zip(k,e)))>=0 for k in itertools.product(*(range(d+1) for d in D)))
def unit_normalize(p,b):
 # Independent exact binomial expansion. Positive scaling does not change sign.
 q={}
 for e,c in p.items():
  for k in itertools.product(*(range(j+1) for j in e)):
   v=c*math.prod(math.comb(j,i)*l**(j-i)*(h-l)**i for i,j,(l,h) in zip(k,e,b))
   q[k]=q.get(k,Q(0))+v
 q={e:c for e,c in q.items() if c}
 m=max(map(abs,q.values()),default=Q(1))
 return scale(q,1/m),[(Q(0),Q(1)) for _ in b]

def checkproof(p,b,c,depth=0):
 if depth>20:return False
 op=c['op'];n=len(b)
 if op=='even_monomials':return all(v>=0 and all(i%2==0 for i in e) for e,v in p.items())
 if op=='bernstein':return bern(p,b)
 if op=='affine_transfer':
  if depth!=0:return False
  q,bb=unit_normalize(p,b)
  return checkproof(q,bb,c['proof'],depth+1)
 if op=='sos':
  total={}
  for w,terms in c['squares']:
   w=Q(w)
   if w<=0 or len(terms)>128:return False
   f=parse(terms,n,4)
   total=plus(total,scale(mul(f,f),w))
  return total==p
 if op=='square_factor':
  r=parse(c['residual'],n);product=r
  for terms in c['factors']:
   f=parse(terms,n);product=mul(product,mul(f,f))
  return product==p and checkproof(r,b,c['proof'],depth+1)
 if op=='split':
  i=c['axis'];assert type(i)==int and 0<=i<n and len(c['children'])==2
  l,h=b[i];m=(l+h)/2
  for ends,child in zip(((l,m),(m,h)),c['children']):
   bb=b[:];bb[i]=ends
   if not checkproof(p,bb,child,depth+1):return False
  return True
 return False

def verify(t,c):
 try:
  if c['task_sha256']!=hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest():return False
  kind=t['kind'];status=c['status']
  if kind=='linear':
   A,d,l=canonical(t['system']);n=len(A);assert 1<=n<=8 and all(len(row)==n for row in A);I=eye(n)
   if d=='discrete':
    B=add(A,I)
    if det(B)==0:return status=='CERTIFIED_NOT_STRICTLY_STABLE' and c['method']=='minus_one'
    A=mm(add(A,I,-1),inv(B))
   # Faddeev-LeVerrier exact characteristic coefficients
   coeff=[Q(1)];B=I
   for k in range(1,n+1):
    AB=mm(A,B);a=-sum(AB[i][i] for i in range(n))/k;coeff.append(a);B=add(AB,[[a*v for v in row] for row in I])
   H=[[coeff[2*j-i+1] if 0<=2*j-i+1<=n else Q(0) for j in range(n)] for i in range(n)]
   minors=[det([row[:k] for row in H[:k]]) for k in range(1,n+1)]
   return c['method']=='routh_hurwitz' and list(map(Q,c['coefficients']))==coeff and list(map(Q,c['minors']))==minors and status==('CERTIFIED_STABLE' if all(v>0 for v in minors) else 'CERTIFIED_NOT_STRICTLY_STABLE')
  n=t['n'];assert type(n)==int and 1<=n<=3;zero=(0,)*n
  if kind=='nonnegative':
   p=parse(t['polynomial'],n,8);b=[tuple(map(Q,row)) for row in t['box']];assert len(b)==n and all(l<h for l,h in b)
   if status=='CERTIFIED_COUNTEREXAMPLE':
    pt=list(map(Q,c['proof']['point']));return c['proof']['op']=='witness' and len(pt)==n and all(l<=v<=h for v,(l,h) in zip(pt,b)) and evaluate(p,pt)<0
   return status=='CERTIFIED_NONNEGATIVE' and checkproof(p,b,c['proof'])
  if kind=='algebra':
   ps=[parse(p,n,8) for p in t['equations']];ms=[parse(p,n,4) for p in c['multipliers']];assert len(ps)==len(ms) and 1<=len(ps)<=8
   total={}
   for p,m in zip(ps,ms):total=plus(total,mul(p,m))
   return status=='CERTIFIED_INCONSISTENT' and total=={zero:Q(1)}
  if kind=='nonlinear':
   fs=[parse(p,n,8) for p in t['field']];r=Q(t['radius']);P=[list(map(Q,row)) for row in c['P']];eps=Q(c['epsilon']);assert len(fs)==n and all(zero not in p for p in fs) and r>0 and eps>0 and len(P)==n and pd(P)
   xs=[{tuple(int(i==j) for i in range(n)):Q(1)} for j in range(n)];L={}
   for i in range(n):
    for j in range(n):L=plus(L,scale(mul(xs[i],fs[j]),-2*P[i][j]))
   M=[[Q(0) for _ in range(n)] for _ in range(n)];tail=Q(0)
   for e,v in L.items():
    deg=sum(e);assert deg>=2
    if deg==2:
     inds=[i for i,k in enumerate(e) for _ in range(k)];i,j=inds
     if i==j:M[i][j]+=v
     else:M[i][j]+=v/2;M[j][i]+=v/2
    else:tail+=abs(v)*r**(deg-2)
   for i in range(n):M[i][i]-=tail+eps
   return status=='CERTIFIED_LOCAL_ASYMPTOTIC' and Q(c['tail'])==tail and pd(M)
  return False
 except (KeyError,ValueError,TypeError,ZeroDivisionError,IndexError,StopIteration,AssertionError,OverflowError):return False
