"""Exact independent verifier (Fraction polynomial arithmetic, no SymPy)."""
import json,hashlib
from fractions import Fraction as Q
from audit_reasoning import parse,plus,mul,scale

def digest(t):return hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def deriv(p,i):
 out={}
 for e,c in p.items():
  if e[i]:
   a=list(e);a[i]-=1;out[tuple(a)]=c*e[i]
 return out

def lie(p,fs):
 out={}
 for i,f in enumerate(fs):out=plus(out,mul(deriv(p,i),f))
 return out

def positive_even(p):return all(c>0 and all(k%2==0 for k in e) for e,c in p.items())
def covered(p):return {next(i for i,k in enumerate(e) if k) for e,c in p.items() if c>0 and sum(k>0 for k in e)==1 and all(k%2==0 for k in e)}
def restrict(p,zeros):return {e:c for e,c in p.items() if all(e[i]==0 for i in zeros)}
def verify(t,c):
 try:
  n=t['n'];d=t['degree'];assert type(n)==type(d)==int and 1<=n<=4 and 1<=d<=6
  fs=[parse(f,n,5) for f in t['field']];assert len(fs)==n
  assert c['task_sha256']==digest(t)
  p=parse(c['polynomial'],n,d);assert p and (0,)*n not in p
  L=lie(p,fs)
  assert parse(c['lie'],n,10)==L
  if c['kind']=='invariant':return not L
  if c['kind']!='lyapunov':return False
  if c.get('method')=='triangular_sos':
   from discovery_x3 import verify as verify_triangular
   return verify_triangular(t,c)
  if c.get('method')=='polynomial_conjugacy':
   from discovery_x2 import verify as verify_conjugacy
   return verify_conjugacy(t,c)
  if c.get('method')=='mixed_sos':
   from discovery_x import verify as verify_mixed
   return verify_mixed(t,c)
  assert all((0,)*n not in f for f in fs)
  assert positive_even(p) and len(covered(p))==n
  D=scale(L,-1);assert positive_even(D)
  zeros=covered(D)
  if c['claim']=='global_stable':return not c.get('chain')
  if c['claim']!='global_asymptotic':return False
  # V proper positive definite, -Lie(V) nonnegative. LaSalle: on the largest
  # invariant subset, pure dissipation coordinates vanish; their velocities vanish.
  for step in c['chain']:
   i,j,sign=step;assert type(i)==type(j)==type(sign)==int and i in zeros and 0<=j<n and j not in zeros and sign in (-1,1)
   e=tuple(int(k==j) for k in range(n));q=scale(mul({e:Q(1)},restrict(fs[i],zeros)),sign)
   assert positive_even(q) and covered(q)-zeros
   zeros |= covered(q)
  return len(zeros)==n
 except (ValueError,KeyError,TypeError,IndexError,AssertionError,StopIteration,ZeroDivisionError,OverflowError):return False
