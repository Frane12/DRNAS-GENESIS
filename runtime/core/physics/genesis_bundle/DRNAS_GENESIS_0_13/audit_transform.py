"""Independent exact checker: polynomial identities using Fraction, no SymPy."""
from fractions import Fraction as Q
from audit_reasoning import parse,plus,mul
from audit_discovery import digest,lie
X=[{(1,0):Q(1)},{(0,1):Q(1)}]
ONE={(0,0):Q(1)}
def compose(p,coords):
 out={}
 for e,c in p.items():
  q={(0,0):c}
  for i,k in enumerate(e):
   for _ in range(k):q=mul(q,coords[i])
  out=plus(out,q)
 return out

def scalar_sign(p,i):
 if not p or any(e[1-i] or e[i]%2!=1 for e in p):return 0
 return -1 if all(c<0 for c in p.values()) else 1 if all(c>0 for c in p.values()) else 0

def classify(gs):
 signs=[scalar_sign(g,i) for i,g in enumerate(gs)]
 return 'GLOBAL_ASYMPTOTIC' if signs==[-1,-1] else 'UNSTABLE_ORIGIN' if 1 in signs and all((0,0) not in g for g in gs) else 'EQUIVALENCE_ONLY'

def verify(t,c):
 try:
  if t['n']!=2 or c['task_sha256']!=digest(t):return False
  fs=[parse(p,2,9) for p in t['field']];T=[parse(p,2,3) for p in c['forward']];I=[parse(p,2,3) for p in c['inverse']];gs=[parse(p,2,9) for p in c['normal_field']]
  if not all(len(p)==2 for p in (fs,T,I,gs)):return False
  if any((0,0) in p for p in T+I):return False
  if any(any(e[1-i] for e in p) for i,p in enumerate(gs)):return False
  if [compose(p,I) for p in T]!=X or [compose(p,T) for p in I]!=X:return False
  if [lie(p,fs) for p in T]!=[compose(p,T) for p in gs]:return False
  return c['claim']==classify(gs)
 except (ValueError,KeyError,TypeError,IndexError,OverflowError,ZeroDivisionError):return False
