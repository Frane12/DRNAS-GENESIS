"""Bounded adversarial search for polynomial nonnegativity claims.
Search is NOT a verifier. Every witness must pass NHC independently.
"""
import itertools,time,math
from fractions import Fraction as Q
from nhc import digest

def challenge(engine,t,seconds=1,budget=4096):
 if engine=='ar_dynamics' and t.get('kind')=='lyapunov':
  from autonomous_modules.ar06_kernel import SCHEMA, parse, verify
  deadline=time.monotonic()+seconds
  try:
   n,_=parse(t)
  except (ValueError,TypeError,KeyError,ArithmeticError):
   return None,'INVALID_TASK',0
  count=0
  for axis in range(n):
   if count>=budget or time.monotonic()>=deadline:return None,'BUDGET_EXHAUSTED',count
   witness={'schema':SCHEMA,'task_sha256':digest(t),'mode':'axis_instability','axis':axis}
   count+=1
   try:
    verify(t,witness)
   except (ValueError,TypeError,ArithmeticError):
    continue
   return witness,'WITNESS_CANDIDATE',count
  return None,'NO_WITNESS_FOUND',count
 if engine=='core_native':
  from core_counterexample import challenge as core_challenge
  return core_challenge(t,seconds,budget)
 if engine=='structure':
  from structure_nemesis import challenge as structure_challenge
  return structure_challenge(t,seconds,budget)
 if engine=='rg2':
  from rg2_nemesis import challenge as rg2_challenge
  return rg2_challenge(t,seconds,budget)
 if engine=='rg':
  from rg_nemesis import challenge as rg_challenge
  return rg_challenge(t,seconds,budget)
 if engine=='mass':
  from mass_nemesis import challenge as mass_challenge
  return mass_challenge(t,seconds,budget)
 if engine=='spectrum':
  from spectrum_nemesis import challenge as spectrum_challenge
  return spectrum_challenge(t,seconds,budget)
 if engine=='anomaly':
  from anomaly_nemesis import challenge as anomaly_challenge
  return anomaly_challenge(t,seconds,budget)
 if engine=='product_gauge':
  from product_nemesis import challenge as product_challenge
  return product_challenge(t,seconds,budget)
 if engine!='reasoning' or t.get('kind')!='nonnegative':return None,'NOT_SUPPORTED',0
 stop=time.monotonic()+seconds;count=0
 try:
  n=t['n'];terms=t['polynomial'];box=t['box']
  if type(n) is not int or not 1<=n<=3 or type(terms) is not list or len(terms)>128 or len(box)!=n:return None,'INVALID_TASK',0
  def rat(z):
   if type(z) not in (int,str) or len(str(z))>80:raise ValueError()
   return Q(z)
  p=[]
  for c,e in terms:
   if type(e) is not list or len(e)!=n or any(type(i) is not int or i<0 for i in e) or sum(e)>8:raise ValueError()
   p.append((rat(c),e))
  b=[tuple(map(rat,row)) for row in box]
  if any(len(r)!=2 or r[0]>=r[1] for r in b):raise ValueError()
  # Successive dyadic grids, testing only new points; bounded exact arithmetic.
  seen=set()
  for level in range(7):
   m=2**level
   axes=[[l+(h-l)*Q(i,m) for i in range(m+1)] for l,h in b]
   for pt in itertools.product(*axes):
    if time.monotonic()>=stop or count>=budget:return None,'BUDGET_EXHAUSTED',count
    if pt in seen:continue
    seen.add(pt);count+=1
    if sum(c*math.prod(x**j for x,j in zip(pt,e)) for c,e in p)<0:
     return {'task_sha256':digest(t),'status':'CERTIFIED_COUNTEREXAMPLE','proof':{'op':'witness','point':list(map(str,pt))}},'WITNESS_CANDIDATE',count
  return None,'NO_WITNESS_FOUND',count
 except (ValueError,TypeError,KeyError,ZeroDivisionError,OverflowError):return None,'INVALID_TASK',count
