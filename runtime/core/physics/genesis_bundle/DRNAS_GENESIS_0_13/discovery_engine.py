"""Bounded polynomial discovery: Lie-kernel search, LP proposal, exact certificate."""
import argparse,itertools,json,math,time
from pathlib import Path
from fractions import Fraction
import sympy as s
import numpy as np
from scipy.optimize import linprog
from reasoning_engine import Budget,enc
from discovery_x import rational,propose
from discovery_x2 import propose as propose_conjugacy
from discovery_x3 import propose as propose_triangular
def rat(v): return s.Rational(str(rational(v)))
from audit_discovery import digest,verify,covered,positive_even,restrict
from audit_reasoning import parse,mul,scale

def exponents(n,d):return [e for k in range(1,d+1) for e in itertools.product(range(k+1),repeat=n) if sum(e)==k]
def run(t,seconds=20,budget=2000):
 B=Budget(seconds,budget);out={'status':'UNKNOWN','certificates':[],'work':0};certs=out['certificates']
 try:
  n=t['n'];d=t['degree'];assert type(n)==type(d)==int and 1<=n<=4 and 1<=d<=6
  assert math.comb(n+d,d)<=250
  x=s.symbols('x:'+str(n));fs=[]
  assert len(t['field'])==n
  for terms in t['field']:
   assert len(terms)<=128
   assert all(len(e)==n and all(type(i)==int and i>=0 for i in e) and sum(e)<=5 for _,e in terms)
   fs.append(s.Poly(sum(rat(c)*math.prod(v**i for v,i in zip(x,e)) for c,e in terms),*x))
  es=exponents(n,d);mons=[math.prod(v**i for v,i in zip(x,e)) for e in es]
  L=[]
  for m in mons:
   B.tick();L.append(s.Poly(sum(s.diff(m,v)*f.as_expr() for v,f in zip(x,fs)),*x))
  rows=sorted(set().union(*(set(p.monoms()) for p in L)));A=s.Matrix(len(rows),len(es),lambda i,j:L[j].coeff_monomial(rows[i]))
  def add(p,kind,**kwargs):
   p=s.Poly(p,*x);c={'task_sha256':digest(t),'kind':kind,'polynomial':enc(p),'lie':enc(s.Poly(sum(p.diff(v).as_expr()*f.as_expr() for v,f in zip(x,fs)),*x)),**kwargs}
   if verify(t,c):certs.append(c);return True
   return False
  B.tick();basis=A.nullspace();out['basis_dimension']=len(basis);out['monomial_invariants']=sum(p.is_zero for p in L)
  for v in basis:
   B.tick();add(sum(c*m for c,m in zip(v,mons)),'invariant')
  # Synthesize positive even polynomial V and nonnegative even -Lie(V).
  # Floating LP proposes rational coefficients only; exact checker decides acceptance.
  if all(f.eval(dict.fromkeys(x,0))==0 for f in fs):
   mixed=propose(t,x,fs,B)
   if mixed is not None and verify(t,mixed):certs.append(mixed)
   if mixed is None:
    conjugate=propose_conjugacy(t,x,fs,B)
    if conjugate is not None and verify(t,conjugate):certs.append(conjugate)
    if conjugate is None:
     triangular=propose_triangular(t,x,fs,B)
     if triangular is not None and verify(t,triangular):certs.append(triangular)
   js=[j for j,e in enumerate(es) if all(k%2==0 for k in e)]
   if js:
    eq=[];ineq=[];rhs=[];Ar=np.array(A.tolist(),dtype=float).reshape(len(rows),len(es))[:,js]
    for i,e in enumerate(rows):
     if any(k%2 for k in e) or not any(e):eq.append(Ar[i])
     else:ineq.append(Ar[i]);rhs.append(0.)
    for i in range(n):
     ineq.append(np.array([-float(e[i]>0 and sum(k>0 for k in e)==1) for e in [es[j] for j in js]]));rhs.append(-1.)
    # First request strictly negative pure-power dissipation in every coordinate.
    for strict in [True,False]:
     B.tick();AA=ineq[:];bb=rhs[:]
     if strict:
      for i in range(n):
       indices=[k for k,e in enumerate(rows) if e[i]>0 and sum(v>0 for v in e)==1 and e[i]%2==0]
       AA.append(sum((Ar[k] for k in indices),np.zeros(len(js))));bb.append(-1.)
     res=linprog(np.array([1+sum(es[j])/100 for j in js]),A_ub=np.array(AA),b_ub=np.array(bb),A_eq=np.array(eq) if eq else None,b_eq=np.zeros(len(eq)) if eq else None,bounds=(0,None),method='highs',options={'time_limit':max(.01,B.deadline-time.monotonic())})
     if not res.success:continue
     p=s.Poly(sum(s.Rational(str(Fraction(float(c)).limit_denominator(1000000)))*mons[j] for c,j in zip(res.x,js)),*x)
     dp=s.Poly(-sum(p.diff(v).as_expr()*f.as_expr() for v,f in zip(x,fs)),*x)
     D=parse(enc(dp),n);zeros=covered(D);chain=[];qfs=[parse(enc(f),n) for f in fs]
     while len(zeros)<n:
      change=False
      for i in sorted(zeros):
       for j in range(n):
        if j in zeros:continue
        for sign in [-1,1]:
         B.tick();e=tuple(int(k==j) for k in range(n));q=scale(mul({e:Fraction(1)},restrict(qfs[i],zeros)),sign)
         if positive_even(q) and covered(q)-zeros:
          chain.append([i,j,sign]);zeros|=covered(q);change=True;break
        if change:break
       if change:break
      if not change:break
     claim='global_asymptotic' if len(zeros)==n else 'global_stable'
     if add(p,'lyapunov',claim=claim,chain=chain if claim=='global_asymptotic' else []):break
  out['status']='CERTIFIED_DISCOVERIES' if certs else 'UNKNOWN'
 except TimeoutError:out['status']='PARTIAL_BUDGET' if certs else 'UNKNOWN_BUDGET'
 except (ValueError,KeyError,TypeError,IndexError,AssertionError,ZeroDivisionError,OverflowError):out['status']='UNKNOWN_DOMAIN'
 out['work']=B.work;return out

def main():
 p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);p.add_argument('--audit');a=p.parse_args();t=json.loads(Path(a.task).read_text())
 if a.audit:
  c=json.loads(Path(a.audit).read_text());ok=verify(t,c);print(json.dumps({'accepted':ok}));return 0 if ok else 1
 print(json.dumps(run(t,a.seconds,a.budget),indent=2));return 0
if __name__=='__main__':raise SystemExit(main())
