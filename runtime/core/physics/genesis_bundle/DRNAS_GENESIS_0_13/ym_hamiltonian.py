"""Exact YM130 Hamiltonian field generator (not an ODE trajectory verifier)."""
import argparse,json
from pathlib import Path
import sympy as s
from nhc import digest
from nhc_schema import rational

def inputs(t):
 if type(t) is not dict or set(t)!={'terms','k','omega'}:raise ValueError('task')
 k=rational(t['k']);w=rational(t['omega']);k=s.Rational(k);w=s.Rational(w)
 if k<0 or w<=0:raise ValueError('domain')
 rows=t['terms']; seen=set()
 if type(rows) is not list or not 1<=len(rows)<=7:raise ValueError('terms')
 for row in rows:
  if type(row) is not list or len(row)!=3 or any(type(i) is not int for i in row):raise ValueError('term')
  a,b,c=row
  if min(a,b)<0 or a+b not in (2,3) or c not in (-1,1) or (a,b) in seen:raise ValueError('monomial')
  seen.add((a,b))
 return rows,k,w

def run(t):
 rows,k,w=inputs(t);x,y,u,v=s.symbols('x y u v');z=(x,y,u,v)
 p=sum(c*x**a*y**b for a,b,c in rows)
 H=(u*u+v*v+x*x+w*w*y*y)/2+k*p*p
 f=[u,v,-s.diff(H,x),-s.diff(H,y)]
 def encode(e):return [[str(c),list(powers)] for powers,c in sorted(s.Poly(e,*z).terms()) if c]
 lie=s.expand(sum(s.diff(H,q)*dq for q,dq in zip(z,f)))
 if lie!=0:raise ValueError('not conserved')
 return {'task_sha256':digest(t),'status':'HAMILTONIAN_CONSERVATION','field':[encode(e) for e in f],'lie':encode(lie)}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds');p.add_argument('--budget');a=p.parse_args()
 try:print(json.dumps(run(json.loads(Path(a.task).read_text()))))
 except (ValueError,TypeError,KeyError,ArithmeticError):print('{"status":"UNKNOWN"}')
