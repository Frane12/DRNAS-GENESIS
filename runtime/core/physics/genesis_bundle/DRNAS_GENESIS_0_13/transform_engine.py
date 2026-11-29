"""Recover rational linear projections and polynomial triangular conjugacies of planar ODEs."""
import argparse,json,time
from pathlib import Path
import sympy as s
from reasoning_engine import Budget,rat,enc
from audit_transform import verify,classify
from audit_discovery import digest
from audit_reasoning import parse
x,y,u,v,z,k=s.symbols('x y u v z k')
def terms(p,xy):return enc(s.Poly(p,*xy))
def read(p):
 if len(p)>128 or any(len(e)!=2 or any(type(i)!=int or i<0 for i in e) or sum(e)>9 for _,e in p):raise ValueError('field domain')
 return s.expand(sum(rat(c)*x**e[0]*y**e[1] for c,e in p))
def projections(f,B):
 # l=x+k*y, autonomy iff directional derivative along kernel l vanishes.
 expr=s.Poly(s.expand(-k*s.diff(f[0]+k*f[1],x)+s.diff(f[0]+k*f[1],y)),x,y)
 coeff=[s.Poly(c,k,domain=s.QQ) for c in expr.coeffs() if c!=0];B.tick()
 if not coeff:roots=[s.S(0),s.S(1)]
 else:
  g=coeff[0]
  for p in coeff[1:]:g=s.gcd(g,p)
  roots=list(s.polys.polytools.ground_roots(g))
 for q in sorted(roots):yield (s.S(1),q)
 if s.diff(f[1],x)==0:yield (s.S(0),s.S(1))
def run(t,seconds=20,budget=2000):
 B=Budget(seconds,budget);out={'status':'UNKNOWN','certificates':[],'work':0,'attempts':[]}
 try:
  if t['n']!=2 or len(t['field'])!=2:raise ValueError('only planar polynomial systems')
  f=list(map(read,t['field']));
  for l in projections(f,B):
   B.tick();M=s.Matrix([l,[0,1] if l[0] else [1,0]]);I=M.inv();X=I*s.Matrix([u,v]);sub=dict(zip((x,y),X));fuv=[s.expand(p.subs(sub,simultaneous=True)) for p in M*s.Matrix(f)];g,h=fuv
   if g.has(v):continue
   d=s.Poly(h,v).degree();ps=[]
   if d==s.S.NegativeInfinity or d==0:
    # v'=0 or v'=h(u); solve for shift making second derivative zero
    d=0
   if d>=2:
    lead=s.Poly(h,v).LC();a=s.Poly(h,v).nth(d-1)
    if not lead.has(u):ps.append(s.expand((a-a.subs(u,0))/(d*lead)))
   elif d<=1:
    b=s.Poly(h,v).nth(1);q=s.Poly(h,v).nth(0)
    if not b.has(u):
     cs=s.symbols('c1:4');p=sum(c*u**i for i,c in enumerate(cs,1));eq=s.Poly(s.expand(q+s.diff(p,u)*g-b*p-q.subs(u,0)),u)
     sol=s.linsolve(eq.all_coeffs(),cs)
     if sol!=s.EmptySet:
      vals=next(iter(sol));free=set().union(*(w.free_symbols for w in vals));ps.append(s.expand(p.subs(dict(zip(cs,[w.subs(dict.fromkeys(free,0)) for w in vals])),simultaneous=True)))
   ps.insert(0,s.S(0))
   for p in dict.fromkeys(ps):
    B.tick()
    if s.Poly(p,u).degree()>3:continue
    j=s.expand((h+s.diff(p,u)*g).subs(v,z-p))
    out['attempts'].append({'projection':list(map(str,l)),'shear':str(p),'autonomous':not j.has(u)})
    if j.has(u):continue
    U,V=M*s.Matrix([x,y]);T=[U,s.expand(V+p.subs(u,U))];Inv=I*s.Matrix([u,v-p]);gs=[g,j.subs(z,v)];normal=[terms(a,(u,v)) for a in gs]
    c={'task_sha256':digest(t),'forward':[terms(a,(x,y)) for a in T],'inverse':[terms(a,(u,v)) for a in Inv],'normal_field':normal,'claim':classify([parse(a,2,9) for a in normal])}
    if verify(t,c):
     out['certificates'].append(c);out['status']='CERTIFIED';out['work']=B.work;return out
 except TimeoutError:out['status']='UNKNOWN_BUDGET'
 except (ValueError,KeyError,TypeError,IndexError,OverflowError,ZeroDivisionError):out['status']='UNKNOWN_DOMAIN'
 out['work']=B.work;return out

def main():
 p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);p.add_argument('--audit');a=p.parse_args();t=json.loads(Path(a.task).read_text())
 if a.audit:
  ok=verify(t,json.loads(Path(a.audit).read_text()));print(json.dumps({'accepted':ok}));return 0 if ok else 1
 print(json.dumps(run(t,a.seconds,a.budget),indent=2));return 0
if __name__=='__main__':raise SystemExit(main())
