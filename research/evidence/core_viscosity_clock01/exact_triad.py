from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import json,sys
# Exact complex arithmetic as rational pairs.
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(a,s):return (a[0]*s,a[1]*s)
def cj(a):return (a[0],-a[1])
zero=(F(0),F(0)); zvec=(zero,)*3
def addv(a,b):return tuple(add(x,y) for x,y in zip(a,b))
def sv(a,s):return tuple(scale(x,s) for x in a)
def dot(k,v):
 out=zero
 for x,y in zip(k,v):out=add(out,scale(y,x))
 return out
def realdot(a,b):return sum(mul(cj(x),y)[0] for x,y in zip(a,b))
def k2(k):return sum(i*i for i in k)
def proj(k,v):
 if not k2(k):return v
 q=scale(dot(k,v),F(1,k2(k)))
 return tuple(add(a,scale(q,-ki)) for ki,a in zip(k,v))
def B(a,b):
 # - Leray projection of a dot grad b
 d=defaultdict(lambda:zvec)
 for p,ap in a.items():
  for q,bq in b.items():
   k=tuple(i+j for i,j in zip(p,q)); g=mul((F(0),F(-1)),dot(q,ap)); d[k]=addv(d[k],tuple(mul(g,x) for x in bq))
 return {k:proj(k,v) for k,v in d.items() if any(x!=zero for x in v)}
def sumfields(*ds):
 out=defaultdict(lambda:zvec)
 for d in ds:
  for k,v in d.items():out[k]=addv(out[k],v)
 return dict(out)
def heat(a,nu):return {k:sv(v,-nu*k2(k)) for k,v in a.items()}
def gradip(a,b):return sum(k2(k)*realdot(v,b.get(k,zvec)) for k,v in a.items())
u={}
def put(k,i,a):
 v=list(u.get(k,zvec));v[i]=add(v[i],a);u[k]=tuple(v)
for a in [-1,1]:
 put((0,a,0),0,(F(0),F(-2*a)))
 put((0,0,a),0,(F(1,4),F(0)))
 put((0,0,a),1,(F(0),F(-a,4)))
 put((a,0,0),2,(F(2),F(0)))
 for b in [-1,1]:put((a,b,0),2,(F(-a*b),F(0)))
assert all(dot(k,v)==zero for k,v in u.items())
E=sum(realdot(v,v) for v in u.values())/2
Z=gradip(u,u)/2
Q=sum(k2(k)**2*realdot(v,v) for k,v in u.items())
P=gradip(u,B(u,u))
assert (E,Z,P,Q)==(F(81,8),F(97,8),F(16),F(129,4))
print('E,Z,P,Q',E,Z,P,Q,'nu*',P/Q)
rows=[]; nus=[F(1),F(1,2),P/Q,F(1,4),F(1,8),F(2,25),F(1,16),P/Q+F(1,1000),P/Q-F(1,1000)]
for nu in nus:
 ut=sumfields(B(u,u),heat(u,nu)); utt=sumfields(B(ut,u),B(u,ut),heat(ut,nu)); zp=gradip(u,ut); zpp=gradip(ut,ut)+gradip(u,utt)
 assert zp==P-nu*Q
 assert zpp==F(193,2)*nu*nu-160*nu+83
 print('nu',nu,'Zprime',zp,'Zsecond',zpp,float(zpp));rows.append(dict(nu=str(nu),Zprime=str(zp),Zsecond=str(zpp)))
 if nu==P/Q: assert zp==0 and zpp==F(455507,16641)>0
# The CNFs classify only exact initial Fourier derivatives on the finite viscosity set.
# They do not prove the continuity/localization argument or any future PDE statement.
out=Path(sys.argv[1] if len(sys.argv)>1 else 'evidence')
out.mkdir(parents=True,exist_ok=True)
ids={nu:i+1 for i,nu in enumerate(nus)}
vs=list(ids.values()); base=[vs]+[[-a,-b] for a,b in combinations(vs,2)]
def pick(f):return [ids[nu] for nu,row in zip(nus,rows) if f(nu,F(row['Zprime']),F(row['Zsecond']))]
neg=pick(lambda n,p,q:p<0);pos=pick(lambda n,p,q:p>0);zero1=pick(lambda n,p,q:p==0)
pos2=pick(lambda n,p,q:q>0);nonpos2=pick(lambda n,p,q:q<=0)
tests={
 'critical_acceleration_positive':([zero1,pos2],'SAT'),
 'critical_acceleration_nonpositive':([zero1,nonpos2],'UNSAT'),
 'initial_decay_positive_acceleration':([neg,pos2],'SAT'),
 'above_critical_initial_growth':([pick(lambda n,p,q:n>P/Q),pos],'UNSAT'),
 'below_critical_initial_decay':([pick(lambda n,p,q:n<P/Q),neg],'UNSAT'),
 'initial_growth_exists':([pos],'SAT'),
}
report={}
for name,(extra,status) in tests.items():
 clauses=base+extra
 witnesses=[str(nu) for nu in nus if all(any((v==ids[nu]) if v>0 else (-v!=ids[nu]) for v in c) for c in clauses)]
 assert bool(witnesses)==(status=='SAT')
 (out/(name+'.cnf')).write_text(f'p cnf {len(ids)} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
 report[name]={'expected':status,'witnesses':witnesses}
(out/'exact_triad.json').write_text(json.dumps({'E':str(E),'Z':str(Z),'P':str(P),'Q':str(Q),'nu_critical':str(P/Q),'rows':rows,'queries':report},indent=2))
print('PASS: exact rational initial Fourier derivatives and finite classifications')
