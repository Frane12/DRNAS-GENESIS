"""Deterministic developmental panel; targets checked after discovery, not passed in."""
import json,random,copy,hashlib
from collections import Counter
from pathlib import Path
import sympy as s
from discovery_engine import run
from reasoning_engine import enc
from audit_discovery import verify,digest,lie,positive_even,covered
from audit_reasoning import parse,scale

def task(x,fs,d):return {'n':len(x),'degree':d,'field':[enc(s.Poly(f,*x)) for f in fs]}
def panel(seed=2601):
 rng=random.Random(seed);x,y,z,w=s.symbols('x y z w');items=[]
 def add(name,expected,xx,fs,d=4):items.append({'family':name,'expected':expected,'task':task(xx,fs,d)})
 for i in range(8):
  a,b,c=rng.sample(range(1,100),3)
  add('Hamiltonian','invariant',(x,y),(a*y,-b*x-c*x**3))
  add('damped Hamiltonian','global_asymptotic',(x,y),(a*y,-b*x-c*x**3-i*y-y))
  add('nonhyperbolic','global_asymptotic',(x,y,z),(-a*x**3-b*x*y*y,-b*y**3-c*y*z*z,-c*z**5),4)
  k=i+1;add('mixed-coordinate oscillator','invariant',(x,y),(a*(y-k*x),k*a*(y-k*x)-b*x),2)
  add('population balance','invariant',(x,y,z),(-a*x*y,a*x*y-b*y,b*y),2)
  add('expanding negative control','unknown',(x,y),(a*x,b*y+c*y**3),4)
 for i in range(4):
  a,b,c=rng.sample(range(1,20),3);add('coupled Hamiltonian 4D','invariant',(x,y,z,w),(z,w,-(a+c)*x+c*y,c*x-(b+c)*y),2)
 return items

def main():
 items=panel();assert len({digest(i['task']) for i in items})==len(items)
 Path('discovery_panel.json').write_text(json.dumps(items,indent=2));rows=[];stats=Counter();tamper=0;certcount=0
 for row in items:
  t=row['task'];r=run(t,20,2000);cs=r['certificates'];n=t['n'];fs=[parse(f,n) for f in t['field']];p={tuple(2 if i==j else 0 for i in range(n)):1 for j in range(n)};D=scale(lie(p,fs),-1);base=positive_even(D) and len(covered(D))==n
  assert all(verify(t,c) for c in cs)
  for c in cs:
   certcount+=1
   for field in ['polynomial','lie','task_sha256']:
    bad=copy.deepcopy(c)
    if field=='task_sha256':bad[field]='0'*64
    else:bad[field].append(['1',[0]*n])
    assert not verify(t,bad),(field,c);tamper+=1
   if c['kind']=='lyapunov' and c['chain']:
    bad=copy.deepcopy(c);bad['chain']=[];assert not verify(t,bad);tamper+=1
  expected=row['expected'];ok=(any(c['kind']=='invariant' for c in cs) if expected=='invariant' else any(c.get('claim')=='global_asymptotic' for c in cs) if expected=='global_asymptotic' else not cs)
  stats['matches']+=ok;stats['unknown']+=not cs;stats['discovered']+=bool(cs);stats['invariant_tasks']+=any(c['kind']=='invariant' for c in cs);stats['monomial_tasks']+=r.get('monomial_invariants',0)>0;stats['asymptotic_tasks']+=any(c.get('claim')=='global_asymptotic' for c in cs);stats['baseline_strict']+=base;stats['lasalle_tasks']+=any(c.get('chain') for c in cs)
  rows.append(dict(row,result=r,expected_match=ok,baseline_strict=base));print(row['family'],r['status'],len(cs),ok,flush=True)
 result={'stats':dict(stats),'certificates':certcount,'tampered_rejected':tamper,'rows':rows,'source_hashes':{f:hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in ['discovery_engine.py','audit_discovery.py','benchmark_discovery.py']}}
 Path('discovery_results.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))
if __name__=='__main__':main()
