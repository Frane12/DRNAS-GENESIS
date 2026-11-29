import json,hashlib,random
from pathlib import Path
import sympy as s
from reasoning_engine import run,enc
from audit_reasoning import verify
x,y,z=s.symbols('x y z');rng=random.Random(82251);cases=[]
def add(name,task,want):cases.append(dict(name=name,task=task,expected=want))
def p(e,*vs):return enc(s.Poly(e,*vs))
for i in range(6):
 a=s.Rational(rng.randrange(-3,4),5)
 add('3d_square_'+str(i),dict(kind='nonnegative',n=3,box=[[-1,1]]*3,polynomial=p((x+y+z-a)**2*(2+x*y/2+z*z),x,y,z)),'CERTIFIED_NONNEGATIVE')
 add('3d_negative_'+str(i),dict(kind='nonnegative',n=3,box=[[-1,1]]*3,polynomial=p((x-a)**2+y*y+z*z-s.Rational(1,8),x,y,z)),'CERTIFIED_COUNTEREXAMPLE')
 add('3d_elimination_'+str(i),dict(kind='algebra',n=3,equations=[p(x*y-1,x,y,z),p(y*z-1,x,y,z),p(x*z,x,y,z)]),'CERTIFIED_INCONSISTENT')
# damped Duffing oscillator x'=v, v'=-kx-dv-bx^3
for d,k,b in [(1,1,1),(2,4,3),(3,2,-1),(1,9,2)]:
 add(f'duffing_{d}_{k}_{b}',dict(kind='nonlinear',n=2,radius='1/100',field=[p(y,x,y),p(-k*x-d*y-b*x**3,x,y)]),'CERTIFIED_LOCAL_ASYMPTOTIC')
rows=[]
for c in cases:
 r=run(c['task'],seconds=10,budget=3000);v=verify(c['task'],r);ok=v and r['status']==c['expected'];rows.append(dict(c,result=r,verified=v,correct=ok));print(c['name'],r['status'],ok,flush=True)
Path('reasoning_transfer_results.json').write_text(json.dumps({'scope':'additional assistant-authored development transfer, not independent blind','hashes':{p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in ['reasoning_engine.py','audit_reasoning.py','benchmark_reasoning_transfer.py']},'cases':rows},indent=2));print('TOTAL',sum(c['correct'] for c in rows),len(rows))
