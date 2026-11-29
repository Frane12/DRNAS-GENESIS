import json,random,hashlib,copy
from pathlib import Path
import sympy as s
from reasoning_engine import run,enc,bernstein,poly,box
from audit_reasoning import verify

def panel(seed):
 rng=random.Random(seed);x,y=s.symbols('x y');rows=[]
 def add(name,t,want):rows.append(dict(name=name,task=t,expected=want))
 def terms(p,*vs):return enc(s.Poly(p,*vs))
 for i in range(12):
  a=s.Rational(rng.randint(-5,5),7);b=s.Rational(rng.randint(-5,5),7);c=s.Rational(rng.randint(1,5),20)
  for name,p,want in [('positive',(x-a)**2+(y-b)**2+c,'CERTIFIED_NONNEGATIVE'),('zero_set',(x+y-a)**2*(2+x*y/2),'CERTIFIED_NONNEGATIVE'),('negative',(x-a)**2+(y-b)**2-c,'CERTIFIED_COUNTEREXAMPLE')]:
   add(name+str(i),dict(kind='nonnegative',n=2,box=[[-1,1],[-1,1]],polynomial=terms(p,x,y)),want)
  a=rng.randint(1,5);b=rng.randint(1,4);d=rng.randint(4,9);k=rng.randint(1,7)
  add('nonlinear'+str(i),dict(kind='nonlinear',n=2,radius='1/1000',field=[terms(p,x,y) for p in [-a*x+d*y+x*y/10,-b*y+y*y/10]]),'CERTIFIED_LOCAL_ASYMPTOTIC')
  add('inconsistent'+str(i),dict(kind='algebra',n=2,equations=[terms(x*y-k,x,y),terms(x,x,y)]),'CERTIFIED_INCONSISTENT')
  add('cubic'+str(i),dict(kind='linear',system={'A':[[0,0,k+1],[1,0,0],[0,1,0]]}),'CERTIFIED_NOT_STRICTLY_STABLE')
  add('discrete'+str(i),dict(kind='linear',system={'B':[['1/2',k,0],[0,'1/3',k],[0,0,'-1/2']]}),'CERTIFIED_STABLE')
 add('nonlinear_nonhyperbolic',dict(kind='nonlinear',n=1,radius=1,field=[[[-1,[3]]]]),'UNKNOWN')
 add('consistent_equations',dict(kind='algebra',n=2,equations=[terms(x*y-1,x,y),terms(x-1,x,y)]),'UNKNOWN')
 add('nonlinear_unstable',dict(kind='nonlinear',n=1,radius=1,field=[[[1,[1]]]]),'UNKNOWN')
 return rows

def main():
 rows=panel(251127);Path('reasoning_panel.json').write_text(json.dumps(rows,indent=2));out=[]
 for r in rows:
  t=r['task'];c=run(t,seconds=8,budget=3000);ok=verify(t,c);expected=r['expected'];correct=c['status']==expected and (ok if expected!='UNKNOWN' else not ok);tampered=[]
  if ok:
   bad=copy.deepcopy(c);bad['task_sha256']='0'*64;tampered.append(not verify(t,bad));bad=copy.deepcopy(c);kind=t['kind']
   if kind=='nonnegative':bad['status']='CERTIFIED_NONNEGATIVE' if c['status']=='CERTIFIED_COUNTEREXAMPLE' else 'CERTIFIED_COUNTEREXAMPLE'
   if kind=='linear':bad['status']='CERTIFIED_STABLE' if c['status']!='CERTIFIED_STABLE' else 'CERTIFIED_NOT_STRICTLY_STABLE'
   if kind=='nonlinear':bad['P'][0][0]='-1'
   if kind=='algebra':bad['multipliers']=[[] for _ in bad['multipliers']]
   tampered.append(not verify(t,bad))
  baseline=None
  if t['kind']=='nonnegative':
   x=s.symbols('x:'+str(t['n']));baseline=bool(bernstein(poly(t['polynomial'],x),box(t['box'],len(x)))>=0)
  out.append(dict(r,result=c,verified=ok,correct=correct,tampered_rejected=tampered,single_bernstein=baseline));print(r['name'],c['status'],correct,c.get('work'),flush=True)
 result={'scope':'fixed synthetic developmental generator; not blind','hashes':{p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in ['reasoning_engine.py','audit_reasoning.py','benchmark_reasoning.py','reasoning_panel.json']},'cases':out};Path('reasoning_results.json').write_text(json.dumps(result,indent=2));print('SUMMARY',sum(r['correct'] for r in out),len(out),sum(r['verified'] for r in out),sum(sum(r['tampered_rejected']) for r in out),sum(len(r['tampered_rejected']) for r in out),flush=True)
if __name__=='__main__':main()
