import json,copy,random
from pathlib import Path
import sympy as s
from discovery_engine import run,enc
from audit_discovery import verify,digest
rng=random.Random(3217); rows=[]; tamper=[]
x=s.Matrix(s.symbols('u v')); u,v=x
def task(f,d):return dict(n=2,degree=d,field=[enc(s.Poly(z,*x)) for z in f])
def case(name,t,expected):
 r=run(t,8,5000); assert all(verify(t,c) for c in r['certificates'])
 st=any(c.get('claim')=='global_asymptotic' for c in r['certificates']); assert st==expected,(name,r)
 rows.append(dict(name=name,expected=expected,stable=st,status=r['status'],task=t,certificates=r['certificates']))
 for c in r['certificates']:
  if c.get('method')!='triangular_sos':continue
  for mode in ('map','a','b','forcing','lie','polynomial','field','claim'):
   cc=copy.deepcopy(c);tt=copy.deepcopy(t)
   if mode=='map':cc['map'][0]=copy.deepcopy(cc['map'][1])
   elif mode in ('a','b'):cc[mode]='-1'
   elif mode=='forcing':cc['forcing'][0][1]='0'
   elif mode in ('lie','polynomial'):cc[mode].append(['1',[2,0]])
   elif mode=='claim':cc['claim']='global_stable'
   else:tt['field'][0].append(['1/'+str(10**100),[1,0]]);cc['task_sha256']=digest(tt)
   assert not verify(tt,cc),(name,mode);tamper.append(dict(name=name,mode=mode,accepted=False))
for m in (2,3):
 for i in range(8):
  a=rng.choice([1,2,3]); b=m*a;c=rng.choice([-30,-7,5,17]); f=s.Matrix([-a*u,-b*v+c*u**m]); T=s.Matrix([[1,rng.choice([-3,-1,2,4])],[rng.choice([0,1]),1]]) if i else s.eye(2)
  if T.det()==0:T=s.Matrix([[2,1],[1,1]])
  g=(T*f).subs(dict(zip(x,T.inv()*x)),simultaneous=True).applyfunc(s.expand)
  case(f'resonant_{m}_{i}',task(g,2*m),True)
for i in range(4):
 a=i+1;b=2*a;f=s.Matrix([-a*u,-b*v+5*u**2-7*u**3]);T=s.Matrix([[2,1],[1,1]])
 case(f'mixed_{i}',task((T*f).subs(dict(zip(x,T.inv()*x)),simultaneous=True).applyfunc(s.expand),6),True)
for m in (2,3):
 case(f'unstable_{m}',task([-u,v+10*u**m],2*m),False)
 case(f'local_only_{m}',task([-u+u**3,-m*v+10*u**m],2*m),False)
 case(f'neutral_{m}',task([-u,10*u**m],2*m),False)
summary=dict(cases=len(rows),stable=sum(r['stable'] for r in rows),triangular=sum(any(c.get('method')=='triangular_sos' for c in r['certificates']) for r in rows),controls=sum(not r['expected'] for r in rows),tamper=len(tamper),false_accept=sum(r['accepted'] for r in tamper)); print(summary); Path(__file__).with_name('results_x3.json').write_text(json.dumps(dict(summary=summary,rows=rows,tamper=tamper),indent=2))
