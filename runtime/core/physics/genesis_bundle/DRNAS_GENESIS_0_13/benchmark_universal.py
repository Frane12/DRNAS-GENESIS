import random,json,copy,collections,time
from pathlib import Path
import sympy as s
from universal_engine import run,encode
from audit_universal import verify
rng=random.Random(241127)
panel=[]
def add(t,stable,group):panel.append((t,stable,group))
# Known spectra transformed by independently generated invertible integer similarities.
for domain in ('continuous','discrete'):
 for n in (2,3,4):
  for j in range(12):
   stable=j%3!=2
   if domain=='continuous': vals=[-i-1 for i in range(n)];vals[0]=vals[0] if stable else j%2
   else:vals=[s.Rational(i+1,n+1) for i in range(n)];vals[0]=vals[0] if stable else [-1,1,s.Rational(3,2)][(j//3)%3]
   T=s.eye(n)
   for _ in range(5):
    i,k=rng.sample(range(n),2);T[i,:]=T[i,:]+rng.choice([-2,-1,1,2])*T[k,:]
   A=T*s.diag(*vals)*T.inv();add({'A' if domain=='continuous' else 'B':encode(A)},stable,domain)
# Damped oscillator roots fixed analytically: (lambda+r)(lambda+s).
# Mix independent modes by congruence, preserving equation under coordinate change.
for n in (1,2,3):
 for j in range(8):
  stable=j%4!=3;rs=[(rng.randint(1,4),rng.randint(1,4)) for _ in range(n)]
  if not stable:rs[0]=(-1,2)
  T=s.eye(n)
  if n>1:
   for _ in range(3):
    i,k=rng.sample(range(n),2);T[i,:]=T[i,:]+rng.choice([-1,1])*T[k,:]
  M=T.T*T;D=T.T*s.diag(*[r+z for r,z in rs])*T;K=T.T*s.diag(*[r*z for r,z in rs])*T
  add({k:encode(v) for k,v in [('M',M),('D',D),('K',K)]},stable,'second_order')
# Complex eigenpair controls, including exactly marginal cases.
for a in [-2,-1,0,1,2]:
 for b in [1,2]:
  add({'A':[[a,-b],[b,a]]},a<0,'continuous_complex')
for a,b in [(0,'1/2'),('3/5','4/5'),('1/2','1/2'),(0,2)]:
 add({'B':[[a,str(-s.Rational(b))],[b,a]]},s.Rational(a)**2+s.Rational(b)**2<1,'discrete_complex')
# Freeze before running: expected labels withheld from solver.
Path('universal_panel.json').write_text(json.dumps([{'input':t,'expected_stable':bool(b),'group':g} for t,b,g in panel],indent=2))
rows=[];start=time.monotonic();counts=collections.Counter();methods=collections.Counter();forgeries=0
for i,(t,b,g) in enumerate(panel):
 c=run(t);ok=verify(t,c);assert ok,(i,t,c)
 assert (c['status']=='CERTIFIED_STABLE')==b,(i,t,c)
 counts[(g,c['status'])]+=1;methods[c['method']]+=1
 # Mutate proof payload rather than only a label.
 bad=copy.deepcopy(c)
 if c['status']=='CERTIFIED_STABLE':bad['P'][0][0]='-1'
 elif c['method']=='quadratic_stability_test':bad['margins'][0]=str(s.Rational(bad['margins'][0])+1)
 else:bad['v_re']=['0']*len(c['v_re']);bad['v_im']=['0']*len(c['v_im'])
 assert not verify(t,bad);forgeries+=1
 # source binding rejection
 bad=copy.deepcopy(c);bad['task_sha256']='0'*64;assert not verify(t,bad);forgeries+=1
 rows.append({'input':t,'group':g,'expected_stable':bool(b),'certificate':c})
 if i%20==0:print('verified',i+1,flush=True)
controls=[]
for t,budget,expected in [({'nonlinear':'unsupported'},10,'UNKNOWN_UNSUPPORTED'),({'M':[[0]],'D':[[1]],'K':[[1]]},10,'UNKNOWN_DOMAIN'),({'A':[[-1,100],[0,-2]]},1,'UNKNOWN_BUDGET')]:
 c=run(t,budget=budget);assert c['status']==expected;assert not verify(t,c);controls.append({'input':t,'status':c['status']})
result={'count':len(panel),'counts':{' / '.join(k):v for k,v in counts.items()},'methods':dict(methods),'independent_verified':len(rows),'forgeries_rejected':forgeries,'controls':controls,'seconds':time.monotonic()-start,'rows':rows}
Path('universal_results.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))
