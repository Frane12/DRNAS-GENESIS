import json,copy,random,collections
from pathlib import Path
import sympy as s
from perturbation_engine import run,audit,CATALOG
from junction_engine import verify
rng=random.Random(2301)
rows=[]; neg=0; references=0
for n in [2,3,4]:
 for j in range(12):
    mode=j%4;D=s.diag(*([-i-1 for i in range(n)] if mode in (0,1) else [0 if mode==2 else 1]+[-i-1 for i in range(1,n)]))
    T=s.eye(n)
    for _ in range(5):
        i,k=rng.sample(range(n),2);T[i,:]=T[i,:]+rng.choice([-3,-1,1,3])*T[k,:]
    A=T*D*T.inv();t={'kind':'linear','A':[[str(x) for x in r] for r in A.tolist()]};c=run(t)
    assert (c['status']=='CERTIFIED_EXPONENTIALLY_STABLE')==(mode in (0,1));references+=1
    rows.append((t,c))
for a in [-2,-1,0,1,2]:
 for w in [1,3]:
    t={'kind':'linear','A':[[a,-w],[w,a]]};c=run(t);assert (c['status']=='CERTIFIED_EXPONENTIALLY_STABLE')==(a<0);references+=1;rows.append((t,c))
for entry in json.loads(Path('junction_results.json').read_text())['rows']:
    src=entry['input'];t=dict(src,kind='horizon' if src['kind']=='effective' else 'closed');c=run(t)
    assert c['status']==entry['certificate']['status'];verify(src,entry['certificate']);references+=1;rows.append((t,c))
for w,e,om in [(1,0,3),(1,0,2),(1,'1/5',2),(1,'1/5',3),(1,'1/2',2),(1,'1/2',4),(4,'1/2',4),(4,0,3),(1,'1/10',2),(1,'1/10',5),(1,0,1),(4,'1/5',5)]:
    t={'kind':'periodic','w2':w,'epsilon':e,'omega':om};c=run(t);rows.append((t,c))
    if e==0:assert c['status']!='NUMERICAL_GROWTH';references+=1
    if e!=0 and om==2*(w**.5):assert c['status']=='NUMERICAL_GROWTH';references+=1
for t,c in rows:
    assert audit(t,c)['status']=='REPLAY_VERIFIED'
    bad=copy.deepcopy(c);bad['status']='FORGED'
    try:audit(t,bad)
    except ValueError:neg+=1
    else:raise AssertionError('forgery accepted')
assert run({'kind':'unknown'})['status']=='UNKNOWN_UNSUPPORTED'
assert run({'kind':'linear','A':[[-1]]},budget=1)['status']=='UNKNOWN_BUDGET'
counts=collections.Counter((t['kind'],c['status']) for t,c in rows)
methods=collections.Counter((m,d['status']) for t,c in rows for m,d in c['methods'].items())
result={'counts':{' / '.join(k):v for k,v in counts.items()},'method_counts':{' / '.join(k):v for k,v in methods.items()},'reference_checks':references,'replay_checks':len(rows),'tampered_rejected':neg,'rows':[{'input':t,'result':c} for t,c in rows]}
Path('perturbation_results.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))
t={'kind':'horizon','M':'1','C':'27/160'};Path('example_perturbation.json').write_text(json.dumps(t));Path('certificate_perturbation.json').write_text(json.dumps(run(t),indent=2))
