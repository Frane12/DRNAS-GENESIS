import itertools, json, copy, math
from pathlib import Path
from collections import Counter
from constraint_engine import classify,verify,simulate
rows=[]; negatives=0
# Development factorial panel; includes no-matter and invalid starting conditions.
for k,l,m,a0 in itertools.product([-1,0,1],['0','1/16','1/4','1/3','1'],['0','1/8','1/2','2/3','1','2','4'],['1/10','4']):
    task={'k':k,'lambda':l,'mu':m,'a0':a0};c=classify(task);v=verify(task,c)
    bad=copy.deepcopy(c);bad['status']='BOUNCE_CERTIFIED' if c['status']!='BOUNCE_CERTIFIED' else 'NO_BOUNCE_ON_BRANCH'
    try:verify(task,bad)
    except ValueError:negatives+=1
    else:raise AssertionError('forgery accepted')
    rows.append(dict(input=task,certificate=c,audit=v))
counts=Counter(r['certificate']['status'] for r in rows)
# Integrate all certified cases with two methods, independently check root and constraint.
sims=[]
for r in rows:
    if r['certificate']['status']!='BOUNCE_CERTIFIED':continue
    task=r['input'];x=simulate(task);y=simulate(task,'Radau')
    assert abs(x['a_min']-x['root'])<1e-8 and abs(y['a_min']-x['root'])<1e-8
    assert abs(x['bounce_time']-y['bounce_time'])<1e-7
    assert max(x['max_constraint_residual'],y['max_constraint_residual'])<1e-8
    assert x['nec_at_bounce']>=0 and x['sec_at_bounce']<0
    sims.append(dict(input=task,primary=x,secondary=y))
print(counts, 'negative',negatives,'simulations',len(sims),flush=True)
print('max residual',max(max(s['primary']['max_constraint_residual'],s['secondary']['max_constraint_residual']) for s in sims),flush=True)
example={'k':1,'lambda':'1/3','mu':'1/2','a0':'4'}
print(next(s['primary'] for s in sims if s['input']==example),flush=True)
Path('constraint_results.json').write_text(json.dumps(dict(counts=counts,negative_rejected=negatives,rows=rows,simulations=sims),indent=2))
Path('example_constraint.json').write_text(json.dumps(example,indent=2));Path('certificate_constraint.json').write_text(json.dumps(classify(example),indent=2))
