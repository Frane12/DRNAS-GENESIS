import json,copy,itertools
from backreaction import solve,audit
from pathlib import Path
rows=[]
for b,k in itertools.product([0,.001,.01,.1],[0,.01,.1,.3,1,3]):
 task=dict(beta=b,kappa=k,N=12,samples=1201);r=solve(task);v=audit(task,r,20,2000);rows.append(dict(result=r,audit=v))
 print(b,k,len(r['bounces']),r['final']['a_J'],r['max_log_dust_residual'],flush=True)
example=dict(beta=.001,kappa=.1,N=12,samples=1201)
r=solve(example);bad=copy.deepcopy(r);bad['final']['F']*=2
try:audit(example,bad,20,2000);raise RuntimeError('forgery accepted')
except AssertionError:pass
fine=solve(dict(example,samples=2401),budget=2500)
assert abs(fine['bounces'][0]['N']-r['bounces'][0]['N'])<1e-8
Path('backreaction_results.json').write_text(json.dumps(dict(rows=rows,refinement=fine,forgery_rejected=True),indent=2))
Path('example_backreaction.json').write_text(json.dumps(example,indent=2));Path('certificate_backreaction.json').write_text(json.dumps(r,indent=2))
