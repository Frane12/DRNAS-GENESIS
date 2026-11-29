"""Frozen-engine transfer pilot: Euler top and sheared dissipative systems."""
import json,random,hashlib
from pathlib import Path
import sympy as s
from benchmark_discovery import task
from discovery_engine import run
from audit_discovery import digest,verify
rng=random.Random(2627);x,y,z=s.symbols('x y z');rows=[]
for k in range(6):
 A,B,C=sorted(rng.sample(range(1,40),3))
 t=task((x,y,z),((B-C)*y*z,(C-A)*z*x,(A-B)*x*y),2)
 rows.append({'family':'Euler top in angular momentum','task':t,'expected':'two independent invariants'})
 # A sheared globally asymptotically stable decoupled system: u'= -a*u^3, v'= -b*v^3; x=u,y=v+k*u.
 a,b=rng.sample(range(1,20),2);j=k+1
 t=task((x,y),(-a*x**3,-b*(y-j*x)**3-j*a*x**3),4)
 rows.append({'family':'sheared nonhyperbolic system','task':t,'expected':'global_asymptotic'})
assert len({digest(r['task']) for r in rows})==len(rows)
for row in rows:
 r=run(row['task']);assert all(verify(row['task'],c) for c in r['certificates']);row['result']=r
 row['success']=sum(c['kind']=='invariant' for c in r['certificates'])>=2 if row['family'].startswith('Euler') else any(c.get('claim')=='global_asymptotic' for c in r['certificates'])
 print(row['family'],row['success'],r['status'],flush=True)
Path('discovery_transfer_results.json').write_text(json.dumps(rows,indent=2))
