import json
from pathlib import Path
from fractions import Fraction as Q
from universal_engine import run
from audit_universal import verify
# x'' + 2x' + 4x=0: roots -1 +- i sqrt(3), exact.
# Forward Euler B=I+hA: squared spectral radius 1-2h+4h².
# Backward Euler inverse: squared spectral radius 1/(1+2h+4h²).
rows=[]
for h in map(Q,['1/100','1/10','1/4','49/100','1/2','51/100','3/4','1','2']):
 for method in ['forward','backward']:
  if method=='forward':B=[[1,h],[-4*h,1-2*h]];r=1-2*h+4*h*h
  else:
   den=1+2*h+4*h*h;B=[[(1+2*h)/den,h/den],[-4*h/den,1/den]];r=1/den
  task={'B':[[str(v) for v in rr] for rr in B]};c=run(task)
  ok=verify(task,c);expected=r<1
  if ok:assert (c['status']=='CERTIFIED_STABLE')==expected
  rows.append(dict(method=method,h=str(h),spectral_radius_squared=str(r),expected_stable=expected,status=c['status'],verified=ok,input=task,certificate=c))
Path('transfer_initial.json').write_text(json.dumps(rows,indent=2));print([(x['method'],x['h'],x['status']) for x in rows])
