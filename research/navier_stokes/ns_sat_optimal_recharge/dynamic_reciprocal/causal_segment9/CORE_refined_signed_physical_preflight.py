#!/usr/bin/env python3
"""High-grid signed diagnostic preflight on unchanged actual accepted datum and one actual snapshot."""
import sys,json,time,numpy as np
from pathlib import Path
import CORE_same_seed_physical_viscosity_ladder as old
import CORE_same_seed_refined_signed_physical_history as new
from CORE_adverse_pressure_actual_3D_stress import canonical,embed
seed=json.load(open(sys.argv[1]));assert canonical(seed['modes'])==seed['field_sha']
nu=seed['chosen']['nu'];data={}
for N in (48,96):
 u=embed(seed['modes'],N);K=(N-1)//3;t=time.monotonic();a=new.physical(u,N,K,0.,nu)
 data[str(N)]={'new':a,'elapsed':time.monotonic()-t}
 if N==48:
  b=old.physical(u,N,K,0.,nu)
  err={k:abs(a[k]-b[k])/max(1.,abs(a[k]),abs(b[k])) for k in ('U','Z','A','P','Pprime','A_prime','B','Bprime','Cp','Cpprime','K','Kprime','p0','pw','pb','Db','Dbprime','I','Iprime')}
  err.update({k:abs(a['pressure_jerk'][k]-b['pressure_jerk'][k]) for k in ('p0_t','pw_t')})
  assert max(err.values())<1e-9,(err,a,b)
  data[str(N)]['old_comparison']=err
 print('REFINED_SIGNED_PREFLIGHT',N,json.dumps(data[str(N)]),flush=True)
r=next(Path(sys.argv[2]).rglob('report.json'));report=json.load(open(r));assert report['field_sha']==seed['field_sha'];row=report['rows'][-1]
with np.load(r.parent/'fields'/row['field_file']) as xx:u=xx['uh']
a=new.physical(u,48,15,row['t'],nu);b=old.physical(u,48,15,row['t'],nu);err={k:abs(a[k]-b[k])/max(1.,abs(a[k]),abs(b[k])) for k in ('U','Z','A','P','Pprime','A_prime','B','Bprime','Cp','Cpprime','K','Kprime','p0','pw','pb','Db','Dbprime','I','Iprime')}
err.update({k:abs(a['pressure_jerk'][k]-b['pressure_jerk'][k]) for k in ('p0_t','pw_t')});assert max(err.values())<1e-9,(err,a,b)
data['actual_late_snapshot']={'t':row['t'],'new':a,'old_comparison':err}
print('REFINED_SIGNED_PREFLIGHT_LATE',json.dumps(data['actual_late_snapshot']),flush=True)
json.dump(data,open('preflight.json','w'),sort_keys=True)
