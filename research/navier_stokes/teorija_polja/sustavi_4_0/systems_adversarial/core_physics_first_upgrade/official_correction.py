"""Evaluate exact-RHS-plus-correction without modifying native discovery."""
import json,sys
from pathlib import Path
import ourphysics as q
from correction_upgrade import arrays,metrics
folder=Path(sys.argv[1])
raw=json.loads((folder/'results.json').read_bytes())
load=lambda n:json.loads((folder/n/'physics_first.json').read_bytes())['rows']
source=load('coarse');cut=raw['discovery']['frozen']['split'];x,y,R0,delta,*_=arrays(source[:cut+1],'native')
f=q.discovery.synthesize(x,(y-R0)/delta)
plan={'holdout_base':load('coarse')[cut:],'holdout_time':load('half_dt')[::2][cut:],'holdout_space':load('fine')[::2][cut:],'probe_base':load('probe_0'),'probe_time':load('probe_0_time')[::2],'probe_space':load('probe_0_space'),'viscosity':load('probe_0_viscosity')}
out={'frozen':f,'scope':'research only; correction trained on same original coarse prefix','rows':{}}
for name,rows in plan.items():
 x,y,R0,delta,*_=arrays(rows,'native');a=dict(rhs_baseline=metrics(R0,rows),zero_acceleration=metrics(R0*0,rows))
 for fam,model in f['models'].items():a[fam]=metrics(R0+delta*q.discovery.predict(model,x),rows)
 out['rows'][name]=a
Path('default_campaign_correction.json').write_text(json.dumps(out,indent=2)+'\n')
