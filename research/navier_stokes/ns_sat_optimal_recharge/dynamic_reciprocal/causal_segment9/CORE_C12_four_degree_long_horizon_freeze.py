#!/usr/bin/env python3
"""Frozen four-degree actual native Taylor predictions, independent tangent agreement, no future data."""
import json,sys,hashlib,math
from pathlib import Path
import numpy as np
base=Path(sys.argv[1]);full=Path(sys.argv[2]);out=sys.argv[3]
tags=('N48-primary','N48-half','N64-spatial');t0=.6;targets=(.75,.90,1.20,1.50);H=.9
rows={k:json.load(open(base/k/'result.json')) for k in tags};fullrows={k:json.load(open(full/k/'result.json')) for k in tags}
assert all(r['t0']==t0 and r['nu']==.0002 and r['field_sha']==rows[tags[0]]['field_sha'] and r['local_chi']>1 and r['local_z']<0 for r in rows.values())
checks={}
for k in tags:
 a=rows[k];f=fullrows[k];z=f['rows'][-1];assert abs(z['t']-.6)<1e-13 and z['regular_jet'] and z['active'] and f['field_sha']==a['field_sha']
 v=a['coefficients'];ref={'net':[z['net_physical'],z['net_physical_prime']],'product_log_rate':z['f'][:2],'small_Z_gate':[z['Z'][0]-.0002**2/52,z['Z'][1],z['Z'][2]/2]}
 checks[k]={j:[abs(a-b)/max(1.,abs(b)) for a,b in zip(v[j],q)] for j,q in ref.items()}
 assert max(x for q in checks[k].values() for x in q)<1e-6,(k,checks[k])
controls={}
for tag in tags[1:]:
 a,b=rows[tags[0]]['coefficients'],rows[tag]['coefficients'];controls[tag]={k:[abs(x-y)/max(1.,abs(y)) for x,y in zip(a[k],b[k])] for k in ('net','product_log_rate','small_Z_gate')}
 assert max(x for q in controls[tag].values() for x in q)<1e-6,(tag,controls[tag])
def roots(coef):
 a=np.array(coef[::-1]);a=np.trim_zeros(a,'f');r=np.roots(a) if len(a)>1 else []
 raw=[];real=[]
 for x in r:
  raw.append([float(np.real(x)),float(np.imag(x))])
  if abs(np.imag(x))<=1e-9 and 0<float(np.real(x))<=H:
   h=float(np.real(x));slope=sum(j*coef[j]*h**(j-1) for j in range(1,len(coef)));real.append(dict(t=t0+h,slope=slope,crossing=('down' if slope<0 else 'up' if slope>0 else 'degenerate')))
 return dict(all_polynomial_roots_raw=raw,in_window_sorted=sorted(real,key=lambda x:x['t']))
outp={}
for key in ('net','product_log_rate','small_Z_gate'):
 dd={}
 for deg in (1,2,3,4):
  models={}
  for tag,row in rows.items():
   a=row['coefficients'][key][:deg+1]
   m=dict(coefficients=a,derivatives=[math.factorial(j)*x for j,x in enumerate(a)],predictions={str(t):sum(x*(t-t0)**j for j,x in enumerate(a)) for t in targets},roots=roots(a))
   models[tag]=m
  rt=[next((x['t'] for x in m['roots']['in_window_sorted'] if x['crossing']=='down'),None) for m in models.values()]
  stable=all(t is not None for t in rt) and max(rt)-min(rt)<=.01
  dd[str(deg)]=dict(lanes=models,heuristic_consistent_downward_root_range=([min(rt),max(rt)] if stable else None),rigorous_root_claim=None,reason='No validated temporal Taylor remainder; all candidate polynomial roots are exploratory and actual branch can change')
 outp[key]=dd
r=dict(scope='Frozen actual native Galerkin formal time jets up to degree4 source, numerical cubature, paired before post-.60 dynamics. First derivative cross-check with independently reconstructed unfiltered PDE tangents. No extrapolated guarantee, root existence or singularity criterion. All models and polynomial roots retained. Positive-product record/actual source/small Z gate distinct.',t0=t0,targets=targets,field_sha=rows[tags[0]]['field_sha'],actual_file_sha={k:r['actual_file_sha'] for k,r in rows.items()},actual_unfiltered_first_tangent_controls=checks,independent_native_coefficient_controls=controls,models=outp,native_jet_reports=rows)
json.dump(r,open(out,'w'),sort_keys=True)
print('C12_FOUR_DEGREE_PROSPECTIVE_FROZEN',json.dumps(r),flush=True)
