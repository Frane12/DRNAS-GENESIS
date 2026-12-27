#!/usr/bin/env python3
"""Prospective local model freeze, based only on actual accepted C12 .15 jets."""
import json,sys,math
from pathlib import Path
base=Path(sys.argv[1]);tags=('N48-primary','N48-half','N64-spatial');t0=.15;H=.15
lanes={k:json.load(open(base/k/'result.json')) for k in tags}
assert all(q['T']==t0 and q['field_sha']==lanes[tags[0]]['field_sha'] and q['nu']==.0002 for q in lanes.values())
def roots(v,d,dd=None):
 if v<=0:return None
 if dd is None or abs(dd)<1e-14:
  r=-v/d if d<0 else math.inf
  return t0+r if 0<r<=H else None
 D=d*d-2*dd*v
 if D<0:return None
 a=[r for r in ((-d-math.sqrt(D))/dd,(-d+math.sqrt(D))/dd) if 0<r<=H and d+dd*r<0]
 return t0+min(a) if a else None
def model(rows,kind):
 a,b,c=rows[-3:]
 assert max(abs(x['t']-q) for x,q in zip((a,b,c),(.13,.14,.15)))<1e-12
 if kind=='net':
  if not all(x['regular_jet'] and x['active'] for x in (a,b,c)):return dict(abstain='actual threshold kink/inactive')
  v=c['net_physical'];d=c['net_physical_prime'];dprev=b['net_physical_prime'];dprev2=a['net_physical_prime'];dd=(d-dprev)/.01
 elif kind=='product_log_rate':
  v=c['f'][0];d=c['f'][1];dprev=b['f'][1];dprev2=a['f'][1];dd=(d-dprev)/.01
 else:
  v=c['Z'][0]-(.0002**2/52);d=c['Z'][1];dd=c['Z'][2];dprev=b['Z'][1];dprev2=a['Z'][1]
 ddc=(dprev-dprev2)/.01
 forecast={str(t):dict(linear=v+d*(t-t0),quadratic=v+d*(t-t0)+.5*dd*(t-t0)**2) for t in (.2,.25,.3)}
 return dict(v=v,d=d,dd=dd,previous_curvature_secant=ddc,linear_root=roots(v,d),quadratic_root=roots(v,d,dd),forecast=forecast,scope='Actual F′ or f′ first tangent; quadratic curvature from local sampled tangent secant except safe Z uses actual exact second derivative')
out={}
for kind in ('net','product_log_rate','periodic_small_Z_gate'):
 ms={k:model(q['rows'],kind) for k,q in lanes.items()}
 rs=[m.get(k) for m in ms.values() for k in ('linear_root','quadratic_root')];valid=[x for x in rs if x is not None]
 # Strictly predeclared heuristic: six roots within next horizon, spread <=.01.
 stable=len(valid)==6 and max(valid)-min(valid)<=.01
 interval=[max(t0,min(valid)-.005),min(t0+H,max(valid)+.005)] if stable else None
 out[kind]=dict(lanes=ms,stable_root_forecast=interval,abstain_reason=None if stable else 'No agreement of six simple roots within .15 future horizon; no reliable finite reversal-time estimate',scope='Model only, not rigorous existence, safe time or singularity exclusion')
report=dict(scope='Frozen before observing any .15→.30 C12 evolution; no post-fit. Actual full unfiltered PDE u_t,u_tt pressure jets, local tangent predictions from three independent matched states; no validated temporal remainder. Positive source root, signed log product derivative root, and conservative periodic Z gate kept separately. Right censor if observed no crossing.',t0=t0,target_horizon=.3,field_sha=lanes[tags[0]]['field_sha'],predictions=out,actual_spatial_history=lanes['N64-spatial']['rows'])
json.dump(report,open(sys.argv[2],'w'),sort_keys=True)
print('C12_PROSPECTIVE_FROZEN',json.dumps(report),flush=True)
