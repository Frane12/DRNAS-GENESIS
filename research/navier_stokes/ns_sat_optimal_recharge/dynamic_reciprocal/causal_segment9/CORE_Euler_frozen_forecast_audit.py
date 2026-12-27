#!/usr/bin/env python3
"""Compare archived prospective raw predictions only, no refit."""
import json,sys,math
from pathlib import Path
forecast=json.load(open(sys.argv[1]));actual=json.load(open(sys.argv[2]));rows=actual['rows'];assert actual['N']==64 and actual['nu']==0 and actual['T']==.6 and actual['T0']==.3
assert actual['field_sha']=='5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972'
out={}
initial=next(x for x in rows if abs(x['t']-.3)<1e-12)
def obj(r):
 return {**{k:r[k] for k in ('U','Z','P','K','B','p0','pw')},'c':r['Z']/r['U']}
for method in ('linear','quadratic'):
 out[method]={}
 for t,pred in forecast[method].items():
  r=next(x for x in rows if abs(x['t']-float(t))<1e-12);vals=obj(r);before=obj(initial)
  out[method][t]={k:dict(forecast=pred[k],actual=vals[k],signed_error=pred[k]-vals[k],abs_relative_error=abs(pred[k]-vals[k])/max(abs(vals[k]),1e-300),forecast_delta=pred[k]-before[k],actual_delta=vals[k]-before[k]) for k in pred}
def crossings(key):
 vals=[r['pressure_jerk'][key] for r in rows]
 return [(a['t'],b['t'],x,y) for a,b,x,y in zip(rows,rows[1:],vals,vals[1:]) if x*y<0 or (x==0)!=(y==0)]
result=dict(scope='Prospective predictions frozen before observed Euler continuation; exact archived actual native N64 snapshot tangents, no postfit. Sign-change brackets sampled.',forecast_commit='087af1207ad2fdcb7ac4af03c8c9a1579c215727',actual_run=52151831863,field_sha=actual['field_sha'],errors=out,pressure_jerk_crossings={k:crossings(k) for k in ('p0_t','pw_t')})
json.dump(result,open(sys.argv[3],'w'),sort_keys=True)
print('EULER_FORECAST_VERDICT',json.dumps(result),flush=True)
