#!/usr/bin/env python3
"""Actual frozen C12 model verdict on matched future history; no post-fit."""
import sys,json
f=json.load(open(sys.argv[1]))['report'];a=json.load(open(sys.argv[2]));assert a['field_sha']==f['field_sha'] and a['T']==.3 and a['T0']==.15 and a['N']==64
rows=[r for r in a['rows'] if .15-1e-12<=r['t']<=.3+1e-12];assert rows and abs(rows[0]['t']-.15)<1e-12
def value(r,k):
 if k=='net':return r['net_shifted']*r['sprime']
 if k=='product_log_rate':return (r['chi']-1)*r['sprime']
 return r['Z']-a['nu']**2/52
out={}
for k,m in f['predictions'].items():
 model=m['lanes']['N64-spatial'];actual=[(r['t'],value(r,k)) for r in rows];events=[dict(bracket=[t,u],before=v,after=w) for (t,v),(u,w) in zip(actual,actual[1:]) if v*w<0]
 errs={}
 for t,pr in model['forecast'].items():
  v=next(x for s,x in actual if abs(s-float(t))<1e-12)
  errs[t]=dict(actual=v,errors={j:dict(predicted=p,signed_error=p-v,relative_error=(p-v)/max(abs(v),1e-300)) for j,p in pr.items()})
 out[k]=dict(frozen_root=m['stable_root_forecast'],observed_sampled_crossings=events,right_censored=(.3 if not events else None),actual_range=[min(x for t,x in actual),max(x for t,x in actual)],errors=errs)
r=dict(scope='Heldout actual sampled C12 same-history verdict, frozen before future evolution; no temporal remainder certificate, all misses and abstentions retained.',results=out,field_sha=a['field_sha'])
json.dump(r,open(sys.argv[3],'w'),sort_keys=True)
print('C12_FROZEN_FORECAST_VERDICT',json.dumps(r),flush=True)
