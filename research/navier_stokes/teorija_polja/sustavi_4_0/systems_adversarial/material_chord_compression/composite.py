"""Splice only the temporal integrals on anchored dense window; fields not spliced for evolution."""
import json,numpy as np
from scipy.integrate import simpson
from pathlib import Path
co=json.load(open('pair80half_exact.json'))['rows'];de=json.load(open('pair80dense_exact.json'))['rows'];out={}
assert abs(de[0]['t']-.225)<1e-10 and abs(de[-1]['t']-.325)<1e-10

def integ(src,a,b,key):
 r=[v for v in src if a-1e-10<=v['t']<=b+1e-10];return simpson(np.array([v[key] for v in r]),x=[v['t'] for v in r],axis=0)
def b2(src,a,b):
 r=[v for v in src if a-1e-10<=v['t']<=b+1e-10];return simpson(np.array([v['beta'] for v in r])**2,x=[v['t'] for v in r],axis=0)
for a,b,segments in [(0,.275,[(co,0,.225),(de,.225,.275)]),(.275,.5,[(de,.275,.325),(co,.325,.5)])]:
 r0=min(co+de,key=lambda v:abs(v['t']-a));r1=min(co+de,key=lambda v:abs(v['t']-b));log=np.log(np.array(r0['d'])/r1['d']);Bi=sum(integ(src,l,h,'beta_axis') for src,l,h in segments);Ai=sum(integ(src,l,h,'acc_axis') for src,l,h in segments);Ti=sum(integ(src,l,h,'turn_sq_axes') for src,l,h in segments);B2=sum(b2(src,l,h) for src,l,h in segments);B1=np.array(r1['beta'])-r0['beta'];out[f'{a:g}:{b:g}']=dict(log_compression=log.tolist(),compression_axes=(-Bi).tolist(),acc_axis=Ai.tolist(),pressure_visc_projection=Ai.sum(2).tolist(),turn=Ti.sum(1).tolist(),beta2=B2.tolist(),delta_beta=B1.tolist(),log_error=(log+Bi.sum(1)).tolist(),beta_error=(B1-Ai.sum((0,2))-Ti.sum(1)+B2).tolist())
end=min(co,key=lambda r:abs(r['t']-.325));out['anchor_end_error']=dict(d=float(np.max(abs(np.array(de[-1]['d'])-end['d']))),beta=float(np.max(abs(np.array(de[-1]['beta'])-end['beta']))));D=np.array([r['d'] for r in de]);t=np.array([r['t'] for r in de]);out['dense_min']=dict(t=t[D.argmin(0)].tolist(),d=D.min(0).tolist());print(json.dumps(out,indent=2))
