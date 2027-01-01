"""Bounded rotation-excess ratio on actual material marker, not extra energy.
Compute independent ratio derivative and signed channel integral with exact
cubic directional identity. Q_other combines pressure/viscosity/projection."""
import json,numpy as np
from pathlib import Path
from scipy.integrate import simpson
results={}
for name in ['gate30','gate36']:
 d=json.load(open(name+'.json'));rows=[]
 for r in d['rows']:
  g=r['gate'];m=r['m'];q=r['q'];P=r['P'];md=r['mdot'];qd=r['qdot']
  if m<=1e-14 or q>=0 or g is None:continue
  theta=-q/m;al=g['alpha'];Vm=md-2*P;Qother=qd-g['cubic']
  terms=[al*theta,6*al**3/m,9*al*g['b2']/m,6*g['bBb']/m,-Qother/m,-theta*Vm/m]
  actual=(-qd*m+q*md)/(m*m);err=actual-sum(terms)
  rows.append(dict(t=r['t'],theta=theta,alpha=al,actual=actual,terms=terms,error=err))
 t=np.array([r['t'] for r in rows]);v=np.array([r['terms'] for r in rows]);theta=np.array([r['theta'] for r in rows]);alpha=np.array([r['alpha'] for r in rows]);out=[]
 for lo,hi in [(4.68,7.),(7.72,8.68),(8.56,8.68)]:
  idx=np.where((t>=lo-1e-9)&(t<=hi+1e-9))[0]
  if len(idx)<2:continue
  # Only integrate consecutive samples within q<0.
  ts=t[idx];vv=v[idx];assert np.max(np.diff(ts))<.041
  I=simpson(vv,x=ts,axis=0);change=theta[idx[-1]]-theta[idx[0]]
  out.append(dict(interval=[float(ts[0]),float(ts[-1])],theta=[float(theta[idx[0]]),float(theta[idx[-1]])],change=float(change),integral=I.tolist(),defect=float(I.sum()-change),alpha_range=[float(alpha[idx].min()),float(alpha[idx].max())]))
 results[name]=dict(max_pointwise_error=max(abs(r['error']) for r in rows),windows=out,rows=rows)
 print(name,results[name]['max_pointwise_error'],out)
Path('ratio_gate.json').write_text(json.dumps(results,separators=(',',':'),allow_nan=False))
