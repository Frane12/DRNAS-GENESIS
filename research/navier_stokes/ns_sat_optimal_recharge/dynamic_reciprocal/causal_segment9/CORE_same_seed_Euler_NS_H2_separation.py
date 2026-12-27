#!/usr/bin/env python3
"""Frozen same-field Euler-vs-viscous numerical separation; no rigorous continuum error."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
from scipy import fft
tags=('N48-primary','N48-half','N64-spatial')
def read(root):
 r=json.load(open(root/'report.json'));recs={}
 for row in r['rows']:
  path=root/'fields'/row['field_file']
  with open(path,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==row['field_sha']
  key=round(row['t'],12);assert key not in recs;recs[key]=(path,row)
 return r,recs
def get(r,t):
 with np.load(r[1][t][0]) as z:return z['uh']
def norm(a,b=None):
 n=a.shape[-1] if b is None else max(a.shape[-1],b.shape[-1])
 def embed(u):
  m=u.shape[-1];k=fft.fftfreq(m,1/m).astype(int);o=np.zeros((3,n,n,n),complex);o[:,k[:,None,None]%n,k[None,:,None]%n,k[None,None,:]%n]=u;return o
 x=embed(a) if a.shape[-1]!=n else a
 if b is not None:x=x-(embed(b) if b.shape[-1]!=n else b)
 k=fft.fftfreq(n,1/n);q=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2
 return float(np.sqrt(np.sum(q*q*np.sum(abs(x)**2,axis=0))))
base=Path(sys.argv[1]);out=sys.argv[2];levels=sys.argv[3:]
eu={k:read(base/'Euler'/k) for k in tags}
result={}
for level in levels:
 ns={k:read(base/level/k) for k in tags}
 assert all(r[0]['field_sha']==eu[tags[0]][0]['field_sha'] for r in list(ns.values())+list(eu.values()))
 nu=ns[tags[0]][0]['nu'];assert nu>0 and all(r[0]['nu']==nu for r in ns.values())
 times=sorted(set.intersection(*(set(r[1]) for r in list(ns.values())+list(eu.values()))));rows=[]
 assert times and times[0]==0.
 for t in times:
  E=[get(eu[k],t) for k in tags];V=[get(ns[k],t) for k in tags]
  d=max(norm(E[0]),1e-300);p=norm(V[0],E[0])/d
  # Empirical triangle-difference scale only, not rigorous a posteriori bound.
  et=norm(V[0],V[1])/d+norm(E[0],E[1])/d
  es=norm(V[0],V[2])/d+norm(E[0],E[2])/d
  hn=norm(V[2],E[2])/max(norm(E[2]),1e-300)
  rows.append(dict(t=t,H2_relative_primary=p,H2_relative_high=hn,empirical_temporal_pair=et,empirical_spatial_pair=es,empirical_combined=et+es))
 events={}
 for a in (.001,.01):
  idx=next((i for i,r in enumerate(rows) if r['H2_relative_primary']>=a and r['H2_relative_high']>=a and min(r['H2_relative_primary'],r['H2_relative_high'])>r['empirical_combined']),None)
  events[str(a)]=dict(first_sample=None,bracket=None,right_censored=times[-1]) if idx is None else dict(first_sample=rows[idx]['t'],bracket=[rows[max(0,idx-1)]['t'],rows[idx]['t']],right_censored=None)
 result[level]=dict(nu=nu,events=events,max_primary=max(r['H2_relative_primary'] for r in rows),max_high=max(r['H2_relative_high'] for r in rows),last=rows[-1],shared_t030=next((r for r in rows if abs(r['t']-.3)<1e-12),None),rows=rows)
report=dict(scope='Same actual frozen initial field, numerical physical Euler-versus-NS H2 sampled separation. 1% primary, .1% secondary; separation on both native and refined grids above combined observed control discrepancy. Not rigorous continuum uncertainty, threshold crossing only brackets; no assumed time model.',results=result)
json.dump(report,open(out,'w'),sort_keys=True)
print('EULER_NS_SEPARATION',json.dumps({k:{z:v for z,v in r.items() if z!='rows'} for k,r in result.items()}),flush=True)
