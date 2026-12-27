#!/usr/bin/env python3
"""Compare same-origin passive-vorticity and actual velocity histories, preserve full modes."""
import numpy as np,json,sys,hashlib
from pathlib import Path
base=Path(sys.argv[1]);old=Path(sys.argv[2]);out=Path(sys.argv[3])
def load(path,row):
 f=path/'fields'/row['field_file']
 with open(f,'rb') as g:assert hashlib.file_digest(g,'sha256').hexdigest()==row['field_sha']
 return np.load(f)
def compare(a,b):
 N=a.shape[1];L=b.shape[1]
 if N>L:return compare(b,a)
 if L>N:
  f=np.fft.fftfreq(N,1/N).astype(int);idx=np.arange(N);x=np.zeros_like(b);x[:,f[idx,None,None]%L,f[None,idx,None]%L,f[None,None,idx]%L]=a;a=x
 k=np.fft.fftfreq(L,1/L);q=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2
 H2=lambda u:float(np.sqrt(np.sum((1+q)**2*np.sum(abs(u)**2,axis=0))))
 return H2(a-b)/max(H2(b),1e-300)
reports={}
for level in ('ns','euler'):
 paths={tag:base/(level+'-'+tag) for tag in ('N48-primary','N48-half','N64-spatial')};v={k:json.load(open(q/'report.json')) for k,q in paths.items()}
 a=v['N48-primary'];assert all(q['seed']==a['seed'] and q['nu']==a['nu'] and q['T']==.05 for q in v.values())
 checks={}
 for tag in ('N48-half','N64-spatial'):
  x=v[tag];ls=[]
  for r,s in zip(a['rows'],x['rows'],strict=True):
   assert abs(r['t']-s['t'])<1e-13
   with load(paths['N48-primary'],r) as y,load(paths[tag],s) as z:
    ls.append(dict(t=r['t'],uh=compare(y['uh'],z['uh']),omega_o=compare(y['omega_o'],z['omega_o'])))
  checks[tag]=ls
 oldchecks=[]
 if level=='ns':
  q=json.load(open(old/'report.json'))
  for r in v['N64-spatial']['rows']:
   s=min(q['rows'],key=lambda x:abs(x['t']-r['t']))
   if abs(s['t']-r['t'])>1e-13:continue
   with load(paths['N64-spatial'],r) as y,load(old,s) as z:oldchecks.append(dict(t=r['t'],uh=compare(y['uh'],z['uh'])))
  assert len(oldchecks)>=2
 gate=max(x[k] for ls in checks.values() for x in ls for k in ('uh','omega_o'))<1e-6 and all(x['uh']<1e-6 for x in oldchecks)
 # Physical quadrature controls, no clipping terms before signed sum.
 sctls={}
 for tag in ('N48-half','N64-spatial'):
  q=v[tag];keys=('z_e_raw','z_e_raw_prime','Hessian_material_jerk')
  gg=[]
  for r,s in zip(a['rows'],q['rows'],strict=True):
   for name in r['pressure']:
    for k in keys:
     x=r['pressure'][name][k] if k!='Hessian_material_jerk' else r['pressure'][name]['material_parts'][k]
     y=s['pressure'][name][k] if k!='Hessian_material_jerk' else s['pressure'][name]['material_parts'][k]
     gg.append(abs(x-y)/max(1.,abs(y)))
  sctls[tag]=max(gg)
 gate=gate and max(sctls.values())<1e-6
 r=v['N64-spatial']['rows'];I={}
 for name in r[0]['pressure']:
  keys=('z_e_raw','z_e_raw_prime','source_mean','source_centered','high_density_source_raw')
  I[name]={}
  for k in keys:
   t=[x['t'] for x in r];s=np.array([x['pressure'][name][k] for x in r]);I[name][k]=dict(signed=float(np.trapezoid(s,t)),positive=float(np.trapezoid(np.maximum(s,0),t)),negative=float(np.trapezoid(np.minimum(s,0),t)))
 reports[level]=dict(gate=gate,field_controls=checks,existing_NS_overlap=oldchecks,physical_quadrature_controls=sctls,spatial_rows=r,integrals_sampled=I,scope='Actual same-origin finite periodic projected evolution; full generated instantaneous pressure jets. Sparse trapezoids are numerical samples, no continuum sign certification.')
json.dump(reports,open(out,'w'),sort_keys=True)
print('PASSIVE_ORIGIN_MATCHED',json.dumps(reports),flush=True)
assert all(x['gate'] for x in reports.values())
