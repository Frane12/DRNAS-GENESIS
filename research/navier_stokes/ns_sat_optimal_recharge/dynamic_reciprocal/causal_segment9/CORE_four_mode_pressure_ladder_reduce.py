#!/usr/bin/env python3
"""Actual independent same-origin matched four-mode pressure ladder."""
import sys,json,hashlib
from pathlib import Path
import numpy as np
root=Path(sys.argv[1]);out=sys.argv[2];levels=('nu01','nu0001','nu1e6','nu1e8','euler');tags=('N32-primary','N32-half','N32-quarter','N48-spatial')
def read(path,row):
 p=path/'fields'/row['field_file']
 with open(p,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==row['field_sha']
 return np.load(p)
def compare(a,b):
 N=a.shape[1];L=b.shape[1]
 if N>L:return compare(b,a)
 if L>N:
  f=np.fft.fftfreq(N,1/N).astype(int);x=np.zeros_like(b);x[:,f[:,None,None]%L,f[None,:,None]%L,f[None,None,:]%L]=a;a=x
 k=np.fft.fftfreq(L,1/L);q=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2
 H2=lambda u:float(np.sqrt(np.sum((1+q)**2*np.sum(abs(u)**2,axis=0))))
 return H2(a-b)/max(H2(b),1e-300)
reports={}
for level in levels:
 paths={tag:root/(level+'-'+tag) for tag in tags};v={k:json.load(open(q/'report.json')) for k,q in paths.items()};a=v[tags[0]];assert all(r['seed']==a['seed'] and r['nu']==a['nu'] and r['T']==.002 for r in v.values())
 ctrls={}
 for tag in tags[1:]:
  q=v[tag];ls=[]
  for r,s in zip(a['rows'],q['rows'],strict=True):
   assert abs(r['t']-s['t'])<1e-13
   with read(paths[tags[0]],r) as y,read(paths[tag],s) as z:
    d=dict(t=r['t'],uh=compare(y['uh'],z['uh']),omega_o=compare(y['omega_o'],z['omega_o']))
   pp=[];hp=[]
   for name in r['pressure']:
    for k in ('z_e_raw','z_e_raw_prime','Jraw_IBP'):
     x=r['pressure'][name][k];y=s['pressure'][name][k];pp.append(abs(x-y)/max(1.,abs(y)))
    for k in ('high_density_source_raw','Jraw_IBP_high_density'):
     x=r['pressure'][name][k];y=s['pressure'][name][k];hp.append(abs(x-y)/max(1.,abs(y)))
   d.update(signed_full_pressure=max(pp),masked_pressure=max(hp));ls.append(d)
  ctrls[tag]=ls
 gates=dict(full_field=all(max(x['uh'],x['omega_o'])<1e-6 for ls in ctrls.values() for x in ls),signed_full_pressure=all(x['signed_full_pressure']<1e-6 for ls in ctrls.values() for x in ls),masked_pressure=all(x['masked_pressure']<1e-6 for ls in ctrls.values() for x in ls))
 r=v['N48-spatial']['rows'];tt=[x['t'] for x in r];integrals={}
 for name in r[0]['pressure']:
  oo={}
  for k in ('z_e_raw','Jraw_IBP','high_density_source_raw','Jraw_IBP_high_density'):
   x=np.array([p['pressure'][name][k] for p in r]);oo[k]=dict(signed=float(np.trapezoid(x,tt)),positive=float(np.trapezoid(np.maximum(x,0),tt)),negative=float(np.trapezoid(np.minimum(x,0),tt)))
  integral_parts={}
  for k in r[0]['pressure'][name]['IBP_components']:
   x=np.array([p['pressure'][name]['IBP_components'][k] for p in r]);integral_parts[k]=dict(signed=float(np.trapezoid(x,tt)),positive=float(np.trapezoid(np.maximum(x,0),tt)),negative=float(np.trapezoid(np.minimum(x,0),tt)))
  oo['all_IBP_parts']=integral_parts;integrals[name]=oo
 reports[level]=dict(nu=a['nu'],gate=gates,controls=ctrls,rows=r,integrals_sampled=integrals)
json.dump(reports,open(out,'w'),sort_keys=True)
print('FOUR_MODE_PRESSURE_LADDER_MATCHED',json.dumps({k:dict(nu=v['nu'],gate=v['gate'],max_controls={q:max(max(x[z] for z in ('uh','omega_o','signed_full_pressure','masked_pressure')) for x in s) for q,s in v['controls'].items()},last=v['rows'][-1],integrals_sampled=v['integrals_sampled']) for k,v in reports.items()}),flush=True)
assert all(all(v['gate'].values()) for v in reports.values()),'numerical unresolved—no gate waiver'
