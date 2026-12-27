#!/usr/bin/env python3
"""Prospective high-resolution viscosity-field predictions before NS output; exact pinned actual Euler jets."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
root=Path(sys.argv[1]);out=Path(sys.argv[2]);seed=json.load(open(sys.argv[3]));nu0=seed['chosen']['nu'];rec={}
assert seed['field_sha']=='5becae9a51e833dbce76fad016b9268083172bfd773e873bdac9496a7d0f3972'
for tag in ('N80-primary','N80-half','N96-spatial'):
 q=root/tag;r=json.load(open(q/'report.json'));assert r['nu']==0 and r['T']==.9 and r['viscosity_jets'] and r['field_sha']==seed['field_sha'];N=r['N'];f=np.fft.fftfreq(N,1/N);k2=f[:,None,None]**2+f[None,:,None]**2+f[None,None,:]**2
 H2=lambda u:float(np.sqrt(np.sum(k2*k2*np.sum(abs(u)**2,axis=0))))
 rows=[]
 for row in r['rows']:
  if row['t']<.6-1e-12:continue
  path=q/'fields'/row['field_file']
  with open(path,'rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==row['field_sha']
  with np.load(path) as a:v,da,db=a['uh'],a['a_hat'],a['b_hat']
  vv=H2(v);z={}
  for name,nu in [('quarter',nu0/4),('nu0',nu0),('quadruple',4*nu0)]:
   first=v+nu*da;second=first+.5*nu*nu*db
   digest=lambda arr:hashlib.sha256(np.ascontiguousarray(arr,dtype='<c16').tobytes()).hexdigest()
   z[name]=dict(nu=nu,first_field_hash=digest(first),second_field_hash=digest(second),relative_first=H2(nu*da)/vv,relative_second=H2(nu*da+.5*nu*nu*db)/vv,relative_difference_models=H2(.5*nu*nu*db)/vv)
  rows.append(dict(t=row['t'],Euler_jet_file_sha=row['field_sha'],predictions=z))
 rec[tag]=rows
report=dict(scope='Frozen actual finite Galerkin Euler viscosity derivatives at each RK stage. Predicted full complex Fourier field hashes little-endian contiguous complex128, same N, same physical times, no positive viscosity high outputs observed. Numerical Taylor models only, no continuum remainder certificate.',seed_sha=seed['field_sha'],nu0=nu0,lanes=rec)
json.dump(report,open(out,'w'),sort_keys=True)
print('REFINED_VISCOSITY_PREDICTIONS_FROZEN',json.dumps(report),flush=True)
