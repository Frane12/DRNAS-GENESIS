#!/usr/bin/env python3
"""Independent full sampled field/ledger convergence for fixed actual periodic family."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
from scipy import fft
base=Path(sys.argv[1]);out=sys.argv[2];tags=('N48-primary','N48-half','N64-spatial')
def read(tag):
 root=base/tag;r=json.load(open(root/'report.json'));xs=[]
 for row in r['rows']:
  path=root/'fields'/row['field_file']
  with open(path,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==row['field_sha']
  with np.load(path) as a:xs.append(a['uh'])
 return r,xs
d={tag:read(tag) for tag in tags};a,af=d[tags[0]];assert all(r['field_sha']==a['field_sha'] and r['nu']==a['nu'] for r,f in d.values());assert all(len(f)==len(af) for r,f in d.values())
def cmp(u,v):
 N=u.shape[-1];M=v.shape[-1];nh=max(N,M)
 def emb(u):
  n=u.shape[-1];k=fft.fftfreq(n,1/n).astype(int);o=np.zeros((3,nh,nh,nh),complex);o[:,k[:,None,None]%nh,k[None,:,None]%nh,k[None,None,:]%nh]=u;return o
 x,y=emb(u),emb(v);k=fft.fftfreq(nh,1/nh);q=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2
 return float(np.sqrt(np.sum(q*q*np.sum(abs(x-y)**2,axis=0))/max(np.sum(q*q*np.sum(abs(y)**2,axis=0)),1e-300)))
controls={}
for tag in tags[1:]:
 r,f=d[tag];allerr=[cmp(x,y) for x,y in zip(af,f)]
 rel=lambda x,y:abs(x-y)/max(1.,abs(x),abs(y))
 fields={}
 for k in ('chi','X','z','Splus','p_hat','y','Ibs','net_shifted','R_aug','D_z','D_minus','D_X'):
  x=[q[k] for q in a['rows']];y=[q[k] for q in r['rows']]
  fields[k]={'max_relative':max(rel(x1,y1) for x1,y1 in zip(x,y)),'sign_match_count':int(sum(np.sign(x1)==np.sign(y1) for x1,y1 in zip(x,y)))}
 controls[tag]=dict(H2_field_relative_max=max(allerr),H2_field_relative_last=allerr[-1],field_by_time=allerr,scalar_fields=fields,record={k:dict(primary=a['record'][k],other=r['record'][k],relative=rel(a['record'][k],r['record'][k])) for k in a['record']})
result=dict(scope='Finite Galerkin numerical convergence only: same frozen initial field, independent dt/2/N, all archived native sample fields verify hashes. Continuum sign/record not certified. Full NS derivative omitted spectral tail retained as diagnostic.',seed=a['seed'],field_sha=a['field_sha'],lanes={tag:{k:v for k,v in r.items() if k not in ('dense','rows')} for tag,(r,f) in d.items()},controls=controls,
 strict_H2_numeric_gate=dict(temporal=controls['N48-half']['H2_field_relative_max']<1e-6,spatial=controls['N64-spatial']['H2_field_relative_max']<1e-6))
json.dump(result,open(out,'w'),sort_keys=True)
print('CORE_STRESS_REFINED_MATCHED',json.dumps(result),flush=True)
