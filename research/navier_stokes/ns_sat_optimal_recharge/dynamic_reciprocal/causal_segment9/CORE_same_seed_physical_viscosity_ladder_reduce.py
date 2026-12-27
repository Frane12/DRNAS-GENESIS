#!/usr/bin/env python3
"""Independent same-field Euler controls and physical (no 1/nu) NS comparison."""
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
 rel=lambda x,y:abs(x-y)/max(1.,abs(x),abs(y));checks={}
 for k in ('U','Z','A','P','K','Cp','Cpprime','Kprime','B','Bprime','B_prod','p0','pw','pb','physical_viscous_stock','physical_viscous_stock_prime'):
  x=[q[k] for q in a['rows']];y=[q[k] for q in r['rows']]
  checks[k]=dict(max_relative=max(rel(x1,y1) for x1,y1 in zip(x,y)),sign_match_count=int(sum(np.sign(x1)==np.sign(y1) for x1,y1 in zip(x,y))))
 controls[tag]=dict(H2_field_relative_max=max(allerr),H2_field_relative_last=allerr[-1],scalar_checks=checks)

def events(rows,key):
 v=[x[key] for x in rows]
 return [(a['t'],b['t'],float(x),float(y)) for a,b,x,y in zip(rows,rows[1:],v,v[1:]) if x*y<0 or (x==0)!=(y==0)]
reports={}
for tag,(r,fields) in d.items():
 reports[tag]={'nu':r['nu'],'N':r['N'],'dt':r['dt'],'T':r['T'],'gates':r['gates'],'integrals':r['integrals'],'sampled_sign_crossings':{k:events(r['rows'],k) for k in ('P','Zprime','A_prime','K','Kprime','Cp','Cpprime','Bprime','p0','pw','pb')},'rows':r['rows']}
report=dict(scope='Same frozen initial field, finite independent t0 NS viscosity controls. Gate checks actual normalized periodic H2 fields and not continuum. Sign crossing brackets sampled, not exact. No fitted asymptotic time model unless >=3 uncensored events and held-out viscosity.',field_sha=a['field_sha'],nu=a['nu'],controls=controls,strict_H2_numeric_gate=dict(temporal=controls['N48-half']['H2_field_relative_max']<1e-6,spatial=controls['N64-spatial']['H2_field_relative_max']<1e-6),lanes=reports)
json.dump(report,open(out,'w'),sort_keys=True)
print('VISCOSITY_LADDER_MATCHED',json.dumps({**report,'lanes':{k:{z:v for z,v in q.items() if z!='rows'} for k,q in reports.items()}}),flush=True)
assert all(report['strict_H2_numeric_gate'].values())
