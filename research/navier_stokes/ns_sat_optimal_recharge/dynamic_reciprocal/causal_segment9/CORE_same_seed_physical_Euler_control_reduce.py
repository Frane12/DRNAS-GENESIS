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
d={tag:read(tag) for tag in tags};a,af=d[tags[0]];assert all(r['field_sha']==a['field_sha'] and r['nu']==0. for r,f in d.values());assert all(len(f)==len(af) for r,f in d.values())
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
 for k in ('U','Z','A','P','K','Kprime','B','Bprime','p0','pw','pb'):
  x=[q[k] for q in a['rows']];y=[q[k] for q in r['rows']]
  checks[k]=dict(max_relative=max(rel(x1,y1) for x1,y1 in zip(x,y)),sign_match_count=int(sum(np.sign(x1)==np.sign(y1) for x1,y1 in zip(x,y))))
 controls[tag]=dict(H2_field_relative_max=max(allerr),H2_field_relative_last=allerr[-1],scalar_checks=checks)
compare={}
if len(sys.argv)>3:
 ns=json.load(open(sys.argv[3]));assert ns['field_sha']==a['field_sha'] and ns['nu']>0
 for r in ns['rows']:
  # Native audited moments from original stored row; pressure pb is exact reconstruction.
  r['A']=r['native']['A'];r['P']=r['Y']+ns['nu']*r['A'];r['pb']=r['pw']+r['B']*r['p0']
 pairs=[(x,next(y for y in ns['rows'] if abs(y['t']-x['t'])<1e-12)) for x in a['rows']]
 for ke,kn in [('U','U'),('Z','Z'),('A','A'),('P','P'),('K','Cp'),('B','B'),('p0','p0'),('pw','pw'),('pb','pb')]:
  vals=[dict(t=x['t'],Euler=x[ke],NS=y[kn],difference=x[ke]-y[kn]) for x,y in pairs]
  compare[ke]=dict(NS_key=kn,initial=vals[0],last=vals[-1],max_abs_difference=max(abs(x['difference']) for x in vals),values=vals)
report=dict(scope='Independent full sampled physical Euler ν=0 numerical controls; compare NS physical quantities only, not singular diagnostic normalized by ν. No continuum regularity claim.',field_sha=a['field_sha'],controls=controls,strict_H2_numeric_gate=dict(temporal=controls['N48-half']['H2_field_relative_max']<1e-6,spatial=controls['N64-spatial']['H2_field_relative_max']<1e-6),
 lanes={k:{z:v for z,v in r.items() if z not in ('dense','rows')} for k,(r,f) in d.items()},NS_physical_comparison=compare)
json.dump(report,open(out,'w'),sort_keys=True)
print('EULER_SAME_SEED_MATCHED',json.dumps({**report,'NS_physical_comparison':{k:{z:v for z,v in q.items() if z!='values'} for k,q in compare.items()}}),flush=True)

assert all(report['strict_H2_numeric_gate'].values()), 'strict H2 gate failed'
