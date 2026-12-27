#!/usr/bin/env python3
"""Independent full sampled high-N t0 source histories matched numerical gate."""
import json,sys,hashlib,math
from pathlib import Path
import numpy as np
from scipy import fft
base=Path(sys.argv[1]);out=sys.argv[2];tags=('N192-primary','N224-spatial','N192-half')
def read(tag):
 root=base/tag;r=json.load(open(root/'report.json'))
 for row in r['rows']:
  path=root/'fields'/row['field_file']
  with open(path,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==row['field_sha']
 return r,root
d={tag:read(tag) for tag in tags};a=d[tags[0]][0]
assert all(r['initial_generator']['source_sha']==a['initial_generator']['source_sha'] and r['initial_generator']['generator_sha']==a['initial_generator']['generator_sha'] and r['seed']==a['seed'] and r['nu']==a['nu'] for r,root in d.values())
assert all(len(r['rows'])==len(a['rows']) and all(abs(x['t']-y['t'])<1e-12 for x,y in zip(r['rows'],a['rows'])) for r,root in d.values())
def cmp(tag1,tag2):
 r1,p1=d[tag1];r2,p2=d[tag2];n=r1['N'];m=r2['N'];L=max(n,m)
 def emb(v,N):
  v=v/N**3;k=(fft.fftfreq(N)*N).round().astype(int);o=np.zeros((3,L,L,L//2+1),complex)
  o[:,k[:,None]%L,k[None,:]%L,:N//2+1]=v;return o
 k=fft.fftfreq(L)*L;z=fft.rfftfreq(L)*L;q=k[:,None,None]**2+k[None,:,None]**2+z[None,None,:]**2;w=np.ones(L//2+1);w[1:-1]=2
 errors=[]
 for x,y in zip(r1['rows'],r2['rows']):
  with np.load(p1/'fields'/x['field_file']) as f:v=emb(f['v'],n)
  with np.load(p2/'fields'/y['field_file']) as f:u=emb(f['v'],m)
  err=float(np.sqrt(np.sum(q*q*w*np.sum(abs(v-u)**2,axis=0))/max(np.sum(q*q*w*np.sum(abs(u)**2,axis=0)),1e-300)));errors.append(err)
  del v,u
 rel=lambda x,y:abs(x-y)/max(1.,abs(x),abs(y));checks={}
 for key in ('U','Z','A','P','Y','chi','X','z','S','Ib','aug','aug_shifted','Cp','B','Db','I','p0','pw'):
  xs=[r[key] for r in r1['rows']];ys=[r[key] for r in r2['rows']]
  checks[key]=dict(max_relative=max(rel(x,y) for x,y in zip(xs,ys)),sign_count=int(sum(np.sign(x)==np.sign(y) for x,y in zip(xs,ys))))
 coeff1=r1['initial_generator']['mode_coefficients'];coeff2=r2['initial_generator']['mode_coefficients'];assert [x[0] for x in coeff1]==[x[0] for x in coeff2]
 maxcoef=float(np.max(abs(np.array([x[1] for x in coeff1])-np.array([x[1] for x in coeff2]))))
 assert maxcoef<1e-13
 return dict(H2_field_relative_max=max(errors),H2_field_relative_last=errors[-1],H2_field_relative_initial=errors[0],H2_field_by_time=errors,scalar_checks=checks,initial_listed_coeff_max_abs=maxcoef)
sp=cmp('N192-primary','N224-spatial');df=cmp('N192-primary','N192-half')
g=dict(spatial=sp['H2_field_relative_max']<1e-6,temporal=df['H2_field_relative_max']<1e-6)
report=dict(scope='Strict numerical matched full t0 fields and dense native history; same original generator, mode list and coefficient numerical agreement. Independent new N224 t0 spatial refinement replaces rejected N160 spatial comparison; old .60 gate remains rejected. No continuum certificate or midpoint padding.',gate=g,spatial=sp,temporal=df,lanes={k:{z:v for z,v in r.items() if z not in ('dense','rows')} for k,(r,p) in d.items()})
json.dump(report,open(out,'w'),sort_keys=True)
print('SEED20261693_REFINED_MATCHED_FULL_HISTORY',json.dumps(report),flush=True)

assert all(g.values()), 'strict refined spatial/temporal gate failed, saved actual report'
