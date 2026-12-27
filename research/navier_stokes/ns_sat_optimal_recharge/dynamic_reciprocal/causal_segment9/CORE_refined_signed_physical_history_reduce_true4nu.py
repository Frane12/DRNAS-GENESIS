#!/usr/bin/env python3
"""Independent refined N80/N96 physical and viscosity sensitivity control, original N64 prefix retained."""
import sys,json,hashlib,math
from pathlib import Path
import numpy as np
from scipy import fft
base=Path(sys.argv[1]);out=sys.argv[2];tags=('N80-primary','N80-half','N96-spatial')
def read(root):
 r=json.load(open(root/'report.json'));recs={}
 for row in r['rows']:
  path=root/'fields'/row['field_file']
  with open(path,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==row['field_sha']
  key=round(row['t'],12);assert key not in recs;recs[key]=(path,row)
 return r,recs
def get(r,t,k):
 with np.load(r[1][t][0]) as z:return z[k]
def norm(a,b=None):
 n=a.shape[-1] if b is None else max(a.shape[-1],b.shape[-1])
 def embed(u):
  m=u.shape[-1];k=fft.fftfreq(m,1/m).astype(int);o=np.zeros((3,n,n,n),complex);o[:,k[:,None,None]%n,k[None,:,None]%n,k[None,None,:]%n]=u;return o
 x=embed(a) if a.shape[-1]!=n else a
 if b is not None:x=x-(embed(b) if b.shape[-1]!=n else b)
 k=fft.fftfreq(n,1/n);q=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2
 return float(np.sqrt(np.sum(q*q*np.sum(abs(x)**2,axis=0))))
d={k:read(base/k) for k in tags};a=d[tags[0]];nu=a[0]['nu'];jets=a[0]['viscosity_jets'];assert all(r[0]['field_sha']==a[0]['field_sha'] and r[0]['nu']==nu and r[0]['viscosity_jets']==jets for r in d.values());assert all(list(r[1])==list(a[1]) for r in d.values())
controls={};keys=['uh']+(['a_hat','b_hat'] if jets else [])
for tag in tags[1:]:
 r=d[tag];errs={}
 for key in keys:
  vals=[]
  for t in a[1]:
   u,v=get(a,t,key),get(r,t,key);den=norm(v);e=norm(u,v);vals.append(e/max(den,1e-300))
  errs[key]={'max':max(vals),'last':vals[-1],'values':vals}
 controls[tag]=errs
prior=read(Path(sys.argv[3]));assert prior[0]['field_sha']==a[0]['field_sha'] and prior[0]['nu']==6.26489331920218e-6 and nu==4*1.566223329800544e-6 and prior[0]['nu']!=nu
common=sorted(set(a[1])&set(prior[1]));assert common[0]==0 and common[-1]>=.6
prefix=[]
for t in common:
 u,v=get(d['N96-spatial'],t,'uh'),get(prior,t,'uh');prefix.append(norm(u,v)/max(norm(u),1e-300))
gate=dict(temporal=max(v['max'] for v in controls['N80-half'].values())<1e-6,spatial=max(v['max'] for v in controls['N96-spatial'].values())<1e-6)
def ev(r,k,grp=None):
 x=list(r[1].values());v=[q[1][grp][k] if grp else q[1][k] for q in x]
 return [(a[1]['t'],b[1]['t'],z,w) for a,b,z,w in zip(x,x[1:],v,v[1:]) if z*w<0]
lanes={}
for tag,r in d.items():
 rr=r[0];lanes[tag]=dict(summary={k:v for k,v in rr.items() if k not in ('dense','rows')},events={k:ev(r,k) for k in ('P','Pprime','Zprime','K','Kprime','Cp','Cpprime','Bprime')},pressure_jerk_events={k:ev(r,k,'pressure_jerk') for k in ('p0_t','pw_t')},last=rr['rows'][-1])
report=dict(scope='Independent finite periodic numerical high-resolution histories at exact new true4ν parameter, same frozen initial datum; old roundedν .60 is DIFFERENT parameter and not admitted as same-history prefix. Same RK tangent jets at ν=0 only, relative numerical H2 gates for v,a,b. No continuum regularity or exact reversal-time claim.',field_sha=a[0]['field_sha'],nu=nu,jets=jets,controls=controls,old_N64_cross_parameter_only=dict(times=common,relative=prefix,max=max(prefix),old_nu=prior[0]['nu'],new_nu=nu,same_parameter=False,old_exact_prefix_gate=False),gate=gate,lanes=lanes)
json.dump(report,open(out,'w'),sort_keys=True)
print('REFINED_SIGNED_MATCHED',json.dumps({**report,'controls':{k:{j:{z:v for z,v in q.items() if z!='values'} for j,q in g.items()} for k,g in controls.items()}}),flush=True)
assert all(gate.values())
