#!/usr/bin/env python3
"""Compare true passive branches and original fixed C12 u at actual common snapshots."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
root=Path(sys.argv[1]);old=Path(sys.argv[2]);out=sys.argv[3]
tags=('N48-primary','N48-half','N48-quarter','N64-spatial')
def rd(path,row):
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
d={k:json.load(open(root/k/'report.json')) for k in tags};assert all(x['seed']==d[tags[0]]['seed'] and x['nu']==.0002 and abs(x['T']-1.20)<1e-13 for x in d.values());rr={k:{round(r['t'],12):r for r in x['rows']} for k,x in d.items()};checks={}
for tag in tags[1:]:
 ls=[]
 for t in sorted(set(rr[tags[0]])&set(rr[tag])):
  r,s=rr[tags[0]][t],rr[tag][t]
  with rd(root/tags[0],r) as x,rd(root/tag,s) as y:
   a=compare(x['uh'],y['uh']);b=compare(x['omega_o'],y['omega_o'])
  p=max(abs(r['pressure'][name][key]-s['pressure'][name][key])/max(1.,abs(s['pressure'][name][key])) for name in r['pressure'] for key in ('Jraw_IBP','z_e_raw','z_e_raw_prime'))
  n=max(abs(r['norms'][key]-s['norms'][key])/max(1.,abs(s['norms'][key])) for key in ('net_shifted_prime','product_log_rate','Qgeom'))
  ls.append(dict(t=t,uh=a,omega_o=b,pressure=p,net=n))
 assert ls[0]['t']==0 and ls[-1]['t']==1.20
 checks[tag]=ls
prior=json.load(open(old/'report.json'));pr={round(x['t'],12):x for x in prior['rows']};ls=[]
for t in sorted(set(pr)&set(rr['N64-spatial'])):
 r,s=rr['N64-spatial'][t],pr[t]
 with rd(root/'N64-spatial',r) as x,rd(old,s) as y:
  a=compare(x['uh'],y['uh'])
 net=abs(r['norms']['net_shifted_prime']-s['sprime']*s['net_shifted'])/max(1.,abs(s['sprime']*s['net_shifted']))
 ls.append(dict(t=t,uh=a,net=net))
assert ls[0]['t']==0 and ls[-1]['t']==1.20
gate=max(x[k] for seq in checks.values() for x in seq for k in ('uh','omega_o','pressure','net'))<1e-6 and max(x[k] for x in ls for k in ('uh','net'))<1e-6
report=dict(scope='True same-origin passive Galerkin history with own earlier histories or independent quarter-step from original t0, no late reset. Actual original NS u and shifted net overlap checked. Padded full signed pressure IBP instantaneous diagnostics, sparse physical quadrature only.',gate=gate,controls=checks,original_NS_overlap=ls,lanes={k:dict(last=d[k]['rows'][-1],times=list(rr[k]),max_H2_edge=max(max(x['u_H2_edge'],x['omega_o_H2_edge']) for x in d[k]['dense'])) for k in tags})
json.dump(report,open(out,'w'),sort_keys=True);print('C12_PASSIVE_T120_MATCHED',json.dumps(report),flush=True);assert gate
