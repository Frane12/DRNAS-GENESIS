#!/usr/bin/env python3
"""Actual frozen full field model comparison, same physical times, no fit."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
new=Path(sys.argv[1]);ej=Path(sys.argv[2]);frozen=json.load(open(sys.argv[3]));out=Path(sys.argv[4]);lev=sys.argv[5]
tags=('N80-primary','N80-half','N96-spatial')
def read(path,row):
 p=path/'fields'/row['field_file']
 with open(p,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==row['field_sha']
 return np.load(p)
def digest(a):return hashlib.sha256(np.ascontiguousarray(a,dtype='<c16').tobytes()).hexdigest()
result={}
for tag in tags:
 a,b=new/tag,ej/tag;nr=json.load(open(a/'report.json'));er=json.load(open(b/'report.json'))
 assert nr['field_sha']==er['field_sha']==frozen['seed_sha'] and nr['N']==er['N'] and nr['dt']==er['dt'] and nr['T']==er['T']==.9
 N=nr['N'];k=np.fft.fftfreq(N,1/N);q=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2;H2=lambda u:float(np.sqrt(np.sum(q*q*np.sum(abs(u)**2,axis=0))))
 rows=[]
 for pt in frozen['lanes'][tag]:
  t=pt['t'];x=min(nr['rows'],key=lambda x:abs(x['t']-t));y=min(er['rows'],key=lambda x:abs(x['t']-t));assert abs(x['t']-t)<1e-12 and abs(y['t']-t)<1e-12
  pr=pt['predictions'][lev];nu=pr['nu'];assert nr['nu']==nu and y['field_sha']==pt['Euler_jet_file_sha']
  with read(a,x) as ns,read(b,y) as eu:
   u,v,aa,bb=ns['uh'],eu['uh'],eu['a_hat'],eu['b_hat']
   p1=v+nu*aa;p2=p1+.5*nu*nu*bb
   assert digest(p1)==pr['first_field_hash'] and digest(p2)==pr['second_field_hash']
   den=H2(v);rows.append(dict(t=t,actual_separation=H2(u-v)/den,first_model_error=H2(u-p1)/den,second_model_error=H2(u-p2)/den,model_difference=H2(p2-p1)/den,actual_Pprime=x['Pprime'],actual_Kprime=x['Kprime'],actual_geometry=x['geom_net']))
 result[tag]=rows
report=dict(scope='Actual periodic finite Galerkin frozen full field model verdict. No continuum remainder or inference from a finite smooth viscosity limit.',level=lev,lanes=result)
json.dump(report,open(out,'w'),sort_keys=True)
print('REFINED_VISCOSITY_FROZEN_VERDICT',json.dumps(report),flush=True)
