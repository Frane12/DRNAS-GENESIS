from fractions import Fraction as F
import subprocess as sp,json,hashlib,os
from pathlib import Path
from method_limits import check
import numpy as np
def upper(x):s=1<<60;return F((x.numerator*s+x.denominator-1)//x.denominator,s)
def cert(d):
 w=d['weighted'];assert d['mean_residual_exact_zero'];d=dict(d,H3=dict(A3_upper=w['A_upper'],R3_upper=w['R_upper'],initial_H3_bound=w['initial_bound']));return check(d)
def head(p):
 with open(p,'rb') as f:K,T,B,N=map(int,np.fromfile(f,'<i4',4))
 return np.memmap(p,dtype='<i8',mode='r',offset=16,shape=(T,2*K+1,2*K+1,2*K+1,3,2))
def hh(a):return hashlib.sha256(a.astype('<i8').tobytes()).hexdigest()
h=F(1,1000);t=F(0);d=json.load(open('wide36_residual.json'));r=cert(d);y=upper(F(r['riccati_H3_bound_exact']));assert r['tolerance_status']=='CERT_ERROR_BELOW_TOL';t+=h;prev='wide36.bin';rows=[dict(j=1,t=str(t),h=str(h),carry=str(y),bound=float(y),status='ACCEPTED',start=hh(head(prev)[0]),end=hh(head(prev).sum(0)),residual=d['weighted'])]
for j in range(2,31):
 p=f'w{j}';meta=json.loads(sp.check_output(['python','prepare_continuation.py',prev,str(h),p+'_in.bin'],text=True))
 assert np.array_equal(head(prev).sum(0),head(p+'_in.bin')[0])
 ntt=json.loads(sp.check_output(['./ntt3_cert','15','4','4','file',p+'.bin','0',p+'_in.bin'],text=True))
 sp.run(['python','residual_interval.py',p+'.bin','1/10000',str(h),str(6*y),str(y),'8'],check=True,stdout=sp.DEVNULL)
 d=json.load(open(p+'_residual.json'));r=cert(d);ok=r['tolerance_status']=='CERT_ERROR_BELOW_TOL'
 row=dict(j=j,t=str(t+h),h=str(h),start_error=str(y),bound=r['riccati_H3_bound_display'],status='ACCEPTED' if ok else 'NOT_ACCEPTED',start=hh(head(p+'.bin')[0]),end=hh(head(p+'.bin').sum(0)),ntt=ntt,residual=d['weighted'],riccati_denominator_lower=r['riccati_denominator_lower'])
 assert row['start']==rows[-1]['end']
 if ok:
  t+=h;y=upper(F(r['riccati_H3_bound_exact']));row['carry']=str(y)
  if prev!='wide36.bin': os.unlink(prev)
  prev=p+'.bin'
 rows.append(row);json.dump(dict(tolerance='1/10',certified_time=str(t),results=rows),open('weighted_chain.json','w'),indent=2); print(j,row['bound'],row['status'],flush=True)
 if not ok:break
