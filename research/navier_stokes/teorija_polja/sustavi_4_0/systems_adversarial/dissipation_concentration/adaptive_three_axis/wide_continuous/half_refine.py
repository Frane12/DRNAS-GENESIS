from fractions import Fraction as F
import subprocess as sp,json,hashlib
import numpy as np
from method_limits import check
from pathlib import Path
def head(p):
 K,T,B,N=map(int,np.fromfile(p,'<i4',4));return np.memmap(p,dtype='<i8',mode='r',offset=16,shape=(T,2*K+1,2*K+1,2*K+1,3,2))
def hh(a):return hashlib.sha256(a.astype('<i8').tobytes()).hexdigest()
r=json.load(open('weighted_chain.json'))['results'][12];assert r['status']=='ACCEPTED';y=F(r['carry']);prev='w13.bin';t=F(r['t']);h=F(1,2000);rows=[]
for j in range(1,3):
 p=f'half{j}';sp.run(['python','prepare_continuation.py',prev,str(h),p+'_in.bin'],check=True,stdout=sp.DEVNULL);assert np.array_equal(head(prev).sum(0),head(p+'_in.bin')[0])
 ntt=json.loads(sp.check_output(['./ntt3_cert_checked','15','4','4','file',p+'.bin','0',p+'_in.bin'],text=True))
 sp.run(['python','residual_interval.py',p+'.bin','1/10000',str(h),str(6*y),str(y),'8'],check=True,stdout=sp.DEVNULL)
 d=json.load(open(p+'_residual.json'));w=d['weighted'];assert d['mean_residual_exact_zero'];c=check(dict(T=str(h),H3=dict(A3_upper=w['A_upper'],R3_upper=w['R_upper'],initial_H3_bound=w['initial_bound'])))
 ok=c['tolerance_status']=='CERT_ERROR_BELOW_TOL';row=dict(t_proposed=str(t+h),h=str(h),input_carry=str(y),start=hh(head(p+'.bin')[0]),end=hh(head(p+'.bin').sum(0)),status='ACCEPTED' if ok else 'NOT_ACCEPTED',bound=c['riccati_H3_bound_display'],residual=w,ntt=ntt)
 assert row['start']==(r['end'] if j==1 else rows[-1]['end'])
 if ok:
  b=F(c['riccati_H3_bound_exact']);sc=1<<60;y=F((b.numerator*sc+b.denominator-1)//b.denominator,sc);row['carry']=str(y);prev=p+'.bin';t+=h
 rows.append(row);json.dump(dict(tolerance='1/10',certified_time=str(t),parent=r['end'],rows=rows),open('half_refine.json','w'),indent=2); print(row['t_proposed'],row['bound'],row['status'],flush=True)
 if not ok:break
