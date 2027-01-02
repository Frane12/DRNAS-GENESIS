from fractions import Fraction as F
from pathlib import Path
import subprocess as sp,json
from method_limits import check
import numpy as np
def upper(x):s=1<<60;return F((x.numerator*s+x.denominator-1)//x.denominator,s)
first=json.load(open('k5_h3_residual.json')); cert=check(first);assert cert['riccati_status']=='CERT_PASS_CONTINUATION'
y=upper(F(cert['riccati_H3_bound_exact']));t=F(1,10000);prev='k5_h3.bin';h=F(1,10000);results=[dict(j=1,t=str(t),h=str(h),bound_display=float(y),status='ACCEPTED',carry=str(y),source='original exact input')]
for j in range(2,9):
 name=f'chain{j}';meta=sp.check_output(['python3','prepare_continuation.py',prev,str(h),name+'_input.bin'],text=True);meta=json.loads(meta)
 mod=sp.check_output(['./ntt3_cert','15','4','4','file',name+'.bin','0',name+'_input.bin'],text=True);mod=json.loads(mod)
 sp.run(['python3','residual_interval.py',name+'.bin','1/10000',str(h),str(6*y),str(y)],check=True,stdout=sp.DEVNULL)
 d=json.load(open(name+'_residual.json'));r=check(d)
 ok=r['riccati_status']=='CERT_PASS_CONTINUATION' and r['tolerance_status']=='CERT_ERROR_BELOW_TOL'
 row=dict(j=j,t=str(t+h),h=str(h),bound_display=r['riccati_H3_bound_display'],start_error_bound=str(y),status='ACCEPTED' if ok else 'NOT_ACCEPTED',continuity=meta,ntt=mod)
 if ok:
  y=upper(F(r['riccati_H3_bound_exact']));row['carry']=str(y);prev=name+'.bin';t+=h
 else:
  row['reason']=r['tolerance_status']; results.append(row); print(row,flush=True);break
 results.append(row);print(row,flush=True)
json.dump(dict(tolerance='1/10',certified_time=str(t),results=results),open('chain_result.json','w'),indent=2)
