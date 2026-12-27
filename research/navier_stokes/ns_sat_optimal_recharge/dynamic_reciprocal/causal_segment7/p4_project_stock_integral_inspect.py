#!/usr/bin/env python3
"""Read pinned physical stocks, exact rational endpoint/integral audit."""
from fractions import Fraction as F
import sys,json
sys.set_int_max_str_digits(0)
a=json.load(open(sys.argv[1]));assert len(a['rows'])==100
def exact(x):return F(x['exact'])
def iv(x):return [exact(v) for v in x]
def enc(x):
 if isinstance(x,F):return {'exact':str(x),'preview':float(x)}
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,(list,tuple)):return [enc(v) for v in x]
 return x
def sign(a):return 'positive' if a[0]>0 else ('negative' if a[1]<0 else ('zero' if a[0]==a[1]==0 else 'undecided'))
for i,r in enumerate(a['rows']):
 assert r['index']==i and exact(r['start'])==F(i,10000) and exact(r['end'])==F(i+1,10000)
out={}
for j in ('1','2'):
 out[j]={}
 for k in ('total','total_over_Z','mixed_sum'):
  v=[iv(r['j'][j][k]) for r in a['rows']]
  out[j][k]=dict(counts={s:sum(sign(x)==s for x in v) for s in ('positive','negative','zero','undecided')},
   first=v[0],last=v[-1],integral=[sum(x[d] for x in v)/10000 for d in range(2)])
print('PROJECT_STOCK_TOTAL_INTEGRALS',json.dumps(enc(out)),flush=True)
json.dump(enc(dict(scope='same actual first100 periodic projected stocks, exact endpoint/integral postprocessing',checkpoint_payload=a['checkpoint_payload'],chain_terminal=a['chain_terminal'],summary=out)),open(sys.argv[2],'w'),sort_keys=True)
