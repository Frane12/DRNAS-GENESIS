#!/usr/bin/env python3
"""Independent exact artifact row/ownership audit, no PDE replay."""
from fractions import Fraction as F
import sys,json,itertools
sys.set_int_max_str_digits(0)
a=json.load(open(sys.argv[1]));b=json.load(open(sys.argv[2]))
assert a['checkpoint_payload']==b['checkpoint_payload'] and a['chain_terminal']==b['chain_terminal']
assert len(a['rows'])==len(b['rows'])==100
def exact(x):return F(x['exact']) if isinstance(x,dict) else F(x)
def iv(x):return [exact(v) for v in x]
def enc(x):return {'exact':str(x),'preview':float(x)}
def sign(x):
 lo,hi=iv(x)
 return 'positive' if lo>0 else ('negative' if hi<0 else ('zero' if lo==hi==0 else 'undecided'))
for i,(r,s) in enumerate(zip(a['rows'],b['rows'])):
 assert r['index']==s['index']==i and r['dependency']==s['dependency']
 assert exact(r['start'])==exact(s['start'])==F(i,10000)
 assert exact(r['end'])==exact(s['end'])==F(i+1,10000)
 assert iv(r['H_total_low_curvature'])==[sum(v) for v in zip(iv(r['HH_low_curvature']),iv(r['HM_low_curvature']))]
 assert sign(r['low_receive'])=='positive' and sign(r['low_export'])=='negative'
 assert iv(r['low_export'])==[-iv(r['low_receive'])[1],-iv(r['low_receive'])[0]]
counts={z:sum(sign(r['H_total_low_curvature'])==z for r in a['rows']) for z in ('positive','negative','zero','undecided')}
assert counts==dict(positive=99,negative=0,zero=0,undecided=1)==a['summary']['counts']['H_total_low_curvature']
r=next(r for r in a['rows'] if sign(r['H_total_low_curvature'])=='undecided')
assert iv(r['H_total_low_curvature'])[0]<=0<=iv(r['H_total_low_curvature'])[1]
bands=('L','M','H');coeff=b['polynomials']['all_transfers'];assert set(coeff)=={i+j+m for i,j,m in itertools.product(bands,repeat=3)}
ledger=[]
for i,j,m in itertools.product(bands,repeat=3):
 k=i+j+m;reverse=j+i+m
 c=iv(coeff[k]);d=iv(coeff[reverse])
 assert len(c)==len(d) and all(x+y==0 for x,y in zip(c,d))
 # every channel's exact affine polynomial, not claiming all27 full degree4 true intervals.
 row=dict(channel=k,receiver=i,donor=j,mediator=m,reverse=reverse,exact_affine_coefficients=[enc(x) for x in c],
 actual_full_degree4_interval_status='proved_zero_by_skew' if i==j else ('actual_low_receiver_enclosed' if i=='L' else ('exact_negative_of_low_receiver_enclosure' if j=='L' else 'not_independently_interval_enclosed')))
 ledger.append(row)
out=dict(scope='exact inspection of pinned actual full degree4 first100 artifact; unresolved is not negative; 27-channel affine polynomial index and signed true low-receiver ownership',checkpoint_payload=a['checkpoint_payload'],chain_terminal=a['chain_terminal'],counts=counts,unresolved_row=r,ledger=ledger)
print('UNRESOLVED_ACTUAL_ROW',json.dumps(r),flush=True)
print('CHANNEL_27_LEDGER',json.dumps(ledger),flush=True)
json.dump(out,open(sys.argv[3],'w'),sort_keys=True)
