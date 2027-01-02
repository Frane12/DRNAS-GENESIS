"""Recompute all acceptance decisions from archived exact rational A,R,y."""
from fractions import Fraction as F
import json
from method_limits import check
import sys
doc=json.load(open(sys.argv[1] if len(sys.argv)>1 else 'weighted_chain.json'))
rows=doc['results'];t=F(0);prev=None;carry=None
for r in rows:
 w=r['residual'];h=F(r['h']);init=F(w['initial_bound'])
 if carry is not None:
  assert init==carry and r['start']==prev
 d=dict(T=str(h),H3=dict(A3_upper=w['A_upper'],R3_upper=w['R_upper'],initial_H3_bound=w['initial_bound']))
 c=check(d,F(doc['tolerance']))
 accepted=c['tolerance_status']=='CERT_ERROR_BELOW_TOL'
 assert accepted==(r['status']=='ACCEPTED')
 if accepted:
  b=F(c['riccati_H3_bound_exact']);carry=F(r['carry']);assert b<=carry<b+F(1,1<<60)
  t+=h;prev=r['end'];assert t==F(r['t'])
 else:
  assert r==rows[-1]
assert t==F(doc['certified_time'])
print(json.dumps(dict(status='PASS',decisions=len(rows),certified_time=str(t),error_upper=str(carry),strict_chain=True)))
