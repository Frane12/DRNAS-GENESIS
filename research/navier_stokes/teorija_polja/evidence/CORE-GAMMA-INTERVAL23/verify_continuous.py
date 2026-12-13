"""Exact postprocessing of INTERVAL23 majorantes; checks a continuous curvature sign."""
from pathlib import Path
from fractions import Fraction as Q
import json
p=Path(__file__).parent
rows=json.loads((p/'interval23_results.json').read_text())
case=next(r for r in rows if r['name']=='critical')
q1,q2,q3=[Q(v['rational']) for v in case['q'][1:]]
assert q1==0 and q2>0
checks=[]
for rec in case['records']:
    h=Q(rec['h']['rational']);q4=Q(rec['Q4']['rational'])
    m=q2+min(Q(0),q3)*h-q4*h*h/2
    checks.append(dict(h=str(h),curvature_lower=str(m),approx=float(m),positive=m>0))
assert next(x for x in checks if x['h']=='1/10000')['positive']
assert not next(x for x in checks if x['h']=='1/1000')['positive']
(p/'continuous_results.json').write_text(json.dumps(checks,indent=2))
print('continuous q growth certified for 0<t<=1/10000')
