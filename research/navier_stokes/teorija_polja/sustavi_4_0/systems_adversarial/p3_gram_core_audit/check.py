"""Validate saved independent results. Optionally compare to both source folders."""
import json,sys,subprocess
from pathlib import Path
from fractions import Fraction as F
def get(name):
    return json.loads(Path(name).read_text())
assert __debug__
if sys.flags.optimize:raise ValueError("Do not use python -O.")
t=get('threshold.json')
assert F(t['thresholds'][0]['R_upper'])<F('4.9922')<F('4.99225')<F(t['thresholds'][1]['R_lower'])
d=get('geometry.json')
assert len(d['positive_intervals'])==1 and F(d['truncated_quarter'])<0<F(d['values']['1/4'])
a,b=[get('moment_12_%d_1.json'%n) for n in (48,72)]
assert a['rank']==b['rank']==48
for key in ('plain','weighted','adapted'):
    for deg in ('0','4'):
        assert abs(a[key][deg]-b[key][deg])<1e-8
        assert 0<b[key][deg]<1
assert abs(b['adapted']['4']-.90023113)<2e-8
assert b['errC']<1e-9 and b['errCp']<1e-8
assert b['deltaC3']>0>b['deltaL3']
s=get('moment_12_32_2.json')['signs']
for p in ('3','4','6','8'):
    assert s['1.5'][p][0]>0>s['1.5'][p][1]
    assert s['1.75'][p][0]<0
z=get('three_d.json')
assert len(z)==12
for c in z:
    n,e=c['N'],c['eps']
    assert len(c['rows'])==6
    v=c['rows'][0]['J4prime']/e**1.5
    expected=F(d['values'][str(F(e))])
    if n>=3:assert abs(v-float(expected))<1e-11
    if n==2 and e==.25:assert abs(v-float(F(d['truncated_quarter'])))<1e-11
    assert max(max(r['energy_error'],r['div_error']) for r in c['rows'])<1e-12
    if n==3 and e==.25:
        q=c['rows'][2]
        assert abs(q['moment128']['error'])>abs(q['moment128']['J3'])
        assert abs(q['moment128']['lapdef'])<4e-12
print('PASS thresholds, geometry, two Gram quadratures, four moments and twelve 3D runs')
if len(sys.argv)>1:
    path=Path(sys.argv[1])
    for name,oid in get('manifest.json').items():
        assert subprocess.check_output(['git','hash-object',str(path/name)]).decode().strip()==oid
    print('PASS 19 files in published folder')
if len(sys.argv)>2:
    data=json.loads(Path(sys.argv[2]).read_text())
    target=[[c['N'],c['eps'],[[r[k] for k in ('t','b','Lb','w','J4prime')] for r in c['rows']]] for c in data['controls']]
    for N in (2,3):
        errors={k:0 for k in ('b','Lb','w','J4prime')}
        for n,e,rows in target:
            if n!=N:continue
            ours=next(v['rows'] for v in z if v['N']==n and v['eps']==e)
            for i,rec in enumerate(rows):
                assert abs(ours[i]['t']-rec[0])<1e-12
                for j,k in enumerate(errors):
                    errors[k]=max(errors[k],abs(ours[i][k]-rec[j+1]))
        assert max(errors.values())<(2.e-9 if N==2 else 1.e-10)
        print(N,errors)
