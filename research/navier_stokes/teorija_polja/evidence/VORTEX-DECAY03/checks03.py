"""Verify the stored summary and key numerical claims, including the conditional constants."""
import math,json
from pathlib import Path
import numpy as np
x=json.loads(Path('audit03.json').read_text())
assert len(x['layers'])==2 and len(x['controls'])==10
for v in x['layers']:
    for q in v['intervals']:
        assert 0<=q['vol_time20']<=q['tight_Y20']<=q['energy_limit']+2e-6
        assert abs(q['energy_error'])<2e-6
        assert abs(q['integrated_error'])<1e-8
    ratio=v['thresholds']['20.0']['ratio']
    assert 230<ratio<231
for n,g in x['gates'].items():
    assert min(q['checks']['min_margin'] for q in g.values())>=-1e-10
    for q in g.values():
        for i in q['intervals']:
            assert i['P']<=i['positive']+1e-12 and i['positive']<=i['Cauchy']+1e-12
            assert abs(i['M_error'])<.001
for c in x['controls']:
    assert abs(c['E']-1.2536)<1e-10
    assert (c['late']>20)==(c['amp']>=.24)
dense=x['dense']['dense-256-384']
assert 24.6<dense['0.4']['V']['20']/dense['0.64']['V']['20']<24.7
C=4*(4*math.pi/3)**(-2/3)
D=9/(2*math.sqrt(2))
assert abs((math.sqrt(3)/C)**1.5/D-.375095667065)<1e-10
r=np.arange(0,20001)/1000
g=np.clip(r-1,0,1)
p=g*(r-1-.5*g)
assert np.all(p>=0) and np.all(p<=r*r/6+1e-12)
assert np.all(g*r<=r*r/2+1e-12) and np.min(p[r>=2])>=.5
print('OK: 4 grids, 10 controls, 2 time series at H=20, 20001 scalar checks')
