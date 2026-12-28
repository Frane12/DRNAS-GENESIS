#!/usr/bin/env python3
"""Reduce original successful raw audit without mixing control-line samples."""
import json, pathlib, sys
p=pathlib.Path(__file__).parent
a=json.load(open(p/'NEMESIS_CAUSAL_RECORD_PARTIAL_RAW_AND_SELECTED_ACTUAL.json'))
inventory=json.load(open(p.parent/'causal_segment9'/'EXTREME-RECORD-LINEAGE-COMPLETE-INVENTORY.json'))
M=inventory['initial']['Z0']
selected=[]; alternative=[]
for r in a['raw']['rows']:
    m=[x for x in inventory['actualSavedRows'] if abs(x['t']-r['t'])<1e-12]
    assert len(m)==1,(r['t'],len(m))
    if abs(m[0]['Z']-r['Z'])<=1e-9 and abs(r['t']-.050175)>1e-12 and abs(r['t']-.0597)>1e-12:
        selected.append(r)
    else:
        alternative.append(dict(t=r['t'],Z_arch=r['Z'],Z_selected=m[0]['Z'],absolute_difference=r['Z']-m[0]['Z'],reason='alternate spatial/control field, not chosen native splice'))
assert len(selected)==7 and len(alternative)==2
def integral(k):
    return sum((b['t']-a['t'])*(a[k]+b[k])/2 for a,b in zip(selected,selected[1:]))
A=integral('donor_clock');B=integral('Z2q2');heat=integral('heat');J=integral('J')
theta=B/(M*M*heat);P=M*a['raw']['terminal']['delta']*theta
result=dict(times=[r['t'] for r in selected],A=A,B=B,heat=heat,theta=theta,P=P,J=J,J_defect=J-a['raw']['terminal']['I'],AP=A*P,AB=A*B,M_over_Psq=M/P**2,high=integral('high'),low=integral('low_correction'),partition=J-integral('high')-integral('low_correction'))
for k,v in result.items():
    expected=a['selected_lineage_reduced'][k]
    if k=='times': assert v==expected
    else: assert abs(v-expected)<=1e-12*max(1.,abs(v),abs(expected)),(k,v,expected)
print(json.dumps(dict(scope='partial before first doubling; selected numerical snapshots only, coarse quadrature without remainder, no continuous first stage, no complete controls',result=result,alternative=alternative),indent=2))
