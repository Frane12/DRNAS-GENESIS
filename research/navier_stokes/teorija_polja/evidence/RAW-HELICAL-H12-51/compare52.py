"""Reuse archived HELICAL51 outputs; compare only three new 96^3 trajectories.
No repeated low-resolution integrations, no new proof admission.
"""
import json,sys,hashlib
from pathlib import Path
from fractions import Fraction
root=Path(sys.argv[1])
files=list(root.rglob('result-*.json'))
data={}
for p in files:
    d=json.loads(p.read_text());s=d['summary'];key=(s['case'],s['n'],s['refine'])
    assert key not in data,(key,p)
    data[key]=d
assert len(data)==12,sorted(data)
old=(root/'old'/'frozen-h12-initial'/'h12-initial.json')
assert hashlib.sha256(old.read_bytes()).hexdigest()=='ee5fd29564fe857896999a9378f74d69541f2ff735dd76883a73dd4ee259d4fe'
metrics=('E','C','Z','B','Pc','Cprime','Krad','Kh','Kpair','Kmin','minority_Z','Kfull')
out={}
for name,nlo in [('H12',64),('wideA',48),('wideB',48)]:
    lo=data[(name,nlo,1)]
    hi=data[(name,96,1)]
    a,b=lo['summary'],hi['summary']
    assert a['case']==b['case']==name and a['nu']==b['nu'] and a['T']==b['T'] and a['dt']==b['dt']
    assert len(lo['rows'])==len(hi['rows']) and len(lo['rows'])==a['sample_count']==b['sample_count']
    assert all(abs(p['t']-q['t'])<1e-12 and p['cell']==q['cell'] for p,q in zip(lo['rows'],hi['rows']))
    if name=='H12':assert a['input_sha256']==b['input_sha256']=='ee5fd29564fe857896999a9378f74d69541f2ff735dd76883a73dd4ee259d4fe'
    diff={k:max(abs(p[k]-q[k]) for p,q in zip(lo['rows'],hi['rows']))/max(1e-12,max(abs(q[k]) for q in hi['rows'])) for k in metrics}
    gates=dict(space=max(diff.values())<=.05,edge_both=max(a['edgeJ_max'],b['edgeJ_max'])<=.05,edge96=b['edgeJ_max']<=.05)
    # A time-refined lower grid does not certify the time step at 96.
    out[name]=dict(old_grid=nlo,new_grid=96,space=diff,gates=gates,spatial_screen='SAMPLED_QUALIFIED' if gates['space'] and gates['edge_both'] else 'REFINEMENT_REQUIRED',temporal96='NOT_RUN',old=a,new=b,majorant_reduction=1-b['relative_combined_to_radial'] if b['relative_combined_to_radial'] is not None else None)
res=dict(scope='sampled T3 spatial comparison only; temporal96 not run; no interval or R3 certificate',reused_run=49275951436,reused_profiles=9,new_profiles=3,cases=out,universal_regularity='OPEN')
Path('comparison52.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
print('HELICAL52_COMPARISON',json.dumps(res),flush=True)
