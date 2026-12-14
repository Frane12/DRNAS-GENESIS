import json,sys
from pathlib import Path
root=Path(sys.argv[1]);files=list(root.rglob('result-*.json'));data={}
for p in files:
    d=json.loads(p.read_text());s=d['summary'];key=(s['case'],s['n'],s['refine']);assert key not in data;data[key]=d
profiles={'H12':(48,64),'wideA':(32,48),'wideB':(32,48)}
assert len(data)==9
metrics=('E','C','Z','B','Pc','Cprime','Krad','Kh','Kpair','Kmin','minority_Z','Kfull')
out={}
for name,(nlo,nhi) in profiles.items():
    a,b,c=(data[(name,nlo,1)],data[(name,nhi,1)],data[(name,nlo,2)])
    assert all(x['summary']['sample_count']==a['summary']['sample_count'] for x in (b,c))
    if name=='H12':assert a['summary']['input_sha256']==b['summary']['input_sha256']==c['summary']['input_sha256']
    def diff(x,y):
        assert all(abs(p['t']-q['t'])<1e-12 for p,q in zip(x['rows'],y['rows']))
        return {k:max(abs(p[k]-q[k]) for p,q in zip(x['rows'],y['rows']))/max(1e-12,max(abs(q[k]) for q in y['rows'])) for k in metrics}
    space,time=diff(a,b),diff(a,c)
    gates=dict(space=max(space.values())<=.05,time=max(time.values())<=.02,edge=max(x['summary']['edgeJ_max'] for x in (a,b,c))<=.05)
    out[name]=dict(space=space,time=time,gates=gates,screen='SAMPLED_QUALIFIED' if all(gates.values()) else 'REFINEMENT_REQUIRED',finest=b['summary'],time_refined=c['summary'])
res=dict(scope='sampled comparison only; thresholds predeclared; no interval or global proof',cases=out,universal_regularity='OPEN')
Path('comparison51.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
print('HELICAL51_COMPARISON',json.dumps(res),flush=True)
