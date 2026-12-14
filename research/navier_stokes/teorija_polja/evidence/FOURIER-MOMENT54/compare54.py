"""One new H12 time-refined profile against frozen HELICAL52 coarse96."""
import json,sys,hashlib,math
from pathlib import Path
coarse,fine,out=map(Path,sys.argv[1:4])
raw=coarse.read_bytes()
assert hashlib.sha256(raw).hexdigest()=='606babc39c0e6fcca0457a89c5a80fa2ea244d5f28371fa75c0ae7c63bdfdd75'
a,b=json.loads(raw),json.loads(fine.read_text())
s,t=a['summary'],b['summary']
for x in (s,t):
    assert x['case']=='H12' and x['n']==96 and x['nu']==.005 and x['input_sha256']=='ee5fd29564fe857896999a9378f74d69541f2ff735dd76883a73dd4ee259d4fe'
assert s['T']==t['T']==50/9 and s['refine']==1 and t['refine']==2 and s['dt']==2*t['dt']
u,v=a['rows'],b['rows']
assert len(u)==len(v)==s['sample_count']==t['sample_count']==37
assert all(p['cell']==q['cell'] and abs(p['t']-q['t'])<1e-12 for p,q in zip(u,v))
metrics=('E','C','Z','B','Pc','Cprime','Krad','Kh','Kpair','Kmin','minority_Z','Kfull')
diff={k:max(abs(p[k]-q[k]) for p,q in zip(u,v))/max(1e-12,max(abs(q[k]) for q in v)) for k in metrics}
assert all(math.isfinite(x) for x in diff.values())
edge=max(s['edgeJ_max'],t['edgeJ_max'])
passed=max(diff.values())<=.02 and edge<=.05
res=dict(scope='sampled T3 temporal pair at fixed 96; not continuum certificate or new initial condition',source_run=49277867229,source_artifact=16749365223,metrics=diff,max_temporal=max(diff.values()),edge_both=edge,temporal_pass=passed,status='SAMPLED_QUALIFIED' if passed else 'REFINEMENT_REQUIRED',old=s,new=t,global_R3='OPEN')
out.write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
print('HELICAL54_COMPARISON',json.dumps(res),flush=True)
