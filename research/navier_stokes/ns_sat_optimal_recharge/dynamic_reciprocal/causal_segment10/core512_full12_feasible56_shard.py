#!/usr/bin/env python3
"""Frozen disjoint shards; each selected case gets one attempt; retain all partial evidence."""
import hashlib,json,subprocess,sys
from pathlib import Path
root=Path(__file__).parent
manifest=json.loads((root/'core512_full12_feasible56_manifest.json').read_text())
selected=sorted((r for r in manifest['rows'] if r['plan']=='FEASIBLE_EXISTING_AUDITED_WIDTH'),key=lambda r:r['id'])
assert len(selected)==56 and len(manifest['rows'])==446 and len(set(r['id'] for r in manifest['rows']))==446
assert all(r['original_status']=='FAIL_NUMERIC' for r in manifest['rows'])
assert sum(r['plan']=='ABSTAIN_RESOURCE' for r in manifest['rows'])==390
shard=int(sys.argv[1]);assert 0<=shard<8
od=Path(sys.argv[2]);od.mkdir(parents=True,exist_ok=False)
results=[]
for r in selected[shard*7:(shard+1)*7]:
    name=r['id'];op=od/(name+'.json');lp=od/(name+'.log')
    status='FAIL';error=None
    with lp.open('w') as log:
        try:
            cp=subprocess.run([sys.executable,str(root/'core512_full12_feasible56.py'),name,str(op)],stdout=log,stderr=subprocess.STDOUT,timeout=360)
            if cp.returncode: error='returncode='+str(cp.returncode)
            elif not op.exists(): error='missing field result'
            else:
                d=json.loads(op.read_text())
                if (d.get('status')=='PASS_CONDITIONAL_IEEE_FULL12_RAW' and d['id']==name and d['field_sha']==r['field_sha'] and d['N']==r['isotropic_N_all'] and len(d['rows'])==2 and len(d['summary'])==10):
                    status=d['status']
                else: error='incomplete or mismatching field result'
        except Exception as e:
            error=repr(e)
    pin=lambda p: hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None
    results.append(dict(id=name,field_sha=r['field_sha'],original_status=r['original_status'],N=r['isotropic_N_all'],status=status,error=error,result_sha256=pin(op),log_sha256=pin(lp)))
    (od/'summary.json').write_text(json.dumps(results,indent=2))
    print('CORE512_FULL12_FIELD '+json.dumps(results[-1]),flush=True)
print('CORE512_FULL12_SHARD '+json.dumps(dict(shard=shard,attempted=len(results),conditional_pass=sum(r['status'].startswith('PASS_') for r in results),failed=sum(r['status']=='FAIL' for r in results))),flush=True)
