import json,sys,hashlib,zipfile,subprocess,io
from pathlib import Path
src=Path(__file__).parent
idx=int(sys.argv[1]);count=5;assert 0<=idx<count
data=subprocess.check_output(['gh','api','/repos/Frane12/DRNAS-GENESIS/actions/artifacts/18006548977/zip'])
assert hashlib.sha256(data).hexdigest()=='7d106160f6f1c826e7bda4a1faa948ec3986b5252f795289be62a1ecd59084bc'
with zipfile.ZipFile(io.BytesIO(data)) as z:
    d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('.json'))))
rows=d['rows']
sel=sorted((r for r in rows if (r['qsp_fail'] and r['Nq']<=256) or (r['qksp_fail'] and r['Nk']<=256)),key=lambda r:r['id'])
assert len(sel)==25 and all(max(r['Nq'],r['Nk'])<=256 for r in sel)
for r in sel:assert r['original_status']=='FAIL_NUMERIC'
ro=Path(f'euler_feasible_{idx}');ro.mkdir(exist_ok=True)
out=[]
for k,r in enumerate(sel):
    if k%count!=idx:continue
    dest=ro/(r['id']+'.json');logs=ro/(r['id']+'.log')
    proc=subprocess.run([sys.executable,str(src/'core512_Euler_shifted_feasible_case.py'),r['id'],r['field_sha'],str(dest)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    logs.write_text(proc.stdout)
    x=dict(id=r['id'],field_sha=r['field_sha'],original_status=r['original_status'],original_qsp_fail=r['qsp_fail'],original_qksp_fail=r['qksp_fail'],Nq=r['Nq'],Nk=r['Nk'],returncode=proc.returncode,status='PASS_CONDITIONAL_IEEE_EULER' if proc.returncode==0 else 'FAIL_OR_ABSTAIN',result=json.loads(dest.read_text()) if dest.exists() else None,log=logs.name)
    out.append(x);print('CORE512_EULER_FEASIBLE_ROW',r['id'],x['status'],flush=True)
    (ro/'summary.json').write_text(json.dumps(dict(shard=idx,selection=[z['id'] for z in sel],rows=out),indent=2))
# Larger-N original Euler failures remain explicit unexecuted, not inferred PASS.
if idx==0:
    disposition=[dict(id=r['id'],original_status=r['original_status'],qsp_fail=r['qsp_fail'],qksp_fail=r['qksp_fail'],Nq=r['Nq'],Nk=r['Nk'],disposition='SELECTED' if r in sel else 'ABSTAIN_RESOURCE_N_GT_256' if r['qsp_fail'] or r['qksp_fail'] else 'NOT_EULER_FAILURE') for r in rows]
    (ro/'disposition_all512.json').write_text(json.dumps(disposition,indent=2))
print('CORE512_EULER_FEASIBLE_FINISH',idx,len(out),sum(x['status']=='PASS_CONDITIONAL_IEEE_EULER' for x in out),flush=True)
