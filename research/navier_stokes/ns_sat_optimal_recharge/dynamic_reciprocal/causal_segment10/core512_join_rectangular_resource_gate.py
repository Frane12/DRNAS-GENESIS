import json,hashlib,subprocess,io,zipfile,math
from pathlib import Path
src=Path(__file__).parent
rect=json.loads((src/'core512_exact_rectangular_support_pinned.json').read_text())['rows'];rr={x['id']:x for x in rect};assert len(rr)==512
data=subprocess.check_output(['gh','api','/repos/Frane12/DRNAS-GENESIS/actions/artifacts/18006548977/zip']);assert hashlib.sha256(data).hexdigest()=='7d106160f6f1c826e7bda4a1faa948ec3986b5252f795289be62a1ecd59084bc'
with zipfile.ZipFile(io.BytesIO(data)) as z:d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('.json'))))
cap=256**3;out=[]
for x in d['rows']:
    r=rr[x['id']];assert x['field_sha']==r['sha'];assert x['original_status']==r['original_status']
    has=bool(x['qsp_fail'] or x['qksp_fail']);prev=has and max(x['Nq'],x['Nk'])<=256
    N=tuple(max(a,b) for a,b in zip(r['Q'],r['K']));v=math.prod(N)
    new=has and not prev and v<=cap
    fullprev=x['original_status']=='FAIL_NUMERIC' and r['iso'][0]<=256
    fullnew=x['original_status']=='FAIL_NUMERIC' and not fullprev and math.prod(r['A'])<=cap
    out.append(dict(id=x['id'],sha=x['field_sha'],original_status=x['original_status'],qsp_fail=x['qsp_fail'],qksp_fail=x['qksp_fail'],prior_Euler=prev,Euler_rectangle=N,Euler_volume=v,new_Euler_feasible=new,full12_rectangle=r['A'],full12_volume=math.prod(r['A']),new_full12_feasible=fullnew))
new=[x for x in out if x['new_Euler_feasible']];nf=[x for x in out if x['new_full12_feasible']];s=dict(original_Euler_unique=sum(bool(x['qsp_fail'] or x['qksp_fail']) for x in out),prior25=sum(x['prior_Euler'] for x in out),new_Euler=new,new_full12=nf,cap=cap,scope='Actual original failure join; no new grid execution')
assert s['original_Euler_unique']==280 and s['prior25']==25
print('CORE512_RECT_RESOURCE_JOIN '+json.dumps(s))
Path('core512_rect_resource_join.json').write_text(json.dumps(dict(summary=s,rows=out),indent=2))
