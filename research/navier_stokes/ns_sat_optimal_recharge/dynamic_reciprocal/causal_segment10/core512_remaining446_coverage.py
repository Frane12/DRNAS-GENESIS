import json,zipfile,hashlib,subprocess,io
from pathlib import Path
src=Path(__file__).parent
cov=json.loads((src/'core512_remaining446_coverage.json').read_text())
d=subprocess.check_output(['gh','api','/repos/Frane12/DRNAS-GENESIS/actions/artifacts/18006548977/zip'])
assert hashlib.sha256(d).hexdigest()=='7d106160f6f1c826e7bda4a1faa948ec3986b5252f795289be62a1ecd59084bc'
with zipfile.ZipFile(io.BytesIO(d)) as z:
    j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('.json'))))
assert len(j['rows'])==512 and len({r['id'] for r in j['rows']})==512
original={r['id']:r for r in j['rows']}
assert sum(bool(r['qsp_fail']) for r in j['rows'])==270
assert sum(bool(r['qksp_fail']) for r in j['rows'])==280
assert sum(bool(r['qsp_fail'] and r['qksp_fail']) for r in j['rows'])==270
for r in cov['rows']:
    m=original[r['id']]
    assert r['field_sha']==m['field_sha'] and r['original_status']==m['original_status']
    assert [r['iso']['all'],r['iso']['Qsp'],r['iso']['QKsp']]==[m['Na'],m['Nq'],m['Nk']]
    r['Euler_original_Qsp_fail']=m['qsp_fail']
    r['Euler_original_QKsp_fail']=m['qksp_fail']
    r['Euler_original_Qsp_leaf_pair']=m['old_qsp']
    r['Euler_original_QKsp_leaf_pair']=m['old_qksp']
    if r['Euler_partial']!='PASS_CONDITIONAL_IEEE_EULER':
        r['Euler_partial']='ABSTAIN_ORIGINAL_EULER_FAIL_NOT_RECHECKED' if m['qsp_fail'] or m['qksp_fail'] else 'NO_ORIGINAL_EULER_GRID_FAIL_NOT_NEW_CERTIFICATE'
assert len(cov['rows'])==446
Path('core512_remaining446_originalmask_join.json').write_text(json.dumps(cov,separators=(',',':'),sort_keys=True))
print('exact coverage',cov['counts'],'Euler partial rechecks in remaining roster',sum(r['Euler_partial']=='PASS_CONDITIONAL_IEEE_EULER' for r in cov['rows']))
