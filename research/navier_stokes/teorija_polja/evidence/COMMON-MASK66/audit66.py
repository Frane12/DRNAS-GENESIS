"""Independent exported JSON audit (not independent PDE solve)."""
import hashlib,json,math,sys,zipfile
from pathlib import Path
p=Path(sys.argv[1]);assert hashlib.sha256(p.read_bytes()).hexdigest()=="881c24531256365be325c720c628e1129286c1deace901c4ac4ee150011a6eb5"
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    d=json.loads(z.read('mask66.json'))
assert len(d['rows'])==24
n=0
def c(x):
    global n
    assert x
    n+=1
def close(a,b):return math.isclose(a,b,abs_tol=1e-12,rel_tol=1e-9)
for r in d['rows']:
    c(close(r['pair']['Jb']['direct'],r['L1']+r['L2']+r['L3']))
    for p in r['pair'].values():
        c(close(p['full']-p['common_fine'],p['direct']))
        c(close(p['common_fine']-p['coarse'],p['common_field_change']))
        c(close(p['direct']+p['common_field_change'],p['total']))
        c(close(p['full']-p['coarse'],p['total']))
    if r['K']<=16:
        c(abs(r['L3'])<1e-12)
        c(abs(r['L1'])<=r['linear_cap']+1e-10)
        c(abs(r['L2'])<=r['quadratic_cap']+1e-10)
for g in d['groups']:
    a=[r['pair'][g['field']] for r in d['rows'] if r['K']==g['K']]
    for k,out in [('direct','abs_direct'),('common_field_change','abs_common_field_change'),('total','abs_total')]:
        c(close(sum(abs(p[k]) for p in a),g[out]))
    c(sum(p['common_fine']*p['coarse']<0 for p in a)==g['common_sign_flips'])
    c(sum(p['full']*p['coarse']<0 for p in a)==g['full_sign_flips'])
assert n==294
print('MASK66_ARTIFACT_AUDIT',n,'zero arithmetic failures')
