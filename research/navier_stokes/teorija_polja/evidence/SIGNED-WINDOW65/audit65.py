"""Independent arithmetic and provenance recheck of WINDOW65 artifact."""
import hashlib, json, math, sys, zipfile
from pathlib import Path
p=Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest()=="b4d309414bff80b316a04d18ab588effb1b6ef10473ced3e0e89b634195c86a7"
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    d=json.loads(z.read('window65.json'))
n=0
def c(x):
    global n
    assert x
    n+=1
def close(a,b):return math.isclose(a,b,abs_tol=1e-12,rel_tol=1e-10)
assert len(d['rows'])==72 and len(d['windows'])==9
for r in d['rows']:
    c(r['active']==(r['Z']>0))
    c(close(r['f'],r['Jb']-r['variance']))
    c(close(r['reserve'],r['quad']+2*r['nu']*r['K']**2*r['B']*r['gap']))
    c(close(r['Jb'],r['Jll']+r['Jlh']+r['Jhh']))
    c(close(r['P1'],r['Ja']+r['f']-r['reserve']))
    c(abs(r['Ja'])<=r['remote_cap']+1e-9)
    c(abs(r['Jhh'])<=r['high_cap']+1e-9)
    c(r['gap']>=-1e-11)
for w in d['windows']:
    if w['active']:
        a=max(w['active'],key=lambda x:x['normalized_signed']);p=a['component_impulses']
        c(close(a['normalized_signed'],p['Jb']-p['variance']))
        c(close(p['Jb'],p['Jll']+p['Jlh']+p['Jhh']))
        c(close(w['max_sampled_signed'],a['normalized_signed']))
assert n==594
print('WINDOW65_ARTIFACT_AUDIT',n,'zero arithmetic failures')
