"""Reproduce archive integrity and numerical summary, not a PDE proof."""
import base64, hashlib, io, json, math, sys, zipfile
from pathlib import Path

NAME = 'DRNAS_FT31_kriticni_rep_pilot.zip'
SHA = '7b211746ac1bddc672e34e8dd560ef1d11381698ae9964d22b40f88b2bddaf80'
path = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name(NAME+'.b64')
raw = path.read_bytes()
if path.suffix=='.b64':
    raw = base64.b64decode(raw.strip(), validate=True)
assert len(raw)==6746 and hashlib.sha256(raw).hexdigest()==SHA
with zipfile.ZipFile(io.BytesIO(raw)) as z:
    assert z.testzip() is None
    assert set(z.namelist()) == {'test.py','results48.jsonl','results64.jsonl','results96_mid.jsonl','results96_small.jsonl'}
    runs = [json.loads(l) for n in z.namelist() if n.endswith('.jsonl') for l in z.read(n).splitlines()]
assert len(runs)==9 and sum(len(r['rows']) for r in runs)==45
assert sorted((r['n'],r['r']) for r in runs)==[(48,.6),(48,.8),(48,1.1),(64,.6),(64,.6),(64,.8),(64,1.1),(96,.6),(96,.8)]
for r in runs:
    a=r['rows']
    assert len(a)==5 and all(math.isfinite(v) for x in a for v in x.values())
    assert abs(a[0]['E']-1)<1e-14 and abs(a[0]['G']-10)<1e-13
    assert all(x['E']>=y['E'] for x,y in zip(a,a[1:]))
    assert all(abs(x['threshold']-.02*x['G'])<1e-14 for x in a)
    assert math.isclose(r['dt']*r['steps'], .003*r['r']**2/.05, rel_tol=1e-13)
a,b=sorted((r for r in runs if r['n']==64 and r['r']==.6),key=lambda r:r['dt'])
assert math.isclose(b['dt'],2*a['dt'])
assert all(math.isclose(x['t'],y['t'],abs_tol=1e-14) for x,y in zip(a['rows'],b['rows']))
dt_err=max(abs(x['crit']-y['crit']) for x,y in zip(a['rows'],b['rows']))
spatial={}
for radius in (.8,.6):
    lo=next(r for r in runs if r['n']==64 and r['r']==radius)
    hi=next(r for r in runs if r['n']==96 and r['r']==radius)
    spatial[str(radius)]=abs(hi['rows'][0]['crit']/lo['rows'][0]['crit']-1)
assert dt_err<4.7e-7 and spatial['0.8']>.25 and spatial['0.6']>.43
print(json.dumps({'archive_sha256':SHA,'crc':'PASS','runs':len(runs),'samples':45,'max_initial_E_error':max(abs(r['rows'][0]['E']-1) for r in runs),'max_initial_G_error':max(abs(r['rows'][0]['G']-10) for r in runs),'max_div':max(x['div'] for r in runs for x in r['rows']),'max_crit':max(x['crit'] for r in runs for x in r['rows']),'dt_pair_max_abs_crit_error':dt_err,'initial_N64_to_N96_relative_crit_error':spatial,'status':'archive audit PASS; spatial convergence NOT_ESTABLISHED; R3 UNKNOWN'},indent=2))
