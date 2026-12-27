import json,zipfile,hashlib,subprocess
from pathlib import Path
pins=[[18007240248,"bb4c56e0b28646a1cfe334f5039f478f6540619a0e35030cce21b785e5f040ec"],[18007081017,"16a75784ffec52e6d167e3b556726aacf409356216562d85535c81301d6a8502"],[18006995312,"202076636ac2211a513a7ca0b51380e9a96506f6d912932c34b5db2f5182c744"],[18006970697,"0ce3d0d8fc71e80dd8fa4f7781e45e9fd12317f744b97aa5df3e81153f33dd9e"],[18006820611,"d6b1480acc6899fd9c4a10a1c2464ed7d70e3cb971d590acc5c5affa0851e54c"],[18006786546,"d5e66a6f42e87f959721cf7166b3c48d29712499b60e6dbbf316fa85b7e190c7"],[18006212034,"138529fffeb0ef4528e66b94de95a6fdf9b97983ed5a05f36837701c77cafd54"],[18006182785,"b00da8a98a09bb86b26ffae228c1c88dd1b73702115d2af01e6f1c1615f1c9ac"]]
gate=json.load(open('research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/core512_tight_moment_degree_gate_pinned.json'))
N={r['id']:r for r in gate['rows']}
out=[]
for aid,digest in pins:
    data=subprocess.check_output(['gh','api','/repos/Frane12/DRNAS-GENESIS/actions/artifacts/%s/zip'%aid])
    assert hashlib.sha256(data).hexdigest()==digest
    import io
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        for n in z.namelist():
            if n.endswith('.json'):
                d=json.loads(z.read(n))
                if 'rows' in d:break
    for r in d['rows']:
        q=r['terms']['Qsp:0e+00'];k=r['terms']['QKsp:0e+00'];g=N[r['id']]
        out.append(dict(id=r['id'],field_sha=r['field_sha'],original_status=r['status'],qsp_fail=q['grid_fail'],qksp_fail=k['grid_fail'],qsp_alt=q['base']['alternate_fail']+q['refine']['alternate_fail'],qksp_alt=k['base']['alternate_fail']+k['refine']['alternate_fail'],Nq=g['nq'],Nk=g['nk'],Na=g['na'],old_qsp=[q['base']['leaf'][:2],q['refine']['leaf'][:2]],old_qksp=[k['base']['leaf'][:2],k['refine']['leaf'][:2]]))
assert len(out)==512 and len({r['id'] for r in out})==512
Q=[r for r in out if r['qsp_fail']];K=[r for r in out if r['qksp_fail']];both=[r for r in out if r['qsp_fail'] and r['qksp_fail']]
assert len(Q)==270 and len(K)==280
def stat(xs,key):
    a=sorted(r[key] for r in xs);return dict(n=len(a),minimum=a[0],median=a[len(a)//2],maximum=a[-1],cap256=sum(x<=256 for x in a),cap350=sum(x<=350 for x in a),cap512=sum(x<=512 for x in a))
# predeclared selection: both forms actual fails, smallest max sufficient N; tie lexical id.
nom=min(both,key=lambda r:(max(r['Nq'],r['Nk']),r['id']))
s=dict(Qsp=stat(Q,'Nq'),QKsp=stat(K,'Nk'),both=stat(both,'Nk'),nomination=nom,resource_cap=512,scope='Only estimate; actual grid certification pending; original FAIL preserved')
print('CORE512_EULER_JOIN '+json.dumps(s))
Path('core512_Euler_failure_join.json').write_text(json.dumps(dict(summary=s,rows=out),indent=2))
