"""Join immutable exact classifications only on original unresolved ownership. All eight dense exact shards completed; structural replay cross-check."""
import hashlib,subprocess,io,zipfile,json,collections,sys
from pathlib import Path
sys.set_int_max_str_digits(0)
PINS=[{"run":52195566227,"id":18011545096,"name":"core512-exact-sign-f1","digest":"sha256:ec2c0960f7afb7dfd260cd5931678cc175f85c38a6f32159cf879d063dc38edc","head":"6b4def444ec62b674bd4920bf417bc041a130a4f"},{"run":52195566227,"id":18010766083,"name":"core512-exact-sign-f6","digest":"sha256:cc098b1683d19450b8da26b35f83792af5cedd37afac37efe1e7d91d1a24f0cb","head":"6b4def444ec62b674bd4920bf417bc041a130a4f"},{"run":52195566227,"id":18009923596,"name":"core512-exact-sign-f2","digest":"sha256:ac9e60fa14fa1c54b94466217e5cbf16587924e047ff4c11abcc25c43cd80ffd","head":"6b4def444ec62b674bd4920bf417bc041a130a4f"},{"run":52195566227,"id":18009522785,"name":"core512-exact-sign-f3","digest":"sha256:7bac336971483e3df65dc3fd6127abd0505bb8e71879170469c7297be74692e3","head":"6b4def444ec62b674bd4920bf417bc041a130a4f"},{"run":52195566227,"id":18009443381,"name":"core512-exact-sign-f7","digest":"sha256:d65a638c0bd53a97877808121859a708cdbf3496c0aacd0b692211283bf46085","head":"6b4def444ec62b674bd4920bf417bc041a130a4f"},{"run":52195566227,"id":18009353678,"name":"core512-exact-sign-f5","digest":"sha256:6d184bdea2543354f015f06c8f6214ef2c745bf5434134d1a081d4ec503c4a5f","head":"6b4def444ec62b674bd4920bf417bc041a130a4f"},{"run":52195566227,"id":18009348406,"name":"core512-exact-sign-f4","digest":"sha256:ff8f10bb26db063b64e0eaff7cf06f57848a8cf5439d1ce501cf19b52f99c751","head":"6b4def444ec62b674bd4920bf417bc041a130a4f"},{"run":52196424227,"id":18009948860,"name":"core512-structural-sign-artifact-replay","digest":"sha256:6b328292d6cfac4b2f74dedf7ad17da2f3ca88ace890489f14e9a1c7b06abfe7","head":"00811b9ea473fe9ae4e91d100ce42415c437eaf8"},{"run":52195872329,"id":18009509849,"name":"core512-near-helical-exact-sign-refined","digest":"sha256:3c7e6caa53f5e181dc1afb26ccc62ed086d32e8070fafa71864341b0322d98c2","head":"a3e16a8ccd829411b56515bc23adb10a500a95e7"},{"run":52195566227,"id":18011006476,"name":"core512-exact-sign-f0","digest":"sha256:96ddf36d5832cc33b57e0870245a1dac14e38dbf53e29bd061746303b0380f99","head":"6b4def444ec62b674bd4920bf417bc041a130a4f"}]
def get(pin):
    b=subprocess.check_output(['gh','api','/repos/Frane12/DRNAS-GENESIS/actions/artifacts/%s/zip'%pin['id']])
    assert 'sha256:'+hashlib.sha256(b).hexdigest()==pin['digest']
    with zipfile.ZipFile(io.BytesIO(b)) as z:return json.loads(z.read(next(n for n in z.namelist() if n.endswith('.json'))))
def flat(data):
    out={}
    for row in data['rows']:
        for x in row['original_unresolved']:
            k=(row['field_sha'],row['nu'],x['coordinate'])
            assert k not in out
            out[k]={**x,'field_sha':row['field_sha'],'nu':row['nu'],'id':row['id']}
    return out
fallback=next(x for x in PINS if 'artifact-replay' in x['name'])
out=flat(get(fallback));assert len(out)==12574
for v in out.values():v['proof_artifact']=fallback['id']
for pin in [x for x in PINS if x!=fallback]:
    d=flat(get(pin))
    for k,v in d.items():
        assert k in out
        old=out[k]['classification'];new=v['classification']
        if old=='UNRESOLVED' or new!='UNRESOLVED':
            assert old=='UNRESOLVED' or old==new,(k,old,new)
            out[k]={**v,'proof_artifact':pin['id']}
co=collections.Counter();fam=collections.defaultdict(collections.Counter);nu=collections.defaultdict(collections.Counter);coords=collections.defaultdict(collections.Counter)
for v in out.values():
    s=v['classification'];co[s]+=1;fam[v['id'].rsplit('_',1)[0]][s]+=1;nu[v['nu']][s]+=1;coords[v['coordinate']][s]+=1
assert sum(co.values())==12574
summary=dict(scope='rigorous exact-only (no conditional arithmetic needed), original unresolved displayed coordinates; all8 dense exact shards plus structural replay; near refined exact moments',counts=dict(co),per_family={k:dict(v) for k,v in fam.items()},per_nu={k:dict(v) for k,v in nu.items()},per_coordinate={k:dict(v) for k,v in coords.items()},pins=PINS)
print('COMPLETE_EXACT_ORIGINAL_SIGN_OWNERSHIP',json.dumps(summary))
Path('summary.json').write_text(json.dumps(summary,indent=2))
Path('classification.json').write_text(json.dumps(dict(summary=summary,rows=list(out.values())),indent=2))
