import json,zipfile,hashlib,subprocess,io,sys
from fractions import Fraction as F
from pathlib import Path
sys.set_int_max_str_digits(0)
src=Path(__file__).parent
pins=[{"id":18037215218,"digest":"294d7bff737f6ec99560d6aa6882b46f166db35d5679cc3ae9d3da73b637fcbd","name":"CORE512-full12-feasible56-shard-7"},{"id":18037071198,"digest":"82f66834d9589439ea7818fc71583c8a4f54afc8e784d84839e416bc1f4cd252","name":"CORE512-full12-feasible56-shard-0"},{"id":18037015946,"digest":"b1b80cd2833d245a234ccfd65322967a1bd02b5ad78363343981c342feb96217","name":"CORE512-full12-feasible56-shard-1"},{"id":18036571147,"digest":"3eae2b577c87a54515147960673a58eed0e6e97a46294f9b0aae154a85534359","name":"CORE512-full12-feasible56-shard-2"},{"id":18036371687,"digest":"e31f2898a79dd656f659b40e1783125ea0cca1db1d6018ed429bd596bb5110fb","name":"CORE512-full12-feasible56-shard-5"},{"id":18036093118,"digest":"c8db6b6ad68098429d6b1c63dbef2e906e85ed27525200b928604b84c234c333","name":"CORE512-full12-feasible56-shard-3"},{"id":18035782368,"digest":"cfa36f5394b3efc1c93743a382cac38444064780fcb03463b040b0b91340637a","name":"CORE512-full12-feasible56-shard-6"},{"id":18035264133,"digest":"0d38f411be10535506395f086bc644c7ed92c61850edab6e35062d526b7a58ba","name":"CORE512-full12-feasible56-shard-4"}]
def get(a,d):
    b=subprocess.check_output(['gh','api','/repos/Frane12/DRNAS-GENESIS/actions/artifacts/%s/zip'%a])
    assert hashlib.sha256(b).hexdigest()==d
    return zipfile.ZipFile(io.BytesIO(b))
old=get(18006548977,'7d106160f6f1c826e7bda4a1faa948ec3986b5252f795289be62a1ecd59084bc')
allold=json.loads(old.read(next(n for n in old.namelist() if n.endswith('.json'))))['rows']
orig={r['id']:r for r in allold};assert len(orig)==len(allold)==512
oldQ={i for i,r in orig.items() if r['qsp_fail']};oldK={i for i,r in orig.items() if r['qksp_fail']}
assert len(oldQ)==270 and len(oldK)==280 and oldQ<=oldK
euler=json.loads((src/'core512_Euler_feasible_batch_pinned.json').read_text())
prior={r['id'] for r in euler['rows'] if r['status']=='PASS_CONDITIONAL_IEEE_EULER'}|{'low_U_42'}
assert len(prior)==26 and prior<=oldK
covz=get(18034949696,'9d1827e81e5b114c9d19ba3c48fd2c18401aec0581811b8ed4f354032d495270')
cov=json.loads(covz.read(next(n for n in covz.namelist() if n.endswith('.json'))))
assert len(cov['rows'])==446
rows={r['id']:r for r in cov['rows']}
feasible={i for i,r in rows.items() if r['full12_new']=='PENDING_FEASIBLE_NOT_RUN'}
assert len(feasible)==56
verified={}
T=F(1,10**10)
def readiv(p):
    c=F(p['c']);ar=F(p['arithmetic']);an=F(p['analytic']);lo=F(p['lo']);hi=F(p['hi'])
    assert ar>=0 and an>=0 and lo==c-ar-an and hi==c+ar+an
    return c,ar,an,lo,hi
def overlap(a,b):return max(a[3],b[3])<=min(a[4],b[4])
for pin in pins:
    z=get(pin['id'],pin['digest']);count=0
    for n in z.namelist():
        if not n.endswith('.json'):continue
        d=json.loads(z.read(n))
        if not isinstance(d,dict) or 'leaf_names' not in d or 'id' not in d:continue
        i=d['id'];assert i in feasible and i not in verified
        r=rows[i];assert d['field_sha']==r['field_sha']==orig[i]['field_sha']
        assert r['original_status']==orig[i]['original_status']=='FAIL_NUMERIC'
        assert d['status']=='PASS_CONDITIONAL_IEEE_FULL12_RAW' and d['N']==r['iso']['all'] and d['N']**3<=256**3
        assert len(d['leaf_names'])==11 and len(d['rows'])==2
        a,b=d['rows'];assert a['shift']==['0','0','0'] and b['shift']==['1/3','1/5','1/7']
        assert set(a['values'])==set(b['values'])==set(d['summary'])
        assert len(a['values'])==10
        for key in a['values']:
            va,vb=a['values'][key],b['values'][key]
            for typ,l in [('leaves',11),('raw7',7)]:
                assert len(va[typ])==len(vb[typ])==l
                for pa,pb in zip(va[typ],vb[typ]):
                    x,y=readiv(pa),readiv(pb)
                    assert overlap(x,y)
                    assert abs(x[0]-y[0])+x[1]+x[2]+y[1]+y[2]<T
                    if typ=='leaves':assert x[2]<=T/32 and y[2]<=T/32
            x,y=readiv(va['V3_alt']),readiv(vb['V3_alt'])
            allv=[x,y,readiv(va['leaves'][8]),readiv(vb['leaves'][8])]
            assert max(v[3] for v in allv)<=min(v[4] for v in allv)
        verified[i]={'id':i,'field_sha':d['field_sha'],'N':d['N'],'artifact':pin['id'],'path':n}
        count+=1
    assert count==7, (pin,count)
assert set(verified)==feasible
new=set(verified);remaining=set(rows)-new
assert len(remaining)==390
ever=prior|new
counts=dict(original_full12_FAIL=447,prior_full12=1,new_full12=56,remaining_full12=390,original_Euler_Qsp=len(oldQ),original_Euler_QKsp=len(oldK),prior_Euler_actual=len(prior),new_full12_Euler_original_overlap=len(new&oldK),prior_Euler_overlap_new=len(prior&new),new_unique_Euler_actual=len((new&oldK)-prior),unresolved_Euler_Qsp=len(oldQ-ever),unresolved_Euler_QKsp=len(oldK-ever),unresolved_Euler_union=len((oldQ|oldK)-ever))
for i,r in rows.items():
    r['full12_actual']='PASS_CONDITIONAL_IEEE_FULL12_RAW' if i in new else 'ABSTAIN_RESOURCE_ORIGINAL_FAIL_RETAINED'
    r['Euler_actual_original_failure_rechecked']=i in ever and i in oldK
    if i in new:r['actual_artifact']=verified[i]
print('INDEPENDENT_FULL12_JOIN '+json.dumps(counts,sort_keys=True))
Path('core512_remaining446_final_actual_join.json').write_text(json.dumps(dict(counts=counts,scope='Original FAIL immutable; new raw quadrature certificate conditional IEEE; not centered W nor regularity.',rows=cov['rows']),separators=(',',':'),sort_keys=True))
