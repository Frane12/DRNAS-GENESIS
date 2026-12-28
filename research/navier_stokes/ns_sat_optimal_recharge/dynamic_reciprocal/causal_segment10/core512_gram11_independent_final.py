import json,zipfile,hashlib,subprocess,io,sys
from fractions import Fraction as F
from pathlib import Path
sys.set_int_max_str_digits(0)
src=Path(__file__).parent
b=subprocess.check_output(['gh','api','/repos/Frane12/DRNAS-GENESIS/actions/artifacts/18038326135/zip'])
assert hashlib.sha256(b).hexdigest()=='eb10e57ac4f5a511cd557eae4f7c91d8f11704af7a0867faccd0be06d296741e'
hashes={"analytic_replay":"3ccf426778e82181d8f1d0583b8c01094deae9747dab3e2c5809de64f535ba92","result":"3bf403acd58c392a90294bf1ce0bfc9aacb9b61781f03ee9bd27ea2131dd0e10","log":"dceb6565d2a82a78e3c76df0530df0f4435a93de4240cbe68310beeced9a3384"}
files={}
with zipfile.ZipFile(io.BytesIO(b)) as z:
    for n in z.namelist():
        if n.endswith('/'):continue
        d=z.read(n);h=hashlib.sha256(d).hexdigest()
        for key,v in hashes.items():
            if h==v:assert key not in files;files[key]=d
assert set(files)==set(hashes)
d=json.loads(files['result']);g=json.loads(files['analytic_replay'])
assert {k:v for k,v in g.items() if k!='bounds'}=={"id":"near_laplacian_gram_11","field_sha":"eaa51d536b5572b91c81d9146e6bb07d9fa4c88d2fbadae10d877596ad67f3b2","old_sufficient_N":257,"new_sufficient_N":245,"volume":14706125,"resource_cap":16777216,"tolerance":"1/320000000000","status":"ANALYTIC_FEASIBLE","rho_degree":2,"support":{"B":2,"ab":4,"mdb":3,"wsb":3,"hvb":2,"h2":6,"hr":5,"rho2":4,"fs":5,"H2":4,"HC":6,"R4":8,"DL":4,"DR":6,"GD":4,"D2":4},"rho_lower":"0","rho_upper":"93138184787471888996635814609311958418336144671335716088411045252391152123851459475271484247/27837607181021158829740828194287753353849563961535412705888829440000000000000000000000000000","S_lower":"507465737591/1099511627776","q_upper":"1596913/2097152","density_range":{"sample_N":32,"sampled_lower":"557718361867861542913738668963316825246535897/1098878309078765815569720771579407144786524635136","sampled_upper":"904856243141152081332089530677020217138135364443/274719577269691453892430192894851786196631158784","radius_error":"85188494129341269733479213030758678844433737380287686860787433670067771991262322074793191/1637506304765950519396519305546338432579386115384436041522872320000000000000000000000000000","old_lower":"0","old_upper":"2214505722176675575973283/604462909807314587353088"},"max_bound":2.904060212119967e-12}
assert d['status']=='PASS_CONDITIONAL_IEEE_FULL12_RAW' and d['id']==g['id']=='near_laplacian_gram_11' and d['field_sha']==g['field_sha']=='eaa51d536b5572b91c81d9146e6bb07d9fa4c88d2fbadae10d877596ad67f3b2'
cov=json.loads((src/'core512_remaining446_coverage.json').read_text())
r=next(x for x in cov['rows'] if x['id']==d['id'])
assert r['field_sha']==d['field_sha'] and r['original_status']=='FAIL_NUMERIC' and r['full12_new']=='ABSTAIN_RESOURCE' and r['Euler_partial']=='PASS_CONDITIONAL_IEEE_EULER'
assert g['old_sufficient_N']==257 and d['N']==g['new_sufficient_N']==245 and 245**3==14706125<=256**3
assert len(d['leaf_names'])==11 and len(d['rows'])==2
a,b=d['rows'];assert a['shift']==['0','0','0'] and b['shift']==['1/3','1/5','1/7']
assert set(a['values'])==set(b['values'])==set(d['summary'])==set(g['bounds'])
assert len(a['values'])==10
T=F(1,10**10)
def readiv(p):
    c=F(p['c']);ar=F(p['arithmetic']);an=F(p['analytic']);lo=F(p['lo']);hi=F(p['hi'])
    assert ar>=0 and an>=0 and lo==c-ar-an and hi==c+ar+an
    return c,ar,an,lo,hi
def inter(a,b):
    lo=max(a[3],b[3]);hi=min(a[4],b[4]);assert lo<=hi;return lo,hi
def sign(x):
    return 'positive' if x[0]>0 else 'negative' if x[1]<0 else 'exact_zero' if x==(F(0),F(0)) else 'unresolved'
def strict(a,b):assert abs(a[0]-b[0])+a[1]+a[2]+b[1]+b[2]<T
stats={x:0 for x in ['positive','negative','exact_zero','unresolved']};stats11=stats.copy();details={}
for key in a['values']:
    va,vb=a['values'][key],b['values'][key]
    xx=[]
    for typ,l in [('leaves',11),('raw7',7)]:
        assert len(va[typ])==len(vb[typ])==l
        vals=[]
        for i,(pa,pb) in enumerate(zip(va[typ],vb[typ])):
            x,y=readiv(pa),readiv(pb);strict(x,y);q=inter(x,y);vals.append(q)
            if typ=='leaves':
                assert x[2]==y[2]==F(g['bounds'][key][i])<=T/32
        if typ=='leaves':xx=vals
        else:
            assert vals[:6]==xx[:6]
            # aggregate seventh spatial coordinate is the sum of five viscous leaves.
            for vv in (va,vb):
                v=[readiv(p) for p in vv['leaves'][6:]];agg=readiv(vv['raw7'][6])
                assert agg==tuple(sum(y[j] for y in v) for j in range(5))
            aggregate=vals[6]
    x,y=readiv(va['V3_alt']),readiv(vb['V3_alt']);strict(x,y)
    z=[x,y,readiv(va['leaves'][8]),readiv(vb['leaves'][8])]
    assert max(v[3] for v in z)<=min(v[4] for v in z)
    signs=[sign(x) for x in xx]
    encoded=[1 if x=='positive' else -1 if x=='negative' else 0 for x in signs]
    assert encoded==d['summary'][key]['signs']
    if key.endswith(':0'):assert all(v=='exact_zero' for v in signs[2:]) and sign(aggregate)=='exact_zero'
    for s in signs:stats11[s]+=1;stats[s]+=1
    stats[sign(aggregate)]+=1
    details[key]={'raw11_signs':signs,'spatial7_aggregate_sign':sign(aggregate)}
assert sum(stats.values())==120 and sum(stats11.values())==110
print('GRAM11_INDEPENDENT_FINAL '+json.dumps(dict(raw11=stats11,raw12_display=stats,remaining_full12=389,prior_Euler_unchanged=254),sort_keys=True))
Path('gram11_independent_final.json').write_text(json.dumps(dict(id=d['id'],field_sha=d['field_sha'],raw11=stats11,raw12_display=stats,details=details,remaining_full12=389,Euler_Qsp_unresolved=249,Euler_QKsp_unresolved=254,scope='Actual raw certificate conditional IEEE; aggregate spatial7 is dependent, never counted twice; original FAIL retained.'),indent=2))
