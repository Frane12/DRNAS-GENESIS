#!/usr/bin/env python3
"""Read only archived artifact ZIPs; never rerun numerical reconstructions."""
import sys,json,hashlib,zipfile
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
root=Path(__file__).parent
manifest=json.loads((root/'core512_full12_feasible56_manifest.json').read_text())
pins=json.loads((root/'core512_full12_feasible56_artifacts.json').read_text())
selected=sorted((r for r in manifest['rows'] if r['plan']=='FEASIBLE_EXISTING_AUDITED_WIDTH'),key=lambda r:r['id'])
assert len(selected)==56 and len(manifest['rows'])==446 and len({x['id'] for x in manifest['rows']})==446
assert all(x['original_status']=='FAIL_NUMERIC' for x in manifest['rows'])
assert sum(x['plan']=='ABSTAIN_RESOURCE' for x in manifest['rows'])==390
assert len(pins)==8
tol=F(1,10**10); allowance=F(1,320000000000)
keys={kind+':'+str(nu) for kind in ('Qsp','QKsp') for nu in [F(1,100),F(1,10000),F(1,1000000),F(1,100000000),F(0)]}
def digest(b):return hashlib.sha256(b).hexdigest()
def interval(p):
    c=F(p['c']);ar=F(p['arithmetic']);an=F(p['analytic']);lo=F(p['lo']);hi=F(p['hi'])
    assert ar>=0 and an>=0 and lo==c-ar-an and hi==c+ar+an
    return lo,hi,c,ar,an
def overlap(p,q):
    lo=max(p[0],q[0]);hi=min(p[1],q[1]);assert lo<=hi
    return lo,hi
def discrepancy(p,q):return abs(p[2]-q[2])+p[3]+p[4]+q[3]+q[4]
def classify(x):
    return 'positive' if x[0]>0 else 'negative' if x[1]<0 else 'exact_zero' if x[0]==x[1]==0 else 'unresolved'
def absm(x):return F(0) if x[0]<=0<=x[1] else min(abs(x[0]),abs(x[1]))
def absM(x):return max(abs(x[0]),abs(x[1]))
def mutants(xx):
    mixed=stealth=0;counts={str(r):0 for r in (10**6,10**9,10**12)}
    for mask in range(1,1<<11):
        if mask.bit_count()<2:continue
        z=[x for i,x in enumerate(xx) if (mask>>i)&1]
        if not(any(x[0]>0 for x in z) and any(x[1]<0 for x in z)):continue
        mixed+=1;s=(sum(x[0] for x in z),sum(x[1] for x in z));den=absM(s);num=sum(absm(x) for x in z)
        if den:
            for r in counts:counts[r]+=num>=int(r)*den
        elif num:
            for r in counts:counts[r]+=1
        if 2*den<=tol:stealth+=1
    return dict(mixed_masks=mixed,scalar_stealth_certified=stealth,strict_sign_caught=stealth,ratio_counts=counts)
all_rows=[];total_sign=Counter();total_raw7=Counter();total_mut=Counter();alt_fail=[];max_raw=F(0);max_alt=F(0)
for i,pin in enumerate(pins):
    expected=selected[7*i:7*i+7];assert pin['name'].endswith('-'+str(i))
    b=Path(sys.argv[1],str(pin['id'])+'.zip').read_bytes();assert len(b)==pin['bytes'] and digest(b)==pin['sha256']
    with zipfile.ZipFile(Path(sys.argv[1],str(pin['id'])+'.zip')) as z:
        assert set(z.namelist())=={'summary.json'}|{x['id']+ext for x in expected for ext in ('.json','.log')}
        sh=json.loads(z.read('summary.json'));assert [x['id'] for x in sh]==[x['id'] for x in expected]
        for frozen,s in zip(expected,sh):
            name=frozen['id'];assert s['field_sha']==frozen['field_sha'] and s['original_status']==frozen['original_status'] and s['N']==frozen['isotropic_N_all']
            assert s['status']=='PASS_CONDITIONAL_IEEE_FULL12_RAW' and s['error'] is None
            raw=z.read(name+'.json');log=z.read(name+'.log')
            assert digest(raw)==s['result_sha256'] and digest(log)==s['log_sha256']
            d=json.loads(raw);assert d['status']==s['status'] and d['id']==name and d['field_sha']==s['field_sha'] and d['N']==s['N']
            assert len(d['leaf_names'])==11 and len(set(d['leaf_names']))==11 and len(d['rows'])==2
            assert [r['shift'] for r in d['rows']]==[['0','0','0'],['1/3','1/5','1/7']]
            assert all(v['N']==d['N'] and set(v['values'])==keys for v in d['rows'])
            assert set(d['summary'])==keys
            assert log.count(b'CORE512_FULL12_SHIFT_COMPLETE')==2 and log.count(('CORE512_FULL12_ALL_TEN_LEDGER_GATES_PASS '+name).encode())==1 and log.count(b'CORE512_FULL12_MUTATION_SUMMARY')==1
            sign=Counter();raw7sign=Counter();muts=Counter();ledger_rows=[]
            for key in sorted(keys):
                v0,v1=[r['values'][key] for r in d['rows']]
                x0,x1=[[interval(y) for y in v['leaves']] for v in (v0,v1)]
                assert len(x0)==len(x1)==11 and all(x[4]<=allowance for x in x0+x1)
                xx=[overlap(p,q) for p,q in zip(x0,x1)]
                a0,a1=interval(v0['V3_alt']),interval(v1['V3_alt'])
                assert a0[4]<=allowance and a1[4]<=allowance
                alt=overlap(a0,a1);assert max(xx[8][0],alt[0])<=min(xx[8][1],alt[1])
                aerr=discrepancy(a0,a1);max_alt=max(max_alt,aerr)
                if aerr>=tol:alt_fail.append([name,key])
                r0,r1=[[interval(y) for y in v['raw7']] for v in (v0,v1)]
                assert len(r0)==len(r1)==7
                rr=[overlap(p,q) for p,q in zip(r0,r1)]
                for p,q in list(zip(x0,x1))+list(zip(r0,r1)):
                    dd=discrepancy(p,q);assert dd<tol;max_raw=max(max_raw,dd)
                cls=[classify(x) for x in xx]+[classify(alt)]
                rawcls=[classify(x) for x in rr]
                sign.update(cls);raw7sign.update(rawcls)
                expected_summary=d['summary'][key];assert expected_summary['signs']==[1 if x[0]>0 else -1 if x[1]<0 else 0 for x in xx]
                m=mutants(xx)
                for k,v in m.items():assert v==expected_summary[k]
                muts.update({k:v for k,v in m.items() if k!='ratio_counts'});muts.update({'ratio_ge_'+k:v for k,v in m['ratio_counts'].items()})
                ledger_rows.append(dict(key=key,signs=cls,raw7_signs=rawcls,V3_alt_strict=aerr<tol,mutations=m))
            total_sign.update(sign);total_raw7.update(raw7sign);total_mut.update(muts)
            all_rows.append(dict(id=name,field_sha=s['field_sha'],original_status=s['original_status'],N=s['N'],status=s['status'],zipid=pin['id'],result_sha256=s['result_sha256'],log_sha256=s['log_sha256'],signs=dict(sign),raw7_signs=dict(raw7sign),mutations=dict(muts),ledgers=ledger_rows))
assert len(all_rows)==56 and len({x['id'] for x in all_rows})==56
out=dict(run_id=52261069468,original_fail=447,prior_gram21_excluded=1,remaining446=446,resource_abstain=390,actual_fields=56,ledger_pairs=560,shift_realizations=1120,leaf_shift_intersections=6720,raw7_shift_intersections=3920,zip_hashes_verified=8,individual_result_log_hashes_verified=112,raw_signs=dict(total_sign),raw7_signs=dict(total_raw7),mutations=dict(total_mut),V3_alt_independent_strict_fail=alt_fail,max_raw_discrepancy=float(max_raw),max_alt_discrepancy=float(max_alt),fields=all_rows)
assert sum(total_sign.values())==6720 and sum(total_raw7.values())==3920
Path(sys.argv[2]).write_text(json.dumps(out,indent=2))
print('CORE512_FULL12_REDUCER '+json.dumps({k:v for k,v in out.items() if k!='fields'}),flush=True)
for x in all_rows:
    print('CORE512_FULL12_REDUCER_FIELD '+json.dumps({k:v for k,v in x.items() if k!='ledgers'}),flush=True)
