"""Independent structural checks of MODAL60/62 archives, not PDE/phase or scalar inequalities."""
import argparse, json, zipfile, hashlib
from fractions import Fraction as F
from pathlib import Path
FILES={'modal60-reference-and-candidate.zip':'c5e2b3dcccfb6431c7b4634c2c9c5856128841299601230718bb6c8e005af856','modal62-rational-replay.zip':'3ac1abdd62c1edc9e89bfab2c8e4db26c27dca6e5f97ec1e614f14d100e894ea'}
sha=lambda x:hashlib.sha256(x).hexdigest()
def audit(root):
    for n,h in FILES.items():
        p=root/n
        with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==h
        with zipfile.ZipFile(p) as z:assert z.testzip() is None
    with zipfile.ZipFile(root/'modal60-reference-and-candidate.zip') as z:
        def get(n):
            names=[x for x in z.namelist() if Path(x).name==n];assert len(names)==1
            return z.read(names[0])
        raw=get('candidate60.json');rank=get('rank60.json')
        assert sha(raw)=='83be5232f92779f561425510fe8ad27ac03cdd5df442212f99bda8c30f85b872'
        assert sha(rank)=='f7f0b79961392992bfb4169465bb0d624542425a03943c338384c4b146e1af26'
        j=json.loads(raw);r=json.loads(rank)
        support=set(map(tuple,j['support']));assert len(j['support'])==len(support)==6144
        assert all(tuple(-i for i in v) in support for v in support)
        assert len(j['rows'])==70 and len(j['trace'])==1109 and F(j['through'])==F(len(j['trace']),16)
        assert len(r['removed_pairs'])==len(r['added_pairs'])==96
        assert all(a['end']==b['start'] for a,b in zip(j['rows'],j['rows'][1:]))
        assert [x['j'] for x in j['rows']]==list(range(1,71))
        trace=j['trace'];assert all(x['index']==i%16+1 and x['cell']==i//16+1 for i,x in enumerate(trace))
        neg=next((i for i,t in enumerate(trace) if F(t['hi'])>=0),len(trace));assert F(neg,16)==F(j['negative'])
    with zipfile.ZipFile(root/'modal62-rational-replay.zip') as z:
        names=[x for x in z.namelist() if x.endswith('replay62.json')];assert len(names)==1
        replay=json.loads(z.read(names[0]));assert replay['candidate_sha256']==sha(raw) and replay['rank_sha256']==sha(rank)
        assert replay['original_checks']==3*len(trace) and not replay['original_failures']
        checks=0
        for i,r in enumerate(replay['runs']):
            p=r['parts'];a,b=map(F,(trace[63*16-1]['a'],trace[63*16-1]['b']));events=r['events']
            assert F(r['through'])==63+F(len(events),p);checks+=1
            for k,t in enumerate(events):
                assert (t['cell'],t['k'])==(64+k//p,k%p+1)
                assert F(t['A'])==max(a,F(t['a']))
                assert F(t['B'])==max(b,F(t['b']))<F(t['R'])
                assert min(F(t['a']),F(t['b']),F(t['A']),F(t['B']))>=0
                a,b=F(t['a']),F(t['b']);checks+=4
            assert [a,b]==[F(r['terminal_a']),F(r['terminal_b'])]
            neg=next((k for k,t in enumerate(events) if F(t['hi'])>=0),len(events))
            assert F(r['signed'])==63+F(neg,p);checks+=2
            if i%2:
                assert {k:v for k,v in r.items() if k!='absorb'}=={k:v for k,v in replay['runs'][i-1].items() if k!='absorb'};checks+=1
    return {'input_hashes':FILES,'candidate_sha256':sha(raw),'rank_sha256':sha(rank),'crc':'PASS','original_trace_steps':len(trace),'ci_scalar_checks':3327,'local_structural_checks':checks,'local_events':sum(len(r['events']) for r in replay['runs']),'paired_identical':True,'runs':[{k:v for k,v in r.items() if k not in ('events','cells')} for r in replay['runs']]}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    r=audit(a.root);a.out.write_text(json.dumps(r,indent=2)+'\n');print(r['local_structural_checks'],r['local_events'],r['paired_identical'])
