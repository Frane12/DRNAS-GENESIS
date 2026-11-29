"""Check the cross-term factor of two under both transfer directions."""
import json,subprocess,tempfile,sys
from pathlib import Path
from fractions import Fraction
from invariant_domain import candidate
from invariant_adaptive import transfer_candidate
from nhc_verify import check
from nhc import digest
p=Path(__file__).resolve().parent
t=json.loads((p/'example_invariant_offdiag_operator.json').read_text());d=json.loads((p/'example_invariant_offdiag_ode.json').read_text());expected={(2,0,0):Fraction(1),(1,1,0):Fraction(2),(0,2,0):Fraction(1)}
rows=[]
def rec(name,ok):rows.append({'name':name,'ok':bool(ok)})
raw,m=transfer_candidate(t,d,t['candidate']);rec('correct_cross_coefficient',candidate(raw,d)==expected)
a,m=transfer_candidate(d,t,raw);rec('roundtrip',candidate(a,t)==candidate(t['candidate'],t))
cert={'task_sha256':digest(d),'status':'INVARIANT_CERTIFIED','candidate':raw};rec('exact',check('invariant',d,cert)['accepted'] is True)
wrong=[['1',[2,0,0]],['1',[1,1,0]],['1',[0,2,0]]];rec('missing_factor_rejected',check('invariant',d,dict(cert,candidate=wrong))['accepted'] is False)
with tempfile.TemporaryDirectory() as tmp:
    db=str(Path(tmp)/'memory.db')
    def run(name):
        proc=subprocess.run([sys.executable,str(p/'run_all.py'),'invariant',str(p/f'example_invariant_{name}.json'),'--memory',db,'--seconds','12'],capture_output=True,text=True,timeout=17)
        return json.loads(proc.stdout)
    s=run('offdiag_operator');r=run('offdiag_ode');rec('source',s['status']=='PASS');rec('transfer',r['status']=='PASS' and r.get('invariant_research',{}).get('source')=='VERIFIED_TRANSFER' and candidate(r['verified_claims'][0]['certificate']['candidate'],d)==expected)
result={'passed':sum(r['ok'] for r in rows),'total':len(rows),'rows':rows,'source':s,'target':r};(p/'invariant_offdiag_results.json').write_text(json.dumps(result,indent=2));print(json.dumps({'passed':result['passed'],'total':result['total']}));raise SystemExit(0 if result['passed']==result['total'] else 1)
