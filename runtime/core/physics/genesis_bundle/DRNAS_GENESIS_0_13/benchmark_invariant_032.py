"""Deterministic developmental checks, not independent blind validation."""
import copy,json,random,subprocess,sys,tempfile,sqlite3
from pathlib import Path
from nhc import digest,assess,canonical
from nhc_verify import check
from invariant_engine import search
from invariant_nemesis import attack
ROOT=Path(__file__).resolve().parent
rng=random.Random(32017);rows=[];examples={}
def rec(group,name,ok,**details):
    rows.append({'group':group,'name':name,'ok':bool(ok),**details})
    if not ok:print('FAIL',group,name,flush=True)
def accepted(t,c):return check('invariant',t,c).get('accepted') is True
def osc(k):return {'kind':'ode','n':2,'degree':2,'field':[[['1',[0,1]]],[[str(-k),[1,0]]]]}
def quartic(k):return {'kind':'ode','n':2,'degree':4,'field':[[['1',[0,1]]],[[str(-k),[3,0]]]]}
def operator(a,b):return {'kind':'operator','n':2,'generator':[[a,b],[b,-a]]}
def rotations(a,b):return {'kind':'operator','n':4,'generator':[[0,a,0,0],[-a,0,0,0],[0,0,0,b],[0,0,-b,0]]}
for i in range(24):
    k=rng.randrange(2,500);a=rng.randrange(1,40);b=rng.randrange(41,100)
    for name,t,method in [('oscillator',osc(k),'diagonal'),('quartic',quartic(k),'full'),('hermitian',operator(a,b),'generator'),('skew',rotations(a,b),'diagonal')]:
        key=f'{name}-{i}';c=search(t,method);rec('discovery',key,c is not None and accepted(t,c),task=t,certificate=c)
        if not c:continue
        z=copy.deepcopy(c)
        if t['kind']=='ode':
            from fractions import Fraction
            z['candidate'][0][0]=str(Fraction(z['candidate'][0][0])+1)
        else:z['candidate'][0][1]='999'
        rec('forgery',key+'/value',not accepted(t,z))
        rec('forgery',key+'/hash',not accepted(t,dict(c,task_sha256='0'*64)))
        rec('forgery',key+'/narrative',not accepted(t,dict(c,assertion='proof of all physics')))
        z=copy.deepcopy(c);z['candidate'][0][0]={'value':'1','claim':'false'};rec('forgery',key+'/nested',not accepted(t,z))
        z=copy.deepcopy(c);z['candidate'][0][0]=True;rec('forgery',key+'/bool',not accepted(t,z))
        other=copy.deepcopy(t);other['candidate']=([['1',[1,0]]] if t['kind']=='ode' else [[str(int(i==j and i==0)) for j in range(t['n'])] for i in range(t['n'])]);rec('forgery',key+'/different_requested',not accepted(other,dict(c,task_sha256=digest(other))))
    for name,t in [('ode',dict(osc(k),candidate=[['1',[2,0]]])),('operator',dict(operator(a,b),candidate=[[1,0],[0,0]]))]:
        key=f'{name}-{i}';c,n=attack(t,t['candidate']);rec('nemesis',key,c is not None and accepted(t,c),task=t,certificate=c,tested=n)
        if c:
            z=copy.deepcopy(c);z['witness']['value']='0';rec('forgery',key+'/zero_witness',not accepted(t,z))
            z=copy.deepcopy(c);z['witness']['value']='99999999';rec('forgery',key+'/wrong_witness',not accepted(t,z))
            z=copy.deepcopy(c);z['witness']['story']='unverified';rec('forgery',key+'/nested_witness',not accepted(t,z))
            z={k:v for k,v in c.items() if k!='witness'};z['status']='INVARIANT_CERTIFIED';rec('forgery',key+'/false_claim',not accepted(t,z))
Path(ROOT/'invariant_032_math_checkpoint.json').write_text(json.dumps({'passed':sum(r['ok'] for r in rows),'total':len(rows),'rows':rows},indent=2))
print('MATH CHECKPOINT',sum(r['ok'] for r in rows),len(rows),flush=True)
if '--math-only' in sys.argv:raise SystemExit(0 if all(r['ok'] for r in rows) else 1)
with tempfile.TemporaryDirectory() as d:
    d=Path(d)
    def cli(t,mem=None,extra=(),budget=12):
        p=d/'task.json';p.write_bytes(canonical(t));args=[sys.executable,str(ROOT/'run_all.py'),'invariant',str(p),'--seconds',str(budget)]
        if mem:args+=['--memory',str(mem)]
        proc=subprocess.run(args+list(extra),capture_output=True,text=True,timeout=budget+5)
        return json.loads(proc.stdout)
    def claim(r,c):return r.get('status')=='PASS' and len(r.get('verified_claims',[]))==1 and r['verified_claims'][0]['claim']==c
    def source(r,s):return r.get('invariant_research',{}).get('source')==s
    for name in ['oscillator','nonlinear','dissipative','false']:
        t=json.loads((ROOT/f'example_invariant_{name}.json').read_text());r=cli(t);examples[name]=r
        rec('cli',name,(r['status']=='UNKNOWN' and not r['verified_claims']) if name=='dissipative' else claim(r,'INVARIANT_REFUTED' if name=='false' else 'INVARIANT_CERTIFIED'))
    mem=d/'bridge.db';ts={name:json.loads((ROOT/f'example_invariant_{name}.json').read_text()) for name in ('bridge_ode','bridge_operator','bridge_reverse')}
    for name,t in ts.items():
        r=cli(t,mem);examples[name]=r;rec('transfer',name,claim(r,'INVARIANT_CERTIFIED') and source(r,'FRESH_PORTFOLIO' if name=='bridge_ode' else 'VERIFIED_TRANSFER'))
    r=cli(ts['bridge_reverse'],mem,('--memory-only',));rec('memory','exact replay',claim(r,'INVARIANT_CERTIFIED'))
    bad=copy.deepcopy(ts['bridge_operator']);bad['generator'][0][2]=1;bad['generator'][2][0]=-1
    r=cli(bad,mem);examples['changed_generator']=r;rec('transfer','changed generator rejected',not source(r,'VERIFIED_TRANSFER') and any(x.get('state')=='COUNTEREXAMPLE_FOUND' for x in r.get('invariant_research',{}).get('trace',[])))
    with sqlite3.connect(mem) as db:
        for h,payload in db.execute("SELECT task_hash,payload FROM proofs WHERE engine='invariant'").fetchall():
            obj=json.loads(payload);obj['certificates'][0]['candidate'][0][0]={'claim':'forged'};db.execute('UPDATE proofs SET payload=? WHERE task_hash=? AND engine=?',(canonical(obj),h,'invariant'))
    r=cli(ts['bridge_reverse'],mem,('--memory-only',));rec('memory','tampered replay',r['status']=='UNKNOWN' and not r['verified_claims'])
    fresh=copy.deepcopy(ts['bridge_ode']);fresh['field'][0][0][0]='-11';fresh['field'][1][0][0]='11';r=cli(fresh,mem);rec('memory','tampered source not reused',not source(r,'VERIFIED_TRANSFER'))
    policy=d/'policy.db';train=cli(quartic(2),policy);rec('policy','train',claim(train,'INVARIANT_CERTIFIED'))
    counts=[]
    for k in (3,5,7,11,13,17):
        with sqlite3.connect(policy) as db:db.execute('DELETE FROM invariant_sources')
        cold=cli(quartic(k));warm=cli(quartic(k),policy)
        def attempts(r):return sum(x['method'] in ('linear','diagonal','full') for x in r['invariant_research']['trace'])
        counts.append({'k':k,'cold':attempts(cold),'warm':attempts(warm)})
        rec('policy',f'paired-{k}',claim(cold,'INVARIANT_CERTIFIED') and claim(warm,'INVARIANT_CERTIFIED') and attempts(warm)<attempts(cold))
    examples['policy_counts']=counts
    print('POLICY CHECKPOINT',counts,flush=True)
    t=quartic(3);c=search(t,'full');r=assess('invariant',t,[c],4);rec('publication','clean',claim(r,'INVARIANT_CERTIFIED'))
    r=assess('invariant',t,[dict(c,claim='fabricated')],4);rec('publication','contaminated',r['status']=='UNKNOWN' and not r['verified_claims'] and 'fabricated' not in json.dumps(r))
    rec('publication','zero budget',assess('invariant',t,[c],0)['status']=='UNKNOWN')
    for label,bad in [('float',dict(t,degree=2.0)),('unknown field',dict(t,conclusion='true')),('oversize',dict(t,degree=10)),('invalid operator',{'kind':'operator','n':2,'generator':[[1,2],[3,4]]})]:
        r=cli(bad);rec('domain',label,r['status']=='UNKNOWN' and not r['verified_claims'])
summary={g:{'pass':sum(r['ok'] for r in rows if r['group']==g),'total':sum(r['group']==g for r in rows)} for g in sorted(set(r['group'] for r in rows))}
out={'seed':32017,'passed':sum(r['ok'] for r in rows),'total':len(rows),'summary':summary,'examples':examples,'rows':rows}
(ROOT/'invariant_032_results.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:out[k] for k in ('passed','total','summary')},indent=2));print('POLICY',examples['policy_counts']);raise SystemExit(0 if all(r['ok'] for r in rows) else 1)
