"""Deterministic synthetic development checks, not a blind/external benchmark."""
import copy,json,random,sqlite3,subprocess,sys,tempfile,time
from pathlib import Path
from fractions import Fraction as R
from gauge_engine import coords,out,search,expr
from gauge_examples import synth,check as task_check,exponents
from gauge_nemesis import attack
from gauge_domain import parse
from invariant_domain import poly
from nhc_verify import check
from nhc import digest,canonical
ROOT=Path(__file__).resolve().parent
rows=[];demos={};metrics={}
def test(name,ok,group):
    rows.append({'name':name,'passed':bool(ok),'group':group})
    if not ok:print('FAIL',name,flush=True)
def accepted(t,c):return c is not None and check('gauge',t,c).get('accepted') is True
def mutate(t,c,name):
    cases=[]
    q=copy.deepcopy(c);q['task_sha256']='0'*64;cases.append(('hash',q))
    q=copy.deepcopy(c);q['lagrangian'][0].append('dokazano sve');cases.append(('nested',q))
    q=copy.deepcopy(c);q['claim']='universal physical law';cases.append(('claim',q))
    q=copy.deepcopy(c);q['lagrangian'][0][1][0]=True;cases.append(('bool_exp',q))
    q=copy.deepcopy(c);q['generator']=[['0','0'],['0','0']];cases.append(('zero_generator',q))
    if t['mode']!='synthesize':
        q=copy.deepcopy(c);q['lagrangian'][0][0]=str(R(q['lagrangian'][0][0])+1);cases.append(('coefficient',q))
    if c['status']=='VARIATIONAL_SYMMETRY_REFUTED':
        q=copy.deepcopy(c);q['witness']['value']=str(R(q['witness']['value'])+1);cases.append(('witness',q))
        q=copy.deepcopy(c);q['witness']['component']=99;cases.append(('component',q))
        q=copy.deepcopy(c);q['witness']['note']='invented';cases.append(('witness_injection',q))
    elif 'current' in c:
        q=copy.deepcopy(c);q['current'][0][0][0]=str(R(q['current'][0][0][0])+1);cases.append(('current',q))
    for tag,q in cases:test(name+':'+tag,not accepted(t,q),'mutations')
def cli(t,db=None,only=False,seconds=12,audit=None,budget=2000):
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/'task.json';p.write_bytes(canonical(t));a=[sys.executable,str(ROOT/'run_all.py'),'gauge',str(p),'--seconds',str(seconds),'--budget',str(budget)]
        if db:a+=['--memory',str(db)]
        if only:a+=['--memory-only']
        if audit is not None:
            c=Path(tmp)/'cert.json';c.write_bytes(canonical(audit));a+=['--audit',str(c)]
        p=subprocess.run(a,capture_output=True,timeout=seconds+10);return json.loads(p.stdout)
def verdict(r,claim='VARIATIONAL_SYMMETRY_CERTIFIED'):
    return r['status']=='PASS' and len(r['verified_claims'])==1 and r['verified_claims'][0]['claim']==claim and r['physical_validation'] is False

def direct():
    z=coords(4);u,v,A,B,p,q,At,Bt,r,s,Ax,Bx=z
    kinetic=((p+A*v)**2+(q-A*u)**2-(r+B*v)**2-(s-B*u)**2)/2;F=Bt-Ax
    for k in range(1,13):
        L=k*kinetic+R(k,3)*F**2+R(k,5)*(u*u+v*v)**2
        t=task_check(L,4);c=search(t);name=f'gauge_positive_{k}'
        test(name,accepted(t,c),'gauge_check');w,n=attack(t,c);test(name+':nemesis',w is None and n>0,'nemesis_clean');mutate(t,c,name)
        t=task_check(L+R(k,7)*A**2,4);c,n=attack(t);name=f'gauge_broken_{k}'
        test(name,accepted(t,c) and c['status']=='VARIATIONAL_SYMMETRY_REFUTED','nemesis_refutation');mutate(t,c,name)
    z=coords(2);u,v,p,q,r,s=z
    for k in range(1,13):
        L=((p+k*q)**2+4*q*q-(r+k*s)**2-4*s*s)/2-((u+k*v)**2+4*v*v)**2/4
        t={'family':'scalar','mode':'discover','lagrangian':out(L,z)};c=search(t);name=f'scalar_coupled_{k}'
        test(name,accepted(t,c),'scalar_discovery');w,n=attack(t,c);test(name+':nemesis',w is None and n>0,'nemesis_clean');mutate(t,c,name)
        t=task_check(L,2,[[0,-1],[1,0]]);c,n=attack(t);name=f'scalar_wrong_generator_{k}'
        test(name,accepted(t,c) and c['status']=='VARIATIONAL_SYMMETRY_REFUTED','nemesis_refutation');mutate(t,c,name)
    for k in range(1,9):
        t=synth(k);perm=list(range(len(t['basis'])));random.Random(1834+k).shuffle(perm);t['basis']=[t['basis'][i] for i in perm];t['anchors']=[[perm.index(i),v] for i,v in t['anchors']]
        c=search(t);name=f'inverse_{k}';test(name,accepted(t,c),'inverse_synthesis')
        n,_,_,basis,anchors=parse(t);Lp=poly(c['lagrangian'],12,4)
        test(name+':anchors',all(Lp.get(basis[i],0)==v for i,v in anchors.items()),'anchor_controls')
        w,n=attack(t,c);test(name+':nemesis',w is None and n>0,'nemesis_clean');mutate(t,c,name)
        q=copy.deepcopy(c);e=basis[t['anchors'][0][0]];q['lagrangian']=[x for x in q['lagrangian'] if tuple(x[1])!=e];test(name+':removed_anchor',not accepted(t,q),'mutations')
    basis=[exponents(6,[i,j]) for i in range(6) for j in range(i,6)]+[exponents(6,[0]*(4-i)+[1]*i) for i in range(5)]
    t={'family':'scalar','mode':'synthesize','generator':[[0,-1],[1,0]],'basis':basis,'anchors':[[basis.index(exponents(6,[2,2])),'1/2'],[basis.index(exponents(6,[0,0,0,0])),'-1/4']]}
    c=search(t);test('scalar_inverse',accepted(t,c),'inverse_synthesis');mutate(t,c,'scalar_inverse');demos['scalar_inverse']={'task':t,'certificate':c}

def integration():
    for name in ('synthesize','u1','broken','scalar','coupled'):
        t=json.load(open(ROOT/f'example_gauge_{name}.json'));r=cli(t);test('dispatcher_'+name,verdict(r,'VARIATIONAL_SYMMETRY_REFUTED' if name=='broken' else 'VARIATIONAL_SYMMETRY_CERTIFIED'),'dispatcher');demos[name]=r
    t=synth();bad=copy.deepcopy(t);bad['anchors'].append([bad['basis'].index(exponents(12,[2,2])),'1']);r=cli(bad);test('incompatible_anchors_UNKNOWN',r['status']=='UNKNOWN','dispatcher')
    test('budget_UNKNOWN',cli(t,budget=1)['status']=='UNKNOWN','dispatcher')
    test('wrong_domain_UNKNOWN',cli({**t,'bogus':1})['status']=='UNKNOWN','dispatcher')
    with tempfile.TemporaryDirectory() as tmp:
        db=Path(tmp)/'memory.db';t=synth(1);r=cli(t,db);test('store',verdict(r) and any(x['method']=='memory_write' and x['state']=='VERIFIED' for x in r['gauge_research']['trace']),'memory')
        replay=cli(t,db,only=True);test('replay',verdict(replay),'memory')
        test('wrong_task_replay',cli(synth(2),db,only=True)['status']=='UNKNOWN','memory')
        with sqlite3.connect(db) as con:
            blob=con.execute('SELECT payload FROM proofs WHERE engine=? AND task_hash=?',('gauge',digest(t))).fetchone()[0];a=json.loads(blob);a['certificates'][0]['lagrangian'][0][0]='999';con.execute('UPDATE proofs SET payload=? WHERE engine=? AND task_hash=?',(canonical(a),'gauge',digest(t)))
        test('poisoned_replay',cli(t,db,only=True)['status']=='UNKNOWN','memory')
        cold=warm=0;ct=wt=0
        for k in (2,3,4,5):
            task=synth(k);ts=time.monotonic();a=cli(task);ct+=time.monotonic()-ts;ts=time.monotonic();b=cli(task,db);wt+=time.monotonic()-ts
            ca=sum(x['method'] in ('restricted','full') for x in a['gauge_research']['trace']);cb=sum(x['method'] in ('restricted','full') for x in b['gauge_research']['trace']);cold+=ca;warm+=cb
            test(f'paired_cold_{k}',verdict(a),'learning');test(f'paired_warm_{k}',verdict(b),'learning')
        metrics.update(paired_tasks=4,cold_attempts=cold,warm_attempts=warm,cold_wall_s=ct,warm_wall_s=wt)
        with sqlite3.connect(db) as con:con.execute("UPDATE gauge_policy SET attempts=100,successes=100 WHERE method='restricted'")
        test('poisoned_policy_no_pass',cli(bad,db)['status']=='UNKNOWN','memory')
    c=demos['synthesize']['verified_claims'][0]['certificate'];test('audit_wrong_task',cli(synth(2),audit=c)['status']=='UNKNOWN','dispatcher')
    test('audit_correct_task',verdict(cli(synth(),audit=c)),'dispatcher')

def main():
    start=time.monotonic();mode=sys.argv[1] if len(sys.argv)>1 else 'all'
    if mode in ('all','direct'):direct();print('DIRECT',len(rows),sum(r['passed'] for r in rows),flush=True)
    if mode in ('all','integration'):integration()
    groups={}
    for r in rows:
        z=groups.setdefault(r['group'],[0,0]);z[0]+=int(r['passed']);z[1]+=1
    result={'version':'0.34.0','total':len(rows),'passed':sum(r['passed'] for r in rows),'groups':groups,'metrics':metrics,'seconds':time.monotonic()-start,'rows':rows,'demos':demos}
    (ROOT/('gauge_034_results_'+mode+'.json')).write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k not in ('rows','demos')},indent=2),flush=True);return int(result['total']!=result['passed'])
if __name__=='__main__':raise SystemExit(main())
