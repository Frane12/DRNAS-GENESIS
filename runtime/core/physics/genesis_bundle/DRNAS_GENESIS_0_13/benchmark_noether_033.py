"""Reproducible synthetic development tests; not blind scientific validation."""
import copy,json,random,sqlite3,subprocess,sys,tempfile,time
from pathlib import Path
import sympy as S
from noether_engine import out,search,t0,x,u,p,q
from noether_nemesis import attack
from noether_domain import parse_candidate
from nhc_verify import check
from nhc import canonical,digest,strict_json,assess
from memory_firewall import MemoryFirewall
from noether_adaptive import run
ROOT=Path(__file__).resolve().parent
rows=[];start=time.monotonic()
def record(group,label,ok,**extra):
    rows.append({'group':group,'name':label,'ok':bool(ok),**extra})
    if not ok:print('FAIL',group,label,extra,flush=True)
def task(L,d=3,Q=None):
    t={'lagrangian':out(L),'current_degree':d}
    if Q is not None:t['characteristic']=out(Q)
    return t
def approved(t,c,claim='NOETHER_IDENTITY_CERTIFIED'):
    if not c:return False
    a=check('noether',t,c);return a.get('accepted') is True and a.get('claim')==claim

def cli(t,db=None,flags=()):
    with tempfile.TemporaryDirectory() as tmp:
        f=Path(tmp)/'task.json';f.write_bytes(canonical(t));cmd=[sys.executable,str(ROOT/'run_all.py'),'noether',str(f),'--seconds','10',*flags]
        if db:cmd+=['--memory',str(db)]
        cp=subprocess.run(cmd,capture_output=True,timeout=15);return strict_json(cp.stdout)
def ok(r,claim='NOETHER_IDENTITY_CERTIFIED'):
    return r.get('status')=='PASS' and not r.get('rejected_certificates') and not r.get('incomplete_checks') and len(r.get('verified_claims',[]))==1 and r['verified_claims'][0]['claim']==claim and r.get('physical_validation') is False

def checkpoint():
    result={'total':len(rows),'passed':sum(z['ok'] for z in rows),'elapsed_s':time.monotonic()-start,'groups':{g:{'passed':sum(z['ok'] for z in rows if z['group']==g),'total':sum(z['group']==g for z in rows)} for g in sorted({z['group'] for z in rows})},'rows':rows}
    (ROOT/'noether_033_results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');return result

def plus(poly,co,exps):return copy.deepcopy(poly)+[[str(co),exps]]
def rebind(t,c):c['task_sha256']=digest(t);return c
rng=random.Random(3301);examples=[]
for i in range(12):
    A,B,C,D,K=[rng.randint(1,7) for _ in range(5)];A,B,C,D,K=map(S.Integer,(A,B,C,D,K));L=(A*p*p-B*q*q)/2;V=C*u*u/2+D*u**4/4
    examples.extend([
        ('shift',f'shift_{i}',task(L,2),'shift'),
        ('energy',f'energy_{i}',task(L-V,4,p),'translations'),
        ('boost',f'boost_{i}',task(L-C*u*u/2,3,x*p+B/A*t0*q),'kernel'),
        ('divergence',f'driven_{i}',task(L+K*t0*x*u,3),'kernel'),
        ('boundary',f'boundary_{i}',task(L,2,t0),'kernel'),
    ])
for family,label,t,m in examples:
    c=search(t,m)
    record('exact_discovery',label,approved(t,c),family=family,method=m)
    if not c:continue
    # The generator and direct checker are different implementations. Point search is a third route.
    w,n=attack(t,c['candidate'],.25,64);record('nemesis_valid',label,w is None,tested=n)
    for k in range(8):
        z=copy.deepcopy(c)
        if k==0:z['candidate']['Jt']=plus(z['candidate']['Jt'],1,[1,0,0,0,0])
        if k==1:z['candidate']['Jx']=plus(z['candidate']['Jx'],1,[0,1,0,0,0])
        if k==2:z['candidate']['Q']=plus(z['candidate']['Q'],1,[0,0,0,0,0])
        if k==3:z['candidate']['claim']='unproved physical conclusion'
        if k==4:z['candidate']['Jt']=[['NaN',[0,0,0,0,0]]]
        if k==5:z['task_sha256']='0'*64
        if k==6:z['status']='PASS'
        if k==7:z['candidate']['Q']=[]
        record('certificate_attack',f'{label}/{k}',not check('noether',t,z).get('accepted',False))
    # Claim the incorrect current explicitly; independent NEMESIS witness must be approved for that claim only.
    raw=copy.deepcopy(c['candidate']);raw['Jt']=plus(raw['Jt'],1,[1,0,0,0,0]);bad={k:v for k,v in t.items() if k!='characteristic'};bad['candidate']=raw
    witness,n=attack(bad,raw,.25,64)
    record('nemesis_refutation',label,approved(bad,witness,'NOETHER_IDENTITY_REFUTED'),tested=n)
    if witness:
        z=copy.deepcopy(witness);z['witness']['value']=str(S.Rational(z['witness']['value'])+1)
        record('witness_attack',label,not check('noether',bad,z).get('accepted',False))
print('math',checkpoint()['groups'],flush=True)
# CLI cases, including unsupplied characteristic, user-specified boost and unknown.
for label in ('free','massive','nonlinear','boost','boundary','driven','false','broken_time'):
    t=strict_json((ROOT/f'example_noether_{label}.json').read_bytes());r=cli(t)
    expect='NOETHER_IDENTITY_REFUTED' if label=='false' else 'NOETHER_IDENTITY_CERTIFIED'
    record('dispatcher',label,r.get('status')=='UNKNOWN' and not r.get('verified_claims') if label=='broken_time' else ok(r,expect),receipt=r)
# Invalid inputs, null Lagrangian, candidate not matching task and bad budget.
for label,t in [('null_lagrangian',task(p,2)),('too_large_degree',{'lagrangian':out(p*p),'current_degree':5}),('bad_polynomial',{'lagrangian':[['abc',[0]*5]],'current_degree':2}),('zero_Q',task(p*p,2,S.S(0)))]:
    r=cli(t);record('domain',label,r.get('status')=='UNKNOWN' and not r.get('verified_claims'))
with tempfile.TemporaryDirectory() as tmp:
    db=Path(tmp)/'memory.db';mem=MemoryFirewall(db)
    source=task((p*p-q*q-u*u)/2,2,p);target=task((p*p-q*q-4*u*u)/2,2,p)
    r1=cli(source,db);record('memory','source',ok(r1),receipt=r1)
    r2=cli(target,db);record('transfer','new mass',ok(r2) and r2['noether_research']['source']=='VERIFIED_CHARACTERISTIC_TRANSFER',receipt=r2)
    # Change L by constant; current and E unchanged, exact current transfer legitimate.
    t3=task((p*p-q*q-4*u*u)/2+5,2,p);r3=cli(t3,db)
    record('transfer','add constant',ok(r3) and r3['noether_research']['source']=='VERIFIED_CURRENT_TRANSFER',receipt=r3)
    # A time-dependent potential invalidates the same learned time current, should not leak old PASS.
    bad=task((p*p-q*q)/2+t0*u*u,3,p);r4=cli(bad,db)
    record('transfer','broken time translation',r4['status']=='UNKNOWN' and not r4['verified_claims'],receipt=r4)
    replay=cli(target,db,('--memory-only',));record('memory','replay',ok(replay))
    with sqlite3.connect(db) as con:
        raw=con.execute('SELECT payload FROM proofs WHERE engine=? AND task_hash=?',('noether',digest(target))).fetchone()[0];obj=strict_json(raw)
        for k in range(5):
            o=copy.deepcopy(obj);c=o['certificates'][0]
            if k==0:c['candidate']['Jt']=plus(c['candidate']['Jt'],1,[1,0,0,0,0])
            if k==1:c['candidate']['claim']='fabricated theorem'
            if k==2:c['task_sha256']='1'*64
            if k==3:o['certificates']=[{'status':'NOETHER_IDENTITY_CERTIFIED','task_sha256':digest(target)}]
            if k==4:c['candidate']['Q']=[]
            con.execute('UPDATE proofs SET payload=? WHERE engine=? AND task_hash=?',(canonical(o),'noether',digest(target)));con.commit()
            r=cli(target,db,('--memory-only',));record('memory_attack',str(k),r['status']=='UNKNOWN' and not r.get('verified_claims'))
        con.execute('UPDATE proofs SET payload=? WHERE engine=? AND task_hash=?',(raw,'noether',digest(target)));con.commit()
    record('memory','restored',ok(cli(target,db,('--memory-only',))))
    # Check that an index claiming a source with no matching certificate cannot certify anything.
    with sqlite3.connect(db) as con:
        con.execute('DELETE FROM noether_sources');con.execute('INSERT INTO noether_sources VALUES (?,?,?)',(digest(bad),canonical(bad),999999999999999999));con.commit()
    r=cli(task((p*p-q*q)/2+2*t0*u*u,3,p),db)
    record('memory_attack','false source index',r['status']=='UNKNOWN' and not r.get('verified_claims'))
# Learn a portfolio, isolate policy from proof transfer by deleting source index before each paired case.
with tempfile.TemporaryDirectory() as tmp:
    db=Path(tmp)/'policy.db';mem=MemoryFirewall(db)
    train=task((p*p-q*q)/2+t0*x*u,3)
    r=cli(train,db);record('policy','train',ok(r),receipt=r)
    cold_count=warm_count=0;both=True
    for i in range(1,7):
        with sqlite3.connect(db) as con:con.execute('DELETE FROM noether_sources');con.commit()
        t=task((p*p-(i+1)*q*q)/2+(i+2)*t0*x*u,3)
        cold=cli(t);warm=cli(t,db)
        counts=[sum(z['method'] in ('shift','translations','kernel') for z in r['noether_research']['trace']) for r in (cold,warm)]
        cold_count+=counts[0];warm_count+=counts[1];good=ok(cold) and ok(warm) and warm['noether_research']['source']=='FRESH_PORTFOLIO';both&=good
        record('paired_policy',str(i),good and counts[1]<=counts[0],cold_attempts=counts[0],warm_attempts=counts[1],cold=cold,warm=warm)
    record('policy','aggregate',both and warm_count<cold_count,cold_attempts=cold_count,warm_attempts=warm_count)
result=checkpoint();print('FINAL',result['passed'],result['total'],result['groups'],flush=True)
raise SystemExit(0 if result['passed']==result['total'] else 1)
