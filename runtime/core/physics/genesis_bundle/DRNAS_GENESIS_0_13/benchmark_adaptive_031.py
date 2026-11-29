"""Development-only fixed-seed tests for adaptive portfolio and affine transfer.
The synthetic generator is separate from the candidate generator. No real-world physics claim.
"""
import copy,json,random,sqlite3,subprocess,sys,tempfile,time
from pathlib import Path
from fractions import Fraction as Q
import sympy as s
from nhc import digest,canonical,assess
from nhc_verify import check
from adaptive_research import normalize,Policy,METHODS
from adaptive_strategy import quadratic_sos
from reasoning_engine import poly,symbols
from memory_firewall import MemoryFirewall
ROOT=Path(__file__).resolve().parent
rows=[];live=[]
def rec(g,n,ok):
    rows.append({'group':g,'test':n,'pass':bool(ok)})
    if not ok:print('FAIL',g,n,flush=True)
def make(n,coeffs,b,scale=1):
    # Construct from known positive weighted squares without using the search engine.
    p={};zero=(0,)*n
    for w,a in coeffs:
        terms=[(zero,Q(a[0]))]+[(tuple(int(i==j) for i in range(n)),Q(a[j+1])) for j in range(n)]
        for e,c in terms:
            for f,d in terms:
                g=tuple(i+j for i,j in zip(e,f));p[g]=p.get(g,Q(0))+Q(scale)*w*c*d
    return {'kind':'nonnegative','n':n,'polynomial':[[str(c),list(e)] for e,c in sorted(p.items()) if c],'box':[[str(l),str(h)] for l,h in b]}
def cert(t,p,status='CERTIFIED_NONNEGATIVE'):
    return {'task_sha256':digest(t),'status':status,'proof':p}
def good(t,c,claim='CERTIFIED_NONNEGATIVE'):
    return check('reasoning',t,c).get('claim')==claim
def bad(t,c):return check('reasoning',t,c)=={'accepted':False}
def shifted(cs,b):
    return [(w,[a[0]-sum(Q(v)*l/(h-l) for v,(l,h) in zip(a[1:],b)),*[Q(v)/(h-l) for v,(l,h) in zip(a[1:],b)]]) for w,a in cs]

rng=random.Random(31042026)
for i in range(96):
    n=1+i%3;unit=[(Q(0),Q(1))]*n
    cs=[(Q(rng.randint(1,9),rng.randint(1,9)),[Q(rng.randint(-9,9),rng.randint(1,7)) for _ in range(n+1)]) for j in range(1+i%4)]
    if not any(any(a) for _,a in cs):cs[0][1][0]=Q(1)
    t=make(n,cs,unit);p=quadratic_sos(poly(t['polynomial'],symbols(n)));c=cert(t,p)
    rec('sos','positive/'+str(i),p is not None and good(t,c))
    if p is None:continue
    z=copy.deepcopy(c);z['proof']['squares'][0][0]=str(-Q(z['proof']['squares'][0][0]));rec('adversarial','negative_weight/'+str(i),bad(t,z))
    z=copy.deepcopy(c);z['proof']['squares'][0][1][0][0]=str(Q(z['proof']['squares'][0][1][0][0])+1);rec('adversarial','coefficient/'+str(i),bad(t,z))
    z=copy.deepcopy(c);z['proof']['invented_conclusion']='PHYSICS_PROVED';rec('adversarial','nested_text/'+str(i),bad(t,z))
    b=[(Q(rng.randint(-6,6)),Q(0)) for j in range(n)];b=[(l,l+Q(rng.randint(1,9),rng.randint(1,4))) for l,_ in b]
    target=make(n,shifted(cs,b),b,rng.randint(1,15));nt,_=normalize(t);nu,_=normalize(target)
    rec('normalization','same_shape/'+str(i),nt==nu)
    np=quadratic_sos(poly(nt['polynomial'],symbols(n)));nc=cert(target,{'op':'affine_transfer','proof':np})
    rec('transfer','positive/'+str(i),good(target,nc))
    neg=copy.deepcopy(target);neg['polynomial']=[[str(-Q(a)),e] for a,e in neg['polynomial']];forged=cert(neg,nc['proof'])
    rec('adversarial','rehashed_sign_flip/'+str(i),bad(neg,forged))
    z=copy.deepcopy(nc);z['proof']['proof']['squares'][0][0]='0';rec('adversarial','transfer_zero_weight/'+str(i),bad(target,z))
    z=copy.deepcopy(nc);z['proof']['proof']['extra']='PHYSICS_PROVED';rec('adversarial','transfer_nested_text/'+str(i),bad(target,z))
    # Independently choose a negative point: negate p and subtract one.
    negative=copy.deepcopy(t);negative['polynomial']=[[str(-Q(a)),e] for a,e in t['polynomial']]+[['-1',[0]*n]]
    witness=cert(negative,{'op':'witness','point':['0']*n},'CERTIFIED_COUNTEREXAMPLE')
    rec('negative','witness/'+str(i),good(negative,witness,'CERTIFIED_COUNTEREXAMPLE'))
    rec('negative','no_sos/'+str(i),quadratic_sos(poly(negative['polynomial'],symbols(n))) is None)
print('Exact math controls',len(rows),flush=True)

def sq(center,box=(0,1),scale=1,eps=0):
    return {'kind':'nonnegative','n':1,'polynomial':[[str(scale),[2]],[str(-2*scale*center),[1]],[str(scale*(center**2+eps)),[0]]],'box':[[str(Q(v)) for v in box]]}
def cli(t,db,extra=(),budget=2000,seconds=12,nemesis=1):
    f=Path(db).with_suffix('.task.json');f.write_bytes(canonical(t));args=[sys.executable,str(ROOT/'run_all.py'),'reasoning',str(f),'--memory',str(db),'--seconds',str(seconds),'--budget',str(budget),'--nemesis-seconds',str(nemesis),'--memory-seconds','3',*extra]
    start=time.monotonic();p=subprocess.run(args,capture_output=True,text=True,timeout=seconds+8);r=json.loads(p.stdout);return r,time.monotonic()-start

def adapt(t,db,**kw):return cli(t,db,('--adaptive',),**kw)
def trace(r):return [(z['method'],z['state']) for z in r.get('adaptive',{}).get('trace',[]) if z['method'] in METHODS]
def source(r):return r.get('adaptive',{}).get('source')
def claim(r):return r['verified_claims'][0]['claim'] if r.get('verified_claims') else None
with tempfile.TemporaryDirectory() as td:
    d=Path(td);warm=d/'warm.db';t=sq(Q(1,3));r,wall=adapt(t,warm);live.append({'case':'training','task':t,'result':r,'seconds':wall})
    rec('live','training_methods',claim(r)=='CERTIFIED_NONNEGATIVE' and trace(r)==[('even','NO_CANDIDATE'),('bernstein','NO_CANDIDATE'),('quadratic_sos','VERIFIED')])
    target=sq(Q(3),box=(2,5),scale=7);r,wall=adapt(target,warm);live.append({'case':'affine_transfer','task':target,'result':r,'seconds':wall})
    rec('live','new_hash_transfer',digest(t)!=digest(target) and claim(r)=='CERTIFIED_NONNEGATIVE' and source(r)=='NORMALIZED_MEMORY' and not trace(r))
    replay,_=cli(target,warm,('--memory-only',));rec('live','exact_replay_new_task',claim(replay)=='CERTIFIED_NONNEGATIVE' and replay['memory']['source']=='REPLAY')
    # New shapes (different canonical polynomials), cold vs trained method memory.
    for i,a in enumerate([Q(2,7),Q(3,7),Q(2,5),Q(4,9),Q(3,11),Q(5,13),Q(6,17),Q(7,19)]):
        t2=sq(a,eps=Q(1,10000));cold=d/f'cold{i}.db';rr,tc=adapt(t2,cold);rw,tw=adapt(t2,warm)
        live.append({'case':'paired/'+str(i),'task':t2,'cold':rr,'warm':rw,'cold_seconds':tc,'warm_seconds':tw,'cold_attempts':len(trace(rr)),'warm_attempts':len(trace(rw))})
        rec('policy','paired_verified/'+str(i),claim(rr)==claim(rw)=='CERTIFIED_NONNEGATIVE' and source(rw)=='FRESH_PORTFOLIO')
        rec('policy','fewer_attempts/'+str(i),len(trace(rw))<len(trace(rr)) and trace(rw)[0]==('quadratic_sos','VERIFIED'))
    # Degree 4: quadratic method is not applicable; use symbolic factorization.
    q={'kind':'nonnegative','n':1,'box':[['0','1']],'polynomial':[['1',[4]],['-4/3',[3]],['2/3',[2]],['-4/27',[1]],['1/81',[0]]]}
    r,wall=adapt(q,warm);live.append({'case':'quartic','task':q,'result':r,'seconds':wall});rec('live','quartic_switch',claim(r)=='CERTIFIED_NONNEGATIVE' and any(z==('factor_split','VERIFIED') for z in trace(r)))
    # Negative counterexample, with remembered normalized witness and transfer to new coordinates.
    neg=sq(Q(1,4),eps=-Q(1,1024));r,wall=adapt(neg,warm);live.append({'case':'negative','task':neg,'result':r,'seconds':wall});rec('live','nemesis_witness',claim(r)=='CERTIFIED_COUNTEREXAMPLE' and source(r)=='NEMESIS')
    neg2=sq(Q(3),box=(2,6),scale=5,eps=-Q(1,64));r,wall=adapt(neg2,warm,nemesis=0);live.append({'case':'negative_transfer','task':neg2,'result':r,'seconds':wall});rec('live','negative_transfer',claim(r)=='CERTIFIED_COUNTEREXAMPLE' and source(r)=='NORMALIZED_MEMORY')
    # Poison stored proof with a mathematically false square, retaining the correct hashes.
    nt,_=normalize(sq(Q(1,3)));m=MemoryFirewall(warm)
    with sqlite3.connect(warm) as db:
        blob=db.execute('SELECT payload FROM proofs WHERE engine=? AND task_hash=?',('reasoning',digest(nt))).fetchone()[0]
        z=json.loads(blob);z['certificates'][0]['proof']['squares'][0][0]='-1';db.execute('UPDATE proofs SET payload=? WHERE engine=? AND task_hash=?',(canonical(z),'reasoning',digest(nt)))
    rec('memory','forged_normalized_rejected',m.replay('reasoning',nt)['status']=='UNKNOWN')
    target3=sq(Q(4),box=(3,6),scale=13);r,wall=adapt(target3,warm);live.append({'case':'poison_recovery','task':target3,'result':r,'seconds':wall});rec('memory','poison_not_reused',claim(r)=='CERTIFIED_NONNEGATIVE' and source(r)=='FRESH_PORTFOLIO')
    # Policy injection changes order only; no proof is minted. Force a failed one-step search.
    poisoned=d/'policy.db';p=Policy(MemoryFirewall(poisoned));p.record('quadratic','even',True)
    with sqlite3.connect(poisoned) as db:db.execute('UPDATE adaptive_methods SET attempts=1000000,successes=1000000')
    r,wall=adapt(sq(Q(5,12)),poisoned,budget=1,nemesis=0);live.append({'case':'policy_poison','result':r,'seconds':wall});rec('memory','policy_not_evidence',r['status']=='UNKNOWN' and not r['verified_claims'])
    # Invalid schema, zero time for verifier, and a real bounded UNKNOWN.
    invalid=dict(sq(Q(1,3)),n=4);r,_=adapt(invalid,warm);rec('live','out_of_scope_unknown',r['status']=='UNKNOWN')
    r,_=adapt(sq(Q(7,15)),d/'limited.db',budget=1,nemesis=0);rec('live','budget_unknown',r['status']=='UNKNOWN' and not r['verified_claims'])
    fresh=cert(target,{'op':'affine_transfer','proof':{'op':'even_monomials'}});rec('live','wrong_transfer_unknown',assess('reasoning',target,[fresh],3)['status']=='UNKNOWN')

summary={g:{'total':sum(z['group']==g for z in rows),'passed':sum(z['group']==g and z['pass'] for z in rows)} for g in sorted({z['group'] for z in rows})}
paired=[z for z in live if z['case'].startswith('paired/')]
result={'total':len(rows),'passed':sum(z['pass'] for z in rows),'groups':summary,'paired':{'count':len(paired),'cold_attempts':sum(z['cold_attempts'] for z in paired),'warm_attempts':sum(z['warm_attempts'] for z in paired),'cold_seconds':sum(z['cold_seconds'] for z in paired),'warm_seconds':sum(z['warm_seconds'] for z in paired)},'rows':rows,'live':live,'note':'Fixed-seed synthetic development controls, including deliberate mutations. In-process checker for math suite, separate-process NHC via CLI for live checks; not external blind validation.'}
(ROOT/'adaptive_031_results.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k not in ('rows','live')},indent=2),flush=True);sys.exit(int(result['passed']!=result['total']))
