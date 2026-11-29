"""Synthetic development tests, not blind or empirical validation."""
import argparse,copy,json,random,subprocess,sys,tempfile,sqlite3,time
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
from anomaly_engine import generate
from anomaly_nemesis import challenge
from nhc_verify import check
from nhc import digest,canonical,strict_json
ROOT=Path(__file__).resolve().parent
rows=[];examples={}
def rec(g,n,ok,**meta):
    rows.append(dict(group=g,name=n,ok=bool(ok),**meta))
    if not ok:print('FAIL',g,n,flush=True)
def accept(t,c):return check('anomaly',t,c).get('accepted') is True
def mut(t,c,n,change):
    x=copy.deepcopy(c);change(x);rec('mutation',n,not accept(t,x))
def task(n,cs):return {'mode':'derive','neutrino':n,'couplings':list(cs)}
def assigned(t,z):return {**t,'mode':'check','charges':list(map(str,z))}
BASE=['up','down','lepton']
MIN=task(False,BASE);DIR=task(True,BASE+['dirac']);MAJ=task(True,BASE+['dirac','majorana']);ONLY=task(False,[])
def direct():
    for n in (False,True):
        cs=BASE+(['dirac','majorana'] if n else [])
        for k in range(len(cs)+1):
            for sub in combinations(cs,k):
                t=task(n,sub);name=f'{n}:'+','.join(sub);c=generate(t);rec('family',name,accept(t,c),dimension=len(c['basis']),residual_terms=len(c['cubic']),factored=bool(c['factorization']));examples[name]={'task':t,'certificate':c}
                mut(t,c,name+'/hash',lambda x:x.update(task_sha256='0'*64))
                mut(t,c,name+'/text',lambda x:x.update(invented_claim='CHARGES_MEASURED'))
                mut(t,c,name+'/free',lambda x:x['free_columns'].append(0))
                mut(t,c,name+'/incomplete',lambda x:x['basis'].pop())
                mut(t,c,name+'/zero',lambda x:x['basis'][0].__setitem__(slice(None),['0']*len(x['basis'][0])))
                mut(t,c,name+'/nested',lambda x:x['basis'][0].__setitem__(0,'fake'))
                mut(t,c,name+'/shift',lambda x:x['basis'][0].__setitem__(0,str(Q(x['basis'][0][0])+1)))
                if c['cubic']:
                    mut(t,c,name+'/cubic',lambda x:x.update(cubic=[]))
                    mut(t,c,name+'/coefficient',lambda x:x['cubic'][0].__setitem__(0,str(Q(x['cubic'][0][0])+1)))
                else:
                    mut(t,c,name+'/fake_cubic',lambda x:x.update(cubic=[['1',[3]+[0]*(len(c['basis'])-1)]]))
                if c['factorization']:
                    mut(t,c,name+'/factor_scale',lambda x:x['factorization'].__setitem__(0,str(Q(x['factorization'][0])+1)))
                    mut(t,c,name+'/factor_coeff',lambda x:x['factorization'][1][0].__setitem__(0,str(Q(x['factorization'][1][0][0])+1)))
    for name,t,expect in [('minimal',MIN,1),('dirac',DIR,2),('majorana',MAJ,1)]:
        c=generate(t);rec('analytic_control',name,len(c['basis'])==expect and not c['cubic'] and accept(t,c));examples[name]={'task':t,'certificate':c}
    c=generate(ONLY);rec('analytic_control','anomaly_only',len(c['basis'])==3 and bool(c['cubic']) and bool(c['factorization']) and accept(ONLY,c));examples['anomalies_only']={'task':ONLY,'certificate':c}
    # Ground truth parameter families independently written as q,h rather than free columns Nc,H.
    rng=random.Random(3701)
    for i in range(64):
        q=Q(rng.randint(-24,24),rng.randint(1,7));h=Q(rng.randint(-24,24),rng.randint(1,7))
        for name,t,z in [('minimal',MIN,[q,-4*q,2*q,-3*q,6*q,3*q]),('dirac',DIR,[q,-q-h,-q+h,-3*q,3*q+h,3*q-h,h]),('majorana',MAJ,[q,-4*q,2*q,-3*q,6*q,0,3*q])]:
            s=assigned(t,z);c=generate(s);name=f'{name}/{i}';rec('valid_assignment',name,c['status']=='CHARGE_ASSIGNMENT_CERTIFIED' and accept(s,c))
            z=list(z);z[4]+=Q(1,3);s=assigned(t,z);c,state,count=challenge(s,1,4096);rec('nemesis',name,c is not None and state=='WITNESS_CANDIDATE' and accept(s,c),witness=c['witness'] if c else None)
            if c:
                mut(s,c,name+'/wrong_residual',lambda x:x['witness'].__setitem__(1,'0'))
                mut(s,c,name+'/false_pass',lambda x:(x.update(status='CHARGE_ASSIGNMENT_CERTIFIED'),x.pop('witness')))
    # Without Yukawa restrictions three branches; independent examples and cubic-only obstruction.
    for i,(z,valid) in enumerate([([0,-2,2,0,0,3],True),([1,-4,2,-3,6,3],True),([1,2,-4,-3,6,3],True),([1,-2,0,-3,6,3],False)]):
        t=assigned(ONLY,z);c=generate(t);rec('analytic_control',f'branch_{i}',accept(t,c) and (c['status']=='CHARGE_ASSIGNMENT_CERTIFIED')==valid and (valid or c['witness'][0]=='abelian_cubic'));examples[f'branch_{i}']={'task':t,'certificate':c}
    for name,t in [('alternative',assigned(DIR,[2,-5,1,-6,9,3,3])),('SM',assigned(DIR,[1,-4,2,-3,6,0,3])),('alternative_majorana',assigned(MAJ,[2,-5,1,-6,9,3,3]))]:
        c=generate(t);rec('analytic_control',name,accept(t,c) and (c['status']=='CHARGE_ASSIGNMENT_CERTIFIED')==(name!='alternative_majorana'));examples[name]={'task':t,'certificate':c}
    for i,t in enumerate([task(False,['dirac']),task(False,['up','up']),task(True,['unknown']),{**MIN,'neutrino':1},{**MIN,'extra':1},assigned(MIN,[1,2]),{**assigned(MIN,[1,-4,2,-3,6,3]),'charges':[True,-4,2,-3,6,3]}]):
        try:generate(t);ok=False
        except (ValueError,TypeError):ok=True
        rec('invalid_input',str(i),ok)
    rec('budget','low_budget',generate(MIN,1) is None)
def integration():
    def run(t,db=None,extra=()):
        path=tmp/'task.json';path.write_bytes(canonical(t));args=[sys.executable,str(ROOT/'run_all.py'),'anomaly',str(path),'--seconds','10','--memory-seconds','5','--nemesis-seconds','1']
        if db:args+=['--memory',str(db)]
        p=subprocess.run(args+list(extra),capture_output=True,timeout=20);return strict_json(p.stdout)
    def good(r,c):return r['status']=='PASS' and len(r['verified_claims'])==1 and r['verified_claims'][0]['claim']==c and r['physical_validation'] is False
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td);db=tmp/'memory.sqlite';c=generate(MIN);family='CHARGE_FAMILY_CERTIFIED'
        r=run(MIN,db);rec('dispatcher','write',good(r,family) and r['memory']['write']=='VERIFIED');examples['minimal_dispatch']=r
        r=run(MIN,db,('--memory-only',));rec('dispatcher','replay',good(r,family) and r['memory']['source']=='REPLAY')
        r=run(DIR,db,('--memory-only',));rec('dispatcher','changed_task',r['status']=='UNKNOWN')
        r=run(DIR,db);rec('dispatcher','dirac',good(r,family) and len(r['verified_claims'][0]['certificate']['basis'])==2);examples['dirac_dispatch']=r
        with sqlite3.connect(db) as con:
            p=strict_json(con.execute('SELECT payload FROM proofs WHERE engine=? AND task_hash=?',('anomaly',digest(MIN))).fetchone()[0]);p['certificates'][0]['basis'][0][0]='0';con.execute('UPDATE proofs SET payload=? WHERE engine=? AND task_hash=?',(canonical(p),'anomaly',digest(MIN)))
        r=run(MIN,db,('--memory-only',));rec('dispatcher','poisoned_memory',r['status']=='UNKNOWN' and not r['verified_claims'])
        r=run(MIN,db);rec('dispatcher','repair',good(r,family))
        r=run(ONLY);rec('dispatcher','cubic',good(r,family) and bool(r['verified_claims'][0]['certificate']['factorization']));examples['anomalies_only_dispatch']=r
        s=assigned(ONLY,[1,-2,0,-3,6,3]);r=run(s,db);rec('dispatcher','nemesis_cubic',good(r,'CHARGE_ASSIGNMENT_REFUTED') and r['nemesis']['state']=='VERIFIED_COUNTEREXAMPLE');examples['cubic_refutation']=r
        r=run(s,db,('--memory-only',));rec('dispatcher','refutation_replay',good(r,'CHARGE_ASSIGNMENT_REFUTED'))
        r=run(assigned(DIR,[2,-5,1,-6,9,3,3]));rec('dispatcher','alternative',good(r,'CHARGE_ASSIGNMENT_CERTIFIED'))
        bad=tmp/'bad.json';bad.write_bytes(canonical({**c,'basis':[]}));r=run(MIN,extra=('--audit',str(bad)));rec('dispatcher','manual_bad_audit',r['status']=='UNKNOWN')
        r=run(MIN,extra=('--budget','1'));rec('dispatcher','low_budget',r['status']=='UNKNOWN')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--part',choices=('direct','integration'),required=True);a=p.parse_args();start=time.monotonic();globals()[a.part]();out={'passed':sum(r['ok'] for r in rows),'total':len(rows),'groups':dict(Counter(r['group'] for r in rows)),'seconds':time.monotonic()-start,'rows':rows,'examples':examples};(ROOT/f'anomaly_037_{a.part}_results.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k not in ('rows','examples')},flush=True);sys.exit(int(out['passed']!=out['total']))
