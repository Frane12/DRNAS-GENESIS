import copy,json,random,subprocess,sys,tempfile,sqlite3,time
from pathlib import Path
from collections import Counter
from product_catalog import *
from product_domain import monomials,parse
from product_engine import generate
from product_nemesis import challenge
from nhc_verify import check
from nhc import canonical,digest,strict_json
ROOT=Path(__file__).resolve().parent
rows=[];examples={};cubic={}
def rec(group,name,ok,**meta):
    rows.append(dict(group=group,name=name,ok=bool(ok),**meta))
    if not ok:print('FAIL',group,name,flush=True)
def accept(t,c):return check('product_gauge',t,c).get('accepted') is True
def reject(t,c):return not accept(t,c)
def mutate(t,c,name):
    q=copy.deepcopy(c);q['task_sha256']='0'*64;rec('mutation',name+'/hash',reject(t,q))
    q=copy.deepcopy(c);q['invented_claim']='FULL_STANDARD_MODEL_PROVED';rec('mutation',name+'/text',reject(t,q))
    if c['status']=='GAUGE_SECTOR_BASIS':
        q=copy.deepcopy(c);q['nullity']+=1;rec('mutation',name+'/rank',reject(t,q))
        q=copy.deepcopy(c)
        if q['basis']:
            q['basis'][0]=['0']*len(q['basis'][0]);rec('mutation',name+'/zero',reject(t,q))
            q=copy.deepcopy(c);q['basis'].pop();q['nullity']-=1;rec('mutation',name+'/incomplete',reject(t,q))
            q=copy.deepcopy(c);q['basis'][0][0]='invented';rec('mutation',name+'/nested',reject(t,q))
        else:
            n=len(monomials(*parse(t)));q['basis']=[['1']+['0']*(n-1)];q['nullity']=1;rec('mutation',name+'/fake_invariant',reject(t,q))
    elif c['status']=='HIGGS_POTENTIAL_MINIMUM':
        for key in ('radius_squared','minimum','unbroken_ew_dimension'):
            q=copy.deepcopy(c);q[key]='123' if key!='unbroken_ew_dimension' else 3;rec('mutation',name+'/'+key,reject(t,q))
        q=copy.deepcopy(c);q['hessian'][0]='123';rec('mutation',name+'/hessian',reject(t,q))
    elif c['status']=='GAUGE_POLYNOMIAL_REFUTED':
        q=copy.deepcopy(c);q['witness'][2]='0';rec('mutation',name+'/witness',reject(t,q))
        q=copy.deepcopy(c);q['status']='GAUGE_POLYNOMIAL_INVARIANT';q.pop('witness');rec('mutation',name+'/false_pass',reject(t,q))
def run_sector(name,t,dim):
    c=generate(t);rec('sector',name,c is not None and c['nullity']==dim and accept(t,c),dimension=c['nullity'],monomials=len(monomials(*parse(t))));examples[name]={'task':t,'certificate':c};mutate(t,c,name);return c
def direct():
    allowed={'Q Uc H','Q Dc Hb','L Ec Hb'}
    for name,t in cubic_panel():
        c=run_sector(name,t,int(name in allowed));cubic[name]=c['nullity']
    for i,a in enumerate(MATTER):
        for b in MATTER[i:]:run_sector('mass '+a['name']+' '+b['name'],sector(a,b),0)
    K=field('K',0,1,3);Kb=field('Kb',0,-1,-3)
    cases=[('H2',sector(H,Hb),1),('H4',sector(H,H,Hb,Hb),1),('H H',sector(H,H),0),('S2',sector(S,Sb),1),('S4',sector(S,S,Sb,Sb),1),('portal',sector(H,Hb,S,Sb),1),('two_doublets',sector(H,Hb,K,Kb),2),('epsilon_color',sector(field('a',1,0,1),field('b',1,0,1),field('c',1,0,-2)),1),('epsilon_identical',sector(field('a',1,0,0),field('a',1,0,0),field('a',1,0,0)),0)]
    for name,t,d in cases:run_sector(name,t,d)
    rng=random.Random(3601)
    for i in range(18):
        a=rng.choice((-1,0,1));b=rng.choice((-1,0,1));q=rng.randint(-7,7);f=field('a',a,b,q);g=field('b',-a,-b,-q)
        run_sector('dual_pair_'+str(i),sector(f,g),1);run_sector('charged_pair_'+str(i),sector(f,{**g,'q':-q+1}),0)
    for name in ('H2','H4','portal','two_doublets','Q Uc H','Q Dc Hb','L Ec Hb','epsilon_color'):
        e=examples[name];t=e['task'];v=e['certificate']['basis'][0];s={**t,'mode':'check','candidate':v};c=generate(s);rec('valid_candidate',name,accept(s,c) and c['status']=='GAUGE_POLYNOMIAL_INVARIANT');mutate(s,c,name+'/valid')
        for k in range(len(v)):
            w=list(v);w[k]=str(int(w[k])+1);s={**t,'mode':'check','candidate':w}
            c=generate(s)
            if c['status']=='GAUGE_POLYNOMIAL_REFUTED':break
        n,state,checks=challenge(s,8,4096);rec('nemesis',name,n is not None and accept(s,n) and state=='WITNESS_CANDIDATE',generators_tested=checks);mutate(s,n,name+'/refuted');examples[name+'/refuted']={'task':s,'certificate':n}
    for i,(m,l) in enumerate([('-2','1'),('3','2'),('0','1'),('-5/3','7/5'),('-1/9','4/3'),('1/7','5/4')]):
        t={'mode':'higgs','m2':m,'lambda':l};c=generate(t);rec('higgs',str(i),accept(t,c),certificate=c);mutate(t,c,'higgs_'+str(i));examples['higgs_'+str(i)]={'task':t,'certificate':c}
    for i,t in enumerate([{'mode':'higgs','m2':'-1','lambda':'0'},{'mode':'higgs','m2':'-1','lambda':'-1'}, {'mode':'sector','fields':[field('a',2,0,0)]}, {'mode':'sector','fields':[field('a',1,1,0,4),field('b',0,0,0)]}]):
        try:generate(t);ok=False
        except (ValueError,TypeError):ok=True
        rec('invalid_input',str(i),ok)
def integration():
    def run(t,db=None,extra=()):
        task=path/'task.json';task.write_bytes(canonical(t));args=[sys.executable,str(ROOT/'run_all.py'),'product_gauge',str(task),'--seconds','15','--memory-seconds','10','--nemesis-seconds','3']
        if db:args+=['--memory',str(db)]
        p=subprocess.run(args+list(extra),capture_output=True,timeout=30);return strict_json(p.stdout)
    def good(r,c):return r['status']=='PASS' and len(r['verified_claims'])==1 and r['verified_claims'][0]['claim']==c and r['physical_validation'] is False
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp);db=path/'memory.sqlite';t=sector(Q,Uc,H);c=generate(t);r=run(t,db);rec('dispatcher','write',good(r,'GAUGE_SECTOR_BASIS') and r['memory']['write']=='VERIFIED');r=run(t,db,('--memory-only',));rec('dispatcher','replay',good(r,'GAUGE_SECTOR_BASIS') and r['memory']['source']=='REPLAY')
        changed=sector(Q,Uc,Hb);r=run(changed,db,('--memory-only',));rec('dispatcher','changed_task',r['status']=='UNKNOWN')
        r=run(changed,db);rec('dispatcher','empty_sector',good(r,'GAUGE_SECTOR_BASIS') and r['verified_claims'][0]['certificate']['nullity']==0)
        with sqlite3.connect(db) as con:
            p=strict_json(con.execute('SELECT payload FROM proofs WHERE engine=? AND task_hash=?',('product_gauge',digest(t))).fetchone()[0]);p['certificates'][0]['basis'][0]=['0']*len(c['basis'][0]);con.execute('UPDATE proofs SET payload=? WHERE engine=? AND task_hash=?',(canonical(p),'product_gauge',digest(t)))
        r=run(t,db,('--memory-only',));rec('dispatcher','poisoned_memory',r['status']=='UNKNOWN' and not r['verified_claims']);r=run(t,db);rec('dispatcher','fresh_repair',good(r,'GAUGE_SECTOR_BASIS'))
        s=sector(H,Hb);s={**s,'mode':'check','candidate':['1','0','0','0']};r=run(s,db);rec('dispatcher','nemesis',good(r,'GAUGE_POLYNOMIAL_REFUTED') and r['nemesis']['state']=='VERIFIED_COUNTEREXAMPLE');examples['dispatcher_refutation']=r
        h={'mode':'higgs','m2':'-2','lambda':'1'};r=run(h,db);rec('dispatcher','higgs',good(r,'HIGGS_POTENTIAL_MINIMUM'));examples['dispatcher_higgs']=r
        r=run(h,db,('--memory-only',));rec('dispatcher','higgs_replay',good(r,'HIGGS_POTENTIAL_MINIMUM'))
        bad=path/'bad.json';bad.write_bytes(canonical({**c,'nullity':99}));r=run(t,extra=('--audit',str(bad)));rec('dispatcher','manual_bad_audit',r['status']=='UNKNOWN')
        r=run(t,extra=('--budget','1'));rec('dispatcher','low_budget',r['status']=='UNKNOWN')
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--part',choices=('direct','integration'),required=True);a=p.parse_args();start=time.monotonic();globals()[a.part]();out={'passed':sum(r['ok'] for r in rows),'total':len(rows),'groups':dict(Counter(r['group'] for r in rows)),'seconds':time.monotonic()-start,'rows':rows,'cubic_nullities':cubic,'examples':examples};(ROOT/f'product_036_{a.part}_results.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k not in ('rows','examples','cubic_nullities')},flush=True);sys.exit(int(out['passed']!=out['total']))
