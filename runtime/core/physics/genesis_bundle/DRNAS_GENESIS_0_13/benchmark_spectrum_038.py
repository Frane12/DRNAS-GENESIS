"""Reproducible developmental (not blind) tests for the finite spectrum engine."""
import argparse,copy,json,random,subprocess,sys,tempfile,sqlite3,time
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
from spectrum_domain import REPS,parse
from spectrum_engine import generate
from spectrum_nemesis import challenge
from nhc_verify import check
from nhc import digest,canonical,strict_json
ROOT=Path(__file__).resolve().parent
rows=[];examples={}
def rec(group,name,ok,**meta):
    rows.append(dict(group=group,name=name,ok=bool(ok),**meta))
    if not ok:print('FAIL',group,name,flush=True)
def accept(t,c):return check('spectrum',t,c).get('accepted') is True
def mut(t,c,name,change):
    x=copy.deepcopy(c);change(x);rec('mutation',name,not accept(t,x))
def task(n=5,lim=6,**kw):
    return dict(mode='search',reps=list(REPS),charges=list(range(-lim,lim+1)),n=n,chiral=True,require_color=True,require_weak=True,require_charged=True,higgs_charge=3,**{})|kw
MAIN=task();SIX=task(6,4)
SM=[['s',6],['l',-3],['q',1],['cb',-4],['cb',2]]
EXOTIC=[['q',-1],['q',1],['cb',-4],['cb',-2],['cb',2],['cb',4]]
def assigned(t,s):return {**t,'mode':'check','spectrum':s}
# Third computation: straightforward enumeration over all catalogue-index multisets.
# Explicit field tables, no imports from either mathematical engine or auditor.
D={'s':1,'l':2,'c':3,'q':6,'cb':3,'qb':6};C={'s':0,'l':0,'c':1,'q':2,'cb':-1,'qb':-2};T={'s':0,'l':0,'c':1,'q':2,'cb':1,'qb':2};W={'s':0,'l':1,'c':0,'q':3,'cb':0,'qb':3};CONJ={'s':'s','l':'l','c':'cb','cb':'c','q':'qb','qb':'q'}
def brute(t):
    cat=[(r,z) for r in REPS if r in t['reps'] for z in sorted(t['charges'])];out=[]
    for ids in combinations_with_replacement(range(len(cat)),t['n']):
        s=[cat[i] for i in ids]
        if sum(C[r] for r,z in s) or sum(W[r] for r,z in s)%2:continue
        if sum(T[r]*z for r,z in s) or sum(W[r]*z for r,z in s) or sum(D[r]*z for r,z in s) or sum(D[r]*z**3 for r,z in s):continue
        if t['require_color'] and not any(T[r] for r,z in s):continue
        if t['require_weak'] and not any(W[r] for r,z in s):continue
        if t['require_charged'] and not any(z for r,z in s):continue
        if t['chiral'] and (('s',0) in s or any((CONJ[r],-z) in s[i+1:] for i,(r,z) in enumerate(s))):continue
        out.append([list(x) for x in s])
    return out

def direct():
    # Full 5-multiplet grid, and smaller 6-multiplet grids.
    for n in range(1,7):
        t=task(n,6 if n<=5 else 4);c=generate(t,100000,10)
        expect=[0,0,0,54,4,196][n-1];rec('main_grid',str(n),bool(c) and accept(t,c) and len(c['spectra'])==expect,count=len(c['spectra']));examples[str(n)]={'task':t,'certificate':c}
    c=examples['5']['certificate'];rec('analytic_control','SM_found',SM in [x['fields'] for x in c['spectra']]);rec('analytic_control','SM_three_couplings',all(len(x['yukawa_edges'])==3 for x in c['spectra']))
    c=examples['6']['certificate'];rec('analytic_control','alternative_found',EXOTIC in [x['fields'] for x in c['spectra']]);rec('analytic_control','coverage_6',sum(len({i for e in x['yukawa_edges'] for i in e[:2]})==6 for x in c['spectra'])==14)
    for n in (5,6):
        t=examples[str(n)]['task'];c=examples[str(n)]['certificate'];name=f'grid{n}'
        mut(t,c,name+'/hash',lambda x:x.update(task_sha256='0'*64));mut(t,c,name+'/top_text',lambda x:x.update(claim='DISCOVERED_REAL_PARTICLE'))
        mut(t,c,name+'/missing',lambda x:x['spectra'].pop());mut(t,c,name+'/duplicate',lambda x:x['spectra'].append(x['spectra'][0]));mut(t,c,name+'/reordered',lambda x:x['spectra'].reverse());mut(t,c,name+'/nested_text',lambda x:x['spectra'][0].update(claim='REAL'))
        mut(t,c,name+'/charge',lambda x:x['spectra'][0]['fields'][0].__setitem__(1,23));mut(t,c,name+'/representation',lambda x:x['spectra'][0]['fields'][0].__setitem__(0,'fake'))
        mut(t,c,name+'/boolean',lambda x:x['spectra'][0]['fields'][0].__setitem__(1,True))
        mut(t,c,name+'/false_edge',lambda x:x['spectra'][0]['yukawa_edges'].append([0,0,1]));mut(t,c,name+'/fake_empty',lambda x:x.update(spectra=[]));mut(t,c,name+'/status',lambda x:x.update(status='SPECTRUM_CERTIFIED'))
    # Independent naive brute force for randomized small domains and filters.
    rng=random.Random(38001)
    for i in range(72):
        reps=rng.sample(list(REPS),rng.randint(1,4));charges=rng.sample(list(range(-3,4)),rng.randint(1,4));n=rng.randint(1,4)
        t=task(n,reps=reps,charges=charges,chiral=bool(rng.getrandbits(1)),require_color=bool(rng.getrandbits(1)),require_weak=bool(rng.getrandbits(1)),require_charged=bool(rng.getrandbits(1)),higgs_charge=rng.randint(-3,3));c=generate(t,100000,10)
        rec('independent_brute',str(i),c is not None and accept(t,c) and [x['fields'] for x in c['spectra']]==brute(t),count=len(c['spectra']))
    # All large-grid candidates checked in assignment mode; systematically corrupt one charge.
    for n in (4,5,6):
        t=examples[str(n)]['task']
        for i,x in enumerate(examples[str(n)]['certificate']['spectra']):
            s=assigned(t,x['fields']);c=generate(s);name=f'{n}/{i}';rec('valid_assignment',name,c['status']=='SPECTRUM_CERTIFIED' and accept(s,c) and c['yukawa_edges']==x['yukawa_edges'])
            z=copy.deepcopy(x['fields']);z[0][1]+=1 if z[0][1]<max(t['charges']) else -1
            cat,_=parse(t);z.sort(key=lambda a:cat.index(tuple(a)));s=assigned(t,z);c,state,count=challenge(s)
            rec('nemesis',name,c is not None and state=='WITNESS_CANDIDATE' and accept(s,c),witness=c['witness'] if c else None)
            if c:
                mut(s,c,name+'/residual',lambda a:a['witness'].__setitem__(1,a['witness'][1]+1));mut(s,c,name+'/zero',lambda a:a['witness'].__setitem__(1,0));mut(s,c,name+'/false_pass',lambda a:(a.update(status='SPECTRUM_CERTIFIED',yukawa_edges=[]),a.pop('witness')))
    # Specific obstructions: Witten despite vanishing perturbative coefficients; pure SU3 cubic despite zero charges.
    controls=[('witten',task(1,1,chiral=False,require_color=False,require_weak=False,require_charged=False),[['l',0]],'witten'),('su3',task(1,1,chiral=False,require_color=False,require_weak=False,require_charged=False),[['c',0]],'su3_cubic'),('mass',task(2,1,require_color=False,require_weak=False,require_charged=False),[['s',-1],['s',1]],'bare_mass'),('neutral_doublet_pair',task(2,1,require_color=False,require_weak=False,require_charged=False),[['l',0],['l',0]],'bare_mass')]
    for name,t,s,k in controls:
        a=assigned(t,s);c,state,count=challenge(a);rec('analytic_control',name,c and c['witness'][0]==k and accept(a,c));examples[name]={'task':a,'certificate':c}
    for i,t in enumerate([task(7),task(6,6),task(charges=[True]),task(reps=['q','q']),task(chiral=1),task(higgs_charge=2.5),task(charges=[1,1]),task(extra='x'),assigned(MAIN,SM[::-1]),assigned(MAIN,SM[:-1])]):
        try:generate(t,100000,10);ok=False
        except (ValueError,TypeError):ok=True
        rec('invalid_input',str(i),ok)
    rec('budget','partial_enumeration_not_certified',generate(MAIN,1,10) is None)
    rec('budget','expired',generate(MAIN,100000,0) is None)

def integration():
    def run(t,db=None,extra=()):
        path=tmp/'task.json';path.write_bytes(canonical(t));args=[sys.executable,str(ROOT/'run_all.py'),'spectrum',str(path),'--seconds','10','--budget','100000','--memory-seconds','5']
        if db:args+=['--memory',str(db)]
        p=subprocess.run(args+list(extra),capture_output=True,timeout=25);return strict_json(p.stdout)
    def good(r,c):return r['status']=='PASS' and len(r['verified_claims'])==1 and r['verified_claims'][0]['claim']==c and r['physical_validation'] is False
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td);db=tmp/'memory.sqlite';claim='FINITE_SPECTRUM_SET_CERTIFIED'
        r=run(MAIN,db);rec('dispatcher','write',good(r,claim) and r['memory']['write']=='VERIFIED');examples['main_dispatch']=r
        r=run(MAIN,db,('--memory-only',));rec('dispatcher','replay',good(r,claim) and r['memory']['source']=='REPLAY')
        r=run(SIX,db,('--memory-only',));rec('dispatcher','changed_task',r['status']=='UNKNOWN')
        r=run(SIX,db);rec('dispatcher','six',good(r,claim) and len(r['verified_claims'][0]['certificate']['spectra'])==196);examples['six_dispatch']=r
        with sqlite3.connect(db) as con:
            p=strict_json(con.execute('SELECT payload FROM proofs WHERE engine=? AND task_hash=?',('spectrum',digest(MAIN))).fetchone()[0]);p['certificates'][0]['spectra'].pop();con.execute('UPDATE proofs SET payload=? WHERE engine=? AND task_hash=?',(canonical(p),'spectrum',digest(MAIN)))
        r=run(MAIN,db,('--memory-only',));rec('dispatcher','poisoned_memory',r['status']=='UNKNOWN' and not r['verified_claims'])
        r=run(MAIN,db);rec('dispatcher','repair',good(r,claim))
        s=assigned(MAIN,SM);r=run(s);rec('dispatcher','SM',good(r,'SPECTRUM_CERTIFIED'));examples['SM_dispatch']=r
        s=assigned(SIX,EXOTIC);r=run(s,db);rec('dispatcher','alternative',good(r,'SPECTRUM_CERTIFIED') and r['memory']['write']=='VERIFIED');examples['alternative_dispatch']=r
        s=assigned(MAIN,[['s',6],['l',-3],['q',1],['cb',-4],['cb',3]]);r=run(s,db);rec('dispatcher','nemesis',good(r,'SPECTRUM_REFUTED') and r['nemesis']['state']=='VERIFIED_COUNTEREXAMPLE');examples['refutation_dispatch']=r
        r=run(s,db,('--memory-only',));rec('dispatcher','refutation_replay',good(r,'SPECTRUM_REFUTED'))
        bad=tmp/'bad.json';c=generate(MAIN,100000,10);c['spectra'].pop();bad.write_bytes(canonical(c));r=run(MAIN,extra=('--audit',str(bad)));rec('dispatcher','manual_bad_audit',r['status']=='UNKNOWN')
        r=run(MAIN,extra=('--budget','1'));rec('dispatcher','low_budget',r['status']=='UNKNOWN')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--part',choices=('direct','integration'),required=True);a=p.parse_args();start=time.monotonic();globals()[a.part]();out={'passed':sum(r['ok'] for r in rows),'total':len(rows),'groups':dict(Counter(r['group'] for r in rows)),'seconds':time.monotonic()-start,'rows':rows,'examples':examples};(ROOT/f'spectrum_038_{a.part}_results.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k not in ('rows','examples')},flush=True);sys.exit(int(out['passed']!=out['total']))
