"""Deterministic development tests for fixed-content one-loop RG."""
import argparse,copy,json,subprocess,sys,tempfile,sqlite3,time
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
from nhc import digest,canonical,strict_json
from nhc_verify import check
from rg_engine import generate
from rg_nemesis import challenge
from audit_spectrum import verify as verify_spectrum
from mass_engine import generate as mass_generate
ROOT=Path(__file__).resolve().parent
records=[];summaries={};examples={}
def rec(group,name,ok,**meta):
    records.append(dict(group=group,name=name,ok=bool(ok),**meta))
    if not ok:print('FAIL',group,name,flush=True)
def accept(t,c):return check('rg',t,c).get('accepted') is True
def mut(t,c,name,fn):
    z=copy.deepcopy(c);fn(z);rec('mutation',name,not accept(t,z))
def read(n):return json.loads((ROOT/n).read_text())
def task(s,n=1,**kw):return dict(spectrum_task=s,copies=n,inverse_alpha0=[98,30,8],tau_end=5,inverse_floor=5,require='analysis')|kw

def trace_reference(t):
    # Third route: trace actual diagonal fundamental generator eigenvalues over multiplet states.
    s=t['spectrum_task'];h=s['higgs_charge'];n=t['copies'];sy=F(0);s2=F(0);s3=F(0)
    for r,z in s['spectrum']:
        col=[F(1,2),-F(1,2),F(0)] if r in ('q','qb','c','cb') else [F(0)]
        weak=[F(1,2),-F(1,2)] if r in ('q','qb','l') else [F(0)]
        for a in col:
            for b in weak:sy+=F(z,2*h)**2;s2+=b*b;s3+=a*a
    return [F(2,3)*n*sy+F(1,6),-F(22,3)+F(2,3)*n*s2+F(1,6),-11+F(2,3)*n*s3]

def direct():
    a=read('spectrum_038_direct_results.json')['examples']
    for k in ('4','5','6'):
        x=a[k];s=x['task'];cert=x['certificate'];rec('upstream_spectrum',k,verify_spectrum(s,cert))
        for n in (1,3,6,12):
            counts=Counter();profiles=Counter();full_profiles=[]
            for i,z in enumerate(cert['spectra']):
                st={**s,'mode':'check','spectrum':z['fields']};t=task(st,n);name=f'{k}/{n}/{i}';c=generate(t)
                rec('beta_and_flow',name,c is not None and accept(t,c) and list(map(F,c['betas']))==trace_reference(t))
                b=list(map(F,c['betas']));end=list(map(F,c['inverse_end_formal']));af=all(c['asymptotically_free'][1:]);ok=all(c['window_ok']);counts['total']+=1;counts['af']+=af;counts['window']+=ok;counts['both']+=af and ok;profiles[tuple(c['betas'])]+=1
                if k=='6':
                    m=mass_generate(dict(mode='generic',spectrum_task=st,m2=-2,**{'lambda':1},require_full_mass=False))
                    if m['generic_massless']==0 and check('mass',dict(mode='generic',spectrum_task=st,m2=-2,**{'lambda':1},require_full_mass=False),m)['accepted']:
                        full_profiles.append(dict(fields=z['fields'],betas=c['betas'],inverse_end_formal=c['inverse_end_formal'],af=af,window=ok,floor_tau=c['floor_tau'],landau_tau=c['landau_tau']))
                tr=t|{'require':'both'};cr=generate(tr);w,state,_=challenge(tr)
                rec('requirements',name,accept(tr,cr) and ((af and ok and cr['status']=='RG_ONE_LOOP_CERTIFIED') or (not(af and ok) and cr['status']=='RG_REQUIREMENT_REFUTED')))
                rec('nemesis',name,(af and ok and w is None and state=='NO_WITNESS') or (not(af and ok) and w is not None and state=='WITNESS_CANDIDATE' and accept(tr,w)),obstructed=bool(w))
                mut(t,c,name+'/beta',lambda p:p['betas'].__setitem__(0,str(b[0]+1)))
                mut(t,c,name+'/endpoint',lambda p:p['inverse_end_formal'].__setitem__(0,str(end[0]+1)))
                mut(t,c,name+'/af',lambda p:p['asymptotically_free'].__setitem__(1,not p['asymptotically_free'][1]))
                mut(t,c,name+'/window',lambda p:p['window_ok'].__setitem__(0,not p['window_ok'][0]))
                mut(t,c,name+'/pole',lambda p:p['landau_tau'].__setitem__(0,None))
                if w:mut(tr,w,name+'/witness',lambda p:p.update(value=str(F(p['value'])+1)))
            summaries[f'{k}/{n}']=dict(counts,distinct_beta_profiles=len(profiles),full_mass_candidates=full_profiles)
    # Exhaust every allowed copy count for the four full-mass spectrum assignments.
    full_limits=[]
    a6=a['6']['task']
    for i,entry in enumerate(summaries['6/3']['full_mass_candidates']):
        st={**a6,'mode':'check','spectrum':entry['fields']};ok=[];af=[];vals=[]
        for n in range(1,13):
            t=task(st,n);c=generate(t);rec('copy_boundary',f'{i}/{n}',accept(t,c) and list(map(F,c['betas']))==trace_reference(t))
            if all(c['asymptotically_free'][1:]):af.append(n)
            if all(c['asymptotically_free'][1:]) and all(c['window_ok']):ok.append(n)
            vals.append({'copies':n,'betas':c['betas'],'window_ok':c['window_ok'],'af':c['asymptotically_free']})
        rec('analytic',f'full_mass_copy_limit/{i}',af==[1,2,3] and ok==[1,2,3])
        full_limits.append(dict(fields=entry['fields'],af_copies=af,both_copies=ok,values=vals))
    summaries['full_mass_copy_limits']=full_limits
    sm=read('example_rg_sm.json');c=generate(sm);rec('analytic','SM_three_generation',c['betas']==['41/6','-19/6','-7'] and accept(sm,c));examples['sm']=dict(task=sm,certificate=c)
    sm1=task(sm['spectrum_task']);c=generate(sm1);rec('analytic','SM_one_generation',accept(sm1,c) and c['betas']==['43/18','-35/6','-29/3']);examples['sm1']=c
    s=copy.deepcopy(sm['spectrum_task']);s['charges']=[2*z for z in s['charges']];s['higgs_charge']*=2;s['spectrum']=[[r,2*z] for r,z in s['spectrum']]
    tt=sm|{'spectrum_task':s};c=generate(tt);rec('analytic','charge_normalization',accept(tt,c) and c['betas']==examples['sm']['certificate']['betas'] and not accept(tt,examples['sm']['certificate']))
    t=sm|{'inverse_alpha0':[98,30,8],'inverse_floor':5,'tau_end':'558/41','require':'window'};c=generate(t);rec('analytic','floor_equal',accept(t,c) and c['status']=='RG_ONE_LOOP_CERTIFIED' and c['inverse_end_formal'][0]=='5')
    t=t|{'tau_end':'559/41'};c=generate(t);rec('analytic','floor_exceeded',accept(t,c) and c['status']=='RG_REQUIREMENT_REFUTED');examples['floor_failure']=dict(task=t,certificate=c)
    t=sm|{'tau_end':'588/41'};c=generate(t);rec('analytic','formal_pole',accept(t,c) and c['inverse_end_formal'][0]=='0' and not c['window_ok'][0]);examples['pole']=c
    t=sm|{'copies':6,'require':'af'};c=generate(t);rec('analytic','AF_loss',accept(t,c) and c['criterion']=='AF' and c['group']==1);examples['af_failure']=dict(task=t,certificate=c)
    c=generate(sm);mut(sm,c,'hash',lambda p:p.update(task_sha256='0'*64));mut(sm,c,'nested',lambda p:p['betas'].__setitem__(0,{'value':'41/6','claim':'PHYSICAL_PROOF'}));mut(sm,c,'extra',lambda p:p.update(claim='PHYSICAL_PROOF'));mut(sm,c,'bool_as_int',lambda p:p['asymptotically_free'].__setitem__(0,0));mut(sm,c,'floor_tau',lambda p:p['floor_tau'].__setitem__(0,'1'));mut(sm,c,'length',lambda p:p['betas'].pop());mut(sm,c,'none',lambda p:p['landau_tau'].__setitem__(1,'1'))
    for i,t in enumerate([sm|{'copies':0},sm|{'copies':True},sm|{'copies':13},sm|{'tau_end':-1},sm|{'inverse_floor':99},sm|{'inverse_alpha0':[98,30,False]},sm|{'spectrum_task':sm['spectrum_task']|{'higgs_charge':0}},sm|{'spectrum_task':read('example_spectrum_bad.json')},sm|{'require':'empirical'},sm|{'extra':0},sm|{'tau_end':'1/0'}]):
        try:ok=generate(t) is None
        except (ValueError,TypeError,ArithmeticError):ok=True
        rec('invalid',str(i),ok)
    rec('budget','zero_time',generate(sm,2000,0) is None);rec('budget','too_small',generate(sm,1,20) is None)

def integration():
    t=read('example_rg_sm.json');bad=t|{'copies':6,'require':'af'}
    with tempfile.TemporaryDirectory() as d:
        td=Path(d);db=td/'proof.sqlite';p=td/'task.json';cert=td/'cert.json'
        def run(t,extra=(),memory=True):
            p.write_bytes(canonical(t));args=[sys.executable,str(ROOT/'run_all.py'),'rg',str(p),'--seconds','8','--memory-seconds','4']
            if memory:args+=['--memory',str(db)]
            out=subprocess.run(args+list(extra),capture_output=True,timeout=20);return strict_json(out.stdout)
        def good(r,claim):return r['status']=='PASS' and r['physical_validation'] is False and len(r['verified_claims'])==1 and r['verified_claims'][0]['claim']==claim
        r=run(t);rec('dispatcher','fresh',good(r,'RG_ONE_LOOP_CERTIFIED') and r['memory']['write']=='VERIFIED');examples['fresh']=r
        r=run(t,('--memory-only',));rec('dispatcher','replay',good(r,'RG_ONE_LOOP_CERTIFIED') and r['memory']['source']=='REPLAY')
        r=run(t|{'tau_end':6},('--memory-only',));rec('dispatcher','changed_task',r['status']=='UNKNOWN')
        r=run(bad);rec('dispatcher','nemesis',good(r,'RG_REQUIREMENT_REFUTED') and r['nemesis']['state']=='VERIFIED_COUNTEREXAMPLE');examples['nemesis']=r
        r=run(bad,('--nemesis-seconds','0'),False);rec('dispatcher','generator_obstruction',good(r,'RG_REQUIREMENT_REFUTED'))
        c=generate(t);cert.write_bytes(canonical(c));r=run(t,('--audit',str(cert)),False);rec('dispatcher','audit',good(r,'RG_ONE_LOOP_CERTIFIED'))
        c['betas'][0]='0';cert.write_bytes(canonical(c));r=run(t,('--audit',str(cert)),False);rec('dispatcher','mutated_audit',r['status']=='UNKNOWN')
        with sqlite3.connect(db) as con:
            from memory_firewall import VERSION
            blob=canonical({'version':VERSION,'engine':'rg','task_sha256':digest(t),'certificates':[c]})
            q=con.execute('UPDATE proofs SET payload=? WHERE engine=? AND task_hash=?',(blob,'rg',digest(t)))
            rec('dispatcher','poison_injected',q.rowcount==1)
        r=run(t,('--memory-only',));rec('dispatcher','poisoned_memory',r['status']=='UNKNOWN');r=run(t);rec('dispatcher','repaired',good(r,'RG_ONE_LOOP_CERTIFIED'))
        r=run(t,('--budget','1','--nemesis-seconds','0'),False);rec('dispatcher','small_budget',r['status']=='UNKNOWN')
        r=run(t|{'copies':0},(),False);rec('dispatcher','invalid',r['status']=='UNKNOWN')

def main():
    p=argparse.ArgumentParser();p.add_argument('--part',choices=('direct','integration'),required=True);a=p.parse_args();start=time.monotonic();globals()[a.part]();groups={k:{'passed':sum(x['ok'] for x in records if x['group']==k),'total':sum(x['group']==k for x in records)} for k in sorted({x['group'] for x in records})};result=dict(passed=sum(x['ok'] for x in records),total=len(records),groups=groups,seconds=time.monotonic()-start,summaries=summaries,examples=examples,rows=records);(ROOT/f'rg_040_{a.part}_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:result[k] for k in ('passed','total','groups','seconds')},indent=2));return int(result['passed']!=result['total'])
if __name__=='__main__':raise SystemExit(main())
