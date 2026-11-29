"""Development checks for RG2 certificate, adversarial mutations and dispatcher memory."""
import argparse,copy,json,subprocess,sys,tempfile,sqlite3,time
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import Counter
from nhc import digest,canonical,strict_json
from nhc_verify import check
from rg2_engine import generate
from rg2_nemesis import challenge
from rg2_experiment import inputs,task,load
from mass_engine import generate as mass
from audit_mass import verify as verify_mass
from audit_spectrum import verify as verify_spectrum
ROOT=Path(__file__).resolve().parent
records=[];summaries={};examples={}
def rec(group,name,ok):
    records.append(dict(group=group,name=name,ok=bool(ok)))
    if not ok:print('FAIL',group,name,flush=True)
def accepted(t,c):return c is not None and check('rg2',t,c).get('accepted') is True
def mutate(t,c,name,fn):
    q=copy.deepcopy(c);fn(q);rec('mutation',name,not accepted(t,q))
def direct():
    a=load('spectrum_038_direct_results.json')['examples']
    for k in ('4','5','6'):
        s=a[k]['task'];ct=a[k]['certificate'];rec('upstream',k,verify_spectrum(s,ct))
        for i,v in enumerate(ct['spectra']):
            st=s|{'mode':'check','spectrum':v['fields']};mt=dict(mode='generic',spectrum_task=st,m2=-2,**{'lambda':1},require_full_mass=False);m=mass(mt);assert verify_mass(mt,m)
            p=sorted([[u[0],j] for block in m['blocks'] for u,j in zip(block['rows'],block['columns'])]);
            for n in (1,3,6,12):
                t=task(st,p,n);c=generate(t);name=f'{k}/{i}/{n}';rec('exact',name,accepted(t,c))
                # Independently enumerate every corner of affine box (not just extrema formula).
                b=list(map(F,c['b']));B=[list(map(F,r)) for r in c['B']];D=[list(map(F,r)) for r in c['D']];eps=F(t['epsilon']);vals=[[],[],[]]
                for pt in product((F(0),eps),repeat=3+len(D)):
                    for j in range(3):vals[j].append(b[j]+sum(x*y for x,y in zip(B[j],pt[:3]))-sum(d[j]*z for d,z in zip(D,pt[3:])))
                rec('corner',name,c['bounds']==[[str(min(x)),str(max(x))] for x in vals])
                mutate(t,c,name+'/b',lambda z:z['b'].__setitem__(0,'0'))
                mutate(t,c,name+'/B',lambda z:z['B'][1].__setitem__(2,str(B[1][2]+1)))
                mutate(t,c,name+'/bound',lambda z:z['bounds'][1].__setitem__(1,str(F(z['bounds'][1][1])+1)))
                mutate(t,c,name+'/extra',lambda z:z.update(physical_claim='PROVEN'))
                if D:mutate(t,c,name+'/D',lambda z:z['D'][0].__setitem__(0,str(D[0][0]+1)))
                if n==3:mutate(t,c,name+'/nested',lambda z:z['B'][0].__setitem__(0,{'value':z['B'][0][0],'claim':'PROVEN'}))
    for name,s,p in inputs():
        vals=[]
        for n in range(1,7):
            t=task(s,p,n);c=generate(t);tr=t|{'require':'negative_su2'};cr=generate(tr);bounds=c['bounds'];w,state,_=challenge(tr)
            if F(bounds[1][1])<0:rec('sign',f'{name}/{n}',accepted(tr,cr) and cr['status']=='RG2_COEFFICIENTS_CERTIFIED' and w is None)
            else:rec('sign',f'{name}/{n}',accepted(tr,w) and w['status']=='RG2_SIGN_REFUTED')
            fixed=t|{'require':'nonzero_y_fixed_point'};fc=generate(fixed);rec('fixed_point',f'{name}/{n}',accepted(fixed,fc) and fc['status']=='RG2_HYPERCHARGE_FIXED_POINT_EXCLUDED');mutate(fixed,fc,name+'/lower',lambda z:z.update(lower=str(F(z['lower'])+1)))
            vals.append(dict(copies=n,certificate=c,hypercharge_fixed_point=fc,nemesis=w))
        summaries[name]=vals
    name,s,p=inputs()[0];t=task(s,p,3);c=generate(t);rec('SM_reference','b/B/D',c['b']==['41/6','-19/6','-7'] and c['B']==[['199/18','9/2','44/3'],['3/2','35/6','12'],['11/6','9/2','-26']] and c['D']==[['15/2','3/2','0'],['17/2','9/2','6'],['5/2','9/2','6']]);
    for name,s,p in inputs()[1:]:
        c3=generate(task(s,p,3));c4=generate(task(s,p,4));rec('copy_limit',name,F(c3['bounds'][1][1])<0<F(c4['bounds'][1][0]))
    for i,z in enumerate([t|{'epsilon':0},t|{'copies':True},t|{'pairs':[[1,0],[1,0]]},t|{'pairs':[[0,1]]},t|{'epsilon':'1/0'},t|{'require':'physical'},t|{'pairs':[[2,3],[2,3]]}]):
        try:ok=generate(z) is None
        except (ValueError,TypeError,ArithmeticError):ok=True
        rec('invalid',str(i),ok)
    rec('budget','low',generate(t,budget=1) is None)
    rec('budget','zero',generate(t,seconds=0) is None)
    examples['sm']=t;examples['alternative_four']=task(inputs()[1][1],inputs()[1][2],4,require='negative_su2')
    for k,t in examples.items():(ROOT/f'example_rg2_{k}.json').write_text(json.dumps(t,indent=2)+'\n')
def integration():
    t=load('example_rg2_sm.json');bad=load('example_rg2_alternative_four.json')
    with tempfile.TemporaryDirectory() as d:
        td=Path(d);db=td/'proof.sqlite';p=td/'task.json';cert=td/'cert.json'
        def run(t,extra=(),memory=True):
            p.write_bytes(canonical(t));args=[sys.executable,str(ROOT/'run_all.py'),'rg2',str(p),'--seconds','8','--memory-seconds','4']
            if memory:args+=['--memory',str(db)]
            return strict_json(subprocess.run(args+list(extra),capture_output=True,timeout=20).stdout)
        def good(r,c):return r['status']=='PASS' and r['physical_validation'] is False and len(r['verified_claims'])==1 and r['verified_claims'][0]['claim']==c
        r=run(t);rec('dispatcher','fresh',good(r,'RG2_COEFFICIENTS_CERTIFIED') and r['memory']['write']=='VERIFIED')
        r=run(t,('--memory-only',));rec('dispatcher','replay',good(r,'RG2_COEFFICIENTS_CERTIFIED') and r['memory']['source']=='REPLAY')
        r=run(t|{'copies':4},('--memory-only',));rec('dispatcher','changed',r['status']=='UNKNOWN')
        r=run(bad);rec('dispatcher','nemesis',good(r,'RG2_SIGN_REFUTED') and r['nemesis']['state']=='VERIFIED_COUNTEREXAMPLE')
        r=run(t|{'require':'nonzero_y_fixed_point'});rec('dispatcher','fixed',good(r,'RG2_HYPERCHARGE_FIXED_POINT_EXCLUDED'))
        c=generate(t);cert.write_bytes(canonical(c));r=run(t,('--audit',str(cert)),False);rec('dispatcher','audit',good(r,'RG2_COEFFICIENTS_CERTIFIED'))
        c['B'][0][0]='0';cert.write_bytes(canonical(c));r=run(t,('--audit',str(cert)),False);rec('dispatcher','fake',r['status']=='UNKNOWN')
        with sqlite3.connect(db) as con:
            from memory_firewall import VERSION
            q=con.execute('UPDATE proofs SET payload=? WHERE engine=? AND task_hash=?',(canonical({'version':VERSION,'engine':'rg2','task_sha256':digest(t),'certificates':[c]}),'rg2',digest(t)))
            rec('dispatcher','poison',q.rowcount==1)
        rec('dispatcher','reject_poison',run(t,('--memory-only',))['status']=='UNKNOWN');rec('dispatcher','recover',good(run(t),'RG2_COEFFICIENTS_CERTIFIED'))
        rec('dispatcher','small_budget',run(t,('--budget','1','--nemesis-seconds','0'),False)['status']=='UNKNOWN')
        rec('dispatcher','invalid',run(t|{'copies':0},(),False)['status']=='UNKNOWN')
def main():
    p=argparse.ArgumentParser();p.add_argument('--part',choices=('direct','integration'),required=True);a=p.parse_args();start=time.monotonic();globals()[a.part]();groups={k:{'passed':sum(r['ok'] for r in records if r['group']==k),'total':sum(r['group']==k for r in records)} for k in sorted({r['group'] for r in records})};result=dict(passed=sum(r['ok'] for r in records),total=len(records),groups=groups,seconds=time.monotonic()-start,summaries=summaries,records=records);(ROOT/f'rg2_041_{a.part}_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:result[k] for k in ('passed','total','groups','seconds')},indent=2));return int(result['passed']!=result['total'])
if __name__=='__main__':raise SystemExit(main())
