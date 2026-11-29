"""Compare with stronger known exact decision tactic, including new tiny negative pockets."""
import json,random,time,hashlib,copy
from pathlib import Path
from benchmark_proof import task,x,Q
from proof_synthesis import run as composed,square_extract
from fixed_pipeline import run as fixed
from sturm_control import run as sturm
from audit_sturm import verify as audit_sturm
from audit_proof_synthesis import verify

def generate():
    rng=random.Random(202611271443);rows=[]
    for i in range(18):
        r=Q(rng.randrange(11,85),101);eps=Q(1,10**rng.randrange(9,15));kind=i%3
        g=x-r if kind==0 else x*x-r if kind==1 else x**3-r
        for sign in (1,-1):
            p=g*g+sign*eps
            # Repeated external factor adds algebraic structure without changing sign.
            if i%2:p*=x*(1-x)
            rows.append(task(f'critical-{i:02d}-{sign}','critical', 'scalar','PROVED' if sign>0 else 'REFUTED',p=p))
    return rows

def execute():
    # Replay previous 90 cases under reference, not a new blind test.
    old=json.load(open('transfer_panel_0_12.json'));new=json.load(open('sturm_panel_0_12.json'));rows=[]
    for group,ts in [('replay',old),('fresh',new)]:
        for i,t in enumerate(ts):
            inp={k:v for k,v in t.items() if k not in ('domain','id','expected')};r=dict(id=t['id'],group=group,expected=t['expected'],input=inp,modes={});rows.append(r)
            for m,fn,audit in [('composed',lambda t:composed(t,'composed',120,10),verify),('fixed',fixed,verify),('sturm',sturm,audit_sturm)]:
                square_extract.cache_clear();start=time.perf_counter();c=fn(inp);c.update(accepted=audit(inp,c),seconds=time.perf_counter()-start);r['modes'][m]=c
            print(group,r['id'],*[m+':'+z['status'] for m,z in r['modes'].items()],flush=True)
    summary={}
    for group in ['replay','fresh']:
        r=[v for v in rows if v['group']==group];summary[group]={}
        for m in ['composed','fixed','sturm']:
            z=[v['modes'][m] for v in r];summary[group][m]=dict(n=len(z),correct=sum(v['accepted'] and v['status']==row['expected'] for v,row in zip(z,r)),unknown=sum(v['status']=='UNKNOWN' for v in z),incorrect=sum(v['status']!='UNKNOWN' and (not v['accepted'] or v['status']!=row['expected']) for v,row in zip(z,r)),seconds=round(sum(v['seconds'] for v in z),6))
    controls=[];r=next(v for v in rows if v['modes']['sturm']['status']=='PROVED');c=r['modes']['sturm']
    for field,val in [('residual',['-1']),('square',['999']),('left',64),('minor',99)]:
        b=copy.deepcopy(c);b['rows'][0][field]=val;controls.append(dict(field=field,rejected=not audit_sturm(r['input'],b)))
    # Exact same identity but a residual with interior roots must not pass.
    from fractions import Fraction as F
    t={'kind':'scalar','interval':['0','1'],'p':['3/16','-1','1']};c=dict(status='PROVED',task_sha256=hashlib.sha256(json.dumps(t,sort_keys=True,separators=(',',':')).encode()).hexdigest(),rows=[dict(minor=0,status='PROVED',square=['1'],left=0,right=0,residual=t['p'])]);controls.append(dict(field='interior sign change despite positive endpoints',rejected=not audit_sturm(t,c)))
    result=dict(summary=summary,controls=controls,rows=rows);Path('sturm_results_0_12.json').write_text(json.dumps(result,indent=2));print(json.dumps(summary,indent=2),controls)
if __name__=='__main__':
    import sys
    if sys.argv[1]=='generate':Path('sturm_panel_0_12.json').write_text(json.dumps(generate(),indent=2))
    else:execute()
