"""Fresh-seed stronger-control and adversarial extension; frozen separately."""
import time,json,hashlib,collections
from pathlib import Path
import sympy as sp
from benchmark_proof import generate,task,x,Q
from proof_synthesis import run, square_extract
from fixed_pipeline import run as fixed
from audit_proof_synthesis import verify
from argparse import ArgumentParser
MODES=['bernstein','factor','fixed_pipeline','composed']
def generate_new():
    rows=generate(202611271442,24)
    for i in range(6):
        # Repeated irrational interior roots, exact factor square; not sample-based.
        f=(x*x-Q(i+2,10))**2*((x-Q(i+2,9))**2+Q(1,10000))
        rows.append(task('irrational-root-'+str(i),'adversarial-positive','scalar','PROVED',p=f))
        # Negative pocket deliberately much narrower than fixed grid spacing.
        f=(x-Q(i+2,9))**2-Q(1,10**12)
        rows.append(task('narrow-negative-'+str(i),'adversarial-negative','scalar','REFUTED',p=f))
    return rows

def execute(tasks):
    rows=[];summary={}
    for i,t in enumerate(tasks):
        inp={k:v for k,v in t.items() if k not in ('id','domain','expected')};row=dict(id=t['id'],domain=t['domain'],expected=t['expected'],input=inp,modes={});rows.append(row)
        for m in MODES[i%4:]+MODES[:i%4]:
            square_extract.cache_clear();start=time.perf_counter();c=fixed(inp,120,10) if m=='fixed_pipeline' else run(inp,m,120,10);c.update(seconds=time.perf_counter()-start,accepted=verify(inp,c));row['modes'][m]=c
        print(row['id'],*[f'{m}:{row["modes"][m]["status"]}/{row["modes"][m]["work"]}' for m in MODES],flush=True)
    for domain in ['ALL','main','adversarial-positive','adversarial-negative']:
        v=rows if domain=='ALL' else [r for r in rows if (not r['domain'].startswith('adversarial') if domain=='main' else r['domain']==domain)]
        summary[domain]={}
        for m in MODES:
            c=[r['modes'][m] for r in v];summary[domain][m]=dict(n=len(v),correct=sum(z['accepted'] and z['status']==r['expected'] for r,z in zip(v,c)),unknown=sum(z['status']=='UNKNOWN' for z in c),incorrect=sum(z['status']!='UNKNOWN' and (not z['accepted'] or z['status']!=r['expected']) for r,z in zip(v,c)),work=sum(z['work'] for z in c),seconds=round(sum(z['seconds'] for z in c),6))
    return dict(summary=summary,rows=rows)
if __name__=='__main__':
    p=ArgumentParser();p.add_argument('command',choices=['generate','run']);a=p.parse_args();f=Path('transfer_panel_0_12.json')
    if a.command=='generate':f.write_text(json.dumps(generate_new(),indent=2))
    else:
        result=execute(json.loads(f.read_text()));result['task_sha256']=hashlib.sha256(f.read_bytes()).hexdigest();Path('transfer_results_0_12.json').write_text(json.dumps(result,indent=2));print(json.dumps(result['summary'],indent=2))
