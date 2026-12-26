"""Bounded N96 continuation of exact rank-three accepted N48 checkpoints.
Stop at first failed gate; never resume rejected state. Artifact manifest covers all outputs.
"""
from pathlib import Path
import argparse, csv, hashlib, subprocess, sys, time, json
from fractions import Fraction
import numpy as np
p=argparse.ArgumentParser()
p.add_argument('--case',choices=['low','visc'],required=True)
p.add_argument('--dt',choices=['.0005','.00025','.000125'],required=True)
p.add_argument('--n',choices=[96,128],type=int,required=True)
p.add_argument('--horizon',choices=['.2','.5','1','2','5'],default='.2')
p.add_argument('--budget-minutes',type=int,default=125)
a=p.parse_args()
assert 1<=a.budget_minutes<=130
assert (a.case=='low' and a.n==128 and a.dt in ['.00025','.000125']) or (a.case=='visc' and a.n==96 and a.dt in ['.0005','.00025'])
here=Path(__file__).resolve().parent
anchors={'low':('rank3_48_snapshot_compressed.npz','9b5698c8fd99ce9c3b6823008382897cc62a0cd0565f277020e0c04d5128dfd8','67/116700'),'visc':('rank3_visc48_snapshot_compressed.npz','ebe62e56d276563f9be7c7f9883f43991fe521578df2d9dc0faed9e4598eb7ba','1/20')}
name,sha,nu=anchors[a.case]
checkpoint=here/'checkpoints'/name
def digest(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert digest(checkpoint)==sha
with np.load(checkpoint) as z:
    assert float(z['t'])==.05 and int(z['n'])==48 and abs(float(z['nu'])-float(Fraction(nu)))<1e-14
out=Path('brake_capture_artifacts')/(a.case+'-'+a.dt.replace('.','d'))
out.mkdir(parents=True,exist_ok=True)
deadline=time.monotonic()+60*a.budget_minutes
report={'scope':'Refined embedding from accepted N48 state t=.05; not independent initial-prefix run','case':a.case,'grid':a.n,'dt':a.dt,'nu':nu,'anchor_sha256':sha,'segments':[]}
for step,target in enumerate([.2,.5,1.,2.,5.]):
    if target>float(a.horizon)+1e-12:break
    if deadline-time.monotonic()<60:report['stop']='BUDGET';break
    tag=out/('segment_%02d'%step)
    cmd=[sys.executable,str(here/'rank3_workflow.py'),str(a.n),a.dt,str(target),nu,str(tag),str(checkpoint)]
    try:
        with open(str(tag)+'.log','w') as log:
            proc=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=max(1,deadline-time.monotonic()))
        status='COMPLETED' if proc.returncode==0 else 'FAILED'
    except subprocess.TimeoutExpired:status='BUDGET_TIMEOUT'
    csvpath=Path(str(tag)+'.csv');newck=Path(str(tag)+'_accepted.npz')
    rows=list(csv.DictReader(csvpath.open())) if csvpath.exists() else []
    accepted=[r for r in rows if r.get('gate_pass')=='True']
    failed=[r for r in rows if r.get('gate_pass')=='False']
    item={'target':target,'status':status,'accepted_last':accepted[-1] if accepted else None,'first_failed_gate':failed[0] if failed else None,'h_crossings':[[rows[i-1]['t'],row['t']] for i,row in enumerate(rows) if i and rows[i-1].get('gate_pass')=='True' and row.get('gate_pass')=='True' and float(rows[i-1]['H'])*float(row['H'])<0]}
    if newck.exists():item['checkpoint_sha256']=digest(newck)
    report['segments'].append(item)
    (out/'report.json').write_text(json.dumps(report,indent=2))
    if status!='COMPLETED' or failed or not accepted or not newck.exists() or abs(float(accepted[-1]['t'])-target)>1e-9:
        report['stop']='GATE' if failed else status
        break
    with np.load(newck) as z:assert abs(float(z['t'])-target)<1e-9 and int(z['n'])==a.n
    checkpoint=newck
else:report['stop']='TARGETS_COMPLETE'
report.setdefault('stop','REQUESTED_HORIZON_COMPLETE')
(out/'report.json').write_text(json.dumps(report,indent=2))
with (out/'SHA256SUMS').open('w') as f:
    for x in sorted(out.iterdir()):
        if x.is_file() and x.name!='SHA256SUMS' and not x.name.endswith('_tmp.npz'):f.write(digest(x)+'  '+x.name+'\n')
print(json.dumps(report))
