"""Exact-source-artifact N192 refinement continuation. No rerun or unaccepted restart."""
from pathlib import Path
import argparse, csv, hashlib, subprocess, sys, time, json, zipfile, os, resource
from fractions import Fraction
import numpy as np
LANES={
'low-primary':(17755858329,'83b9b591a3227996ec16d1af90c308b80c056991036211ecc8ecb10606e19451','low-d00025','e2aa0a369ebdd03b9a9aed029af63ab2cf96e0a1c65bd7c36ef583636c1f38d5','67/116700','.00025',128),
'low-half':(17755867749,'057d35056903da3570441502883b7376585f58f2a3c6f6c2bf9162bb4424ebb6','low-d000125','9ff59e5d03b1d9bf0a9139f12441e9ecd361bec1fba30a316634019347dce4f9','67/116700','.000125',128),
'visc-primary':(17755538869,'93077be1631f83c15a11770181f8d8d7ad79d841dca5f64fac7b4715791d1820','visc-d0005','4ffb6b25cf71da2a62e75a831d559d0ab11e5b95e687d701433bbe4be8d7596d','1/20','.00025',96),
'visc-half':(17756418944,'5b2461e5bec15c3968bdb08923507af66768a5e5c85fbe674a85b43207a954de','visc-d00025','aeb9ae7d475081a187eda74941ed41f47fb0d9cfc5a73c309465bc24aa21c401','1/20','.000125',96),
}
p=argparse.ArgumentParser()
p.add_argument('--lane',choices=LANES,required=True)
p.add_argument('--zip',required=True)
p.add_argument('--budget-minutes',type=int,default=125)
a=p.parse_args()
assert 1<=a.budget_minutes<=130
artifact,zsha,sub,cksha,nu,dt,oldn=LANES[a.lane]
here=Path(__file__).resolve().parent
def digest(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
archive=Path(a.zip)
assert digest(archive)==zsha, 'ZIP SHA mismatch'
src=Path('source_artifact')/a.lane;src.mkdir(parents=True,exist_ok=True)
with zipfile.ZipFile(archive) as z:
    for name in z.namelist():
        target=(src/name).resolve()
        assert target.is_relative_to(src.resolve()), 'unsafe ZIP path'
    z.extractall(src)
folder=src/sub
manifest=folder/'SHA256SUMS'
assert manifest.exists()
for line in manifest.read_text().splitlines():
    sha,name=line.split(None,1);name=name.strip()
    target=(folder/name).resolve()
    assert target.is_relative_to(folder.resolve()) and target.is_file()
    assert digest(target)==sha, ('manifest mismatch',name)
checkpoint=folder/'segment_00_accepted.npz'
assert digest(checkpoint)==cksha
oldreport=json.loads((folder/'report.json').read_text())
assert oldreport.get('stop')=='GATE'
segment=oldreport['segments'][0]
assert segment['checkpoint_sha256']==cksha
assert float(segment['accepted_last']['t'])==.08 and segment['accepted_last']['gate_pass']=='True'
assert float(segment['first_failed_gate']['t'])>.08
with np.load(checkpoint) as z:
    assert float(z['t'])==.08 and int(z['n'])==oldn and abs(float(z['nu'])-float(Fraction(nu)))<1e-14
    assert np.isfinite(z['u']).all()
out=Path('n192_artifacts')/a.lane;out.mkdir(parents=True,exist_ok=True)
report={'scope':'N192 embedding of exact last accepted .08 checkpoint from matched lane; no t0 rerun','source_run':51557201054,'artifact_id':artifact,'artifact_zip_sha256':zsha,'anchor_sha256':cksha,'anchor_n':oldn,'anchor_t':.08,'nu':nu,'dt':dt,'lane':a.lane,'segments':[]}
# Conservative available memory check (local one-step smoke peaked 3.53 GiB RSS). 192^3 stages, padded 256^3 diagnostics;
# sequential scalar FFTs avoid 9-component gradient/Hessian arrays.
def available_bytes():
    vals=[]
    try:
        for l in Path('/proc/meminfo').read_text().splitlines():
            if l.startswith('MemAvailable:'):vals.append(int(l.split()[1])*1024)
    except OSError:pass
    for maxpath,curpath in [('/sys/fs/cgroup/memory.max','/sys/fs/cgroup/memory.current'),('/sys/fs/cgroup/memory/memory.limit_in_bytes','/sys/fs/cgroup/memory/memory.usage_in_bytes')]:
        try:
            m=Path(maxpath).read_text().strip();c=Path(curpath).read_text().strip()
            if m!='max':vals.append(int(m)-int(c))
        except (OSError,ValueError):pass
    return min(vals) if vals else None
mem=available_bytes();report['available_memory_bytes']=mem
# Prevent an unbounded allocation on a smaller runner. If this gate fails,
# archive the precise obstacle, don't silently lower grid or drop diagnostics.
if mem is not None and mem<5*1024**3:
    report['stop']='MEMORY_PREFLIGHT_GATE'
else:
    deadline=time.monotonic()+60*a.budget_minutes
    for step,target in enumerate([.10,.15,.20]):
        if deadline-time.monotonic()<60:report['stop']='BUDGET';break
        tag=out/('segment_%02d'%step)
        cmd=[sys.executable,str(here/'rank3_lean192.py'),'192',dt,str(target),nu,str(tag),str(checkpoint)]
        try:
            with open(str(tag)+'.log','w') as log:
                proc=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=max(1,deadline-time.monotonic()))
            status='COMPLETED' if proc.returncode==0 else 'FAILED_'+str(proc.returncode)
        except subprocess.TimeoutExpired:status='BUDGET_TIMEOUT'
        csvpath=Path(str(tag)+'.csv');newck=Path(str(tag)+'_accepted.npz')
        rows=list(csv.DictReader(csvpath.open())) if csvpath.exists() else []
        accepted=[r for r in rows if r.get('gate_pass')=='True'];failed=[r for r in rows if r.get('gate_pass')=='False']
        item={'target':target,'status':status,'accepted_last':accepted[-1] if accepted else None,'first_failed_gate':failed[0] if failed else None,'h_crossings':[[rows[i-1]['t'],row['t']] for i,row in enumerate(rows) if i and rows[i-1].get('gate_pass')=='True' and row.get('gate_pass')=='True' and float(rows[i-1]['H'])*float(row['H'])<0]}
        if newck.exists():item['checkpoint_sha256']=digest(newck)
        report['segments'].append(item)
        (out/'report.json').write_text(json.dumps(report,indent=2))
        if status!='COMPLETED' or failed or not accepted or not newck.exists() or abs(float(accepted[-1]['t'])-target)>1e-9:
            report['stop']='GATE' if failed else status
            break
        with np.load(newck) as z:assert abs(float(z['t'])-target)<1e-9 and int(z['n'])==192
        checkpoint=newck
    else:report['stop']='TARGETS_COMPLETE'
report.setdefault('stop','REQUESTED_HORIZON_COMPLETE')
(out/'report.json').write_text(json.dumps(report,indent=2))
with (out/'SHA256SUMS').open('w') as f:
    for x in sorted(out.iterdir()):
        if x.is_file() and x.name!='SHA256SUMS' and not x.name.endswith('_tmp.npz'):f.write(digest(x)+'  '+x.name+'\n')
print(json.dumps(report))
