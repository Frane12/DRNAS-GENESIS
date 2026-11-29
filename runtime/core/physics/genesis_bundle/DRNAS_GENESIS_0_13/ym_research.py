"""Explicit native archive replay. Outputs are untrusted research, never proof.
Temporary working directory is not a security sandbox. Only bundled code is run.
"""
import argparse, hashlib, json, os, subprocess, sys, tempfile, time, zipfile, stat
from pathlib import Path, PurePosixPath
ROOT=Path(__file__).resolve().parent
ARCH=ROOT.parent/'research_archive'/'ym'
P=sys.executable
PLANS={
 'YM95':('DRNAS_YM95_CPP_paket.zip','YM95_cpp',[['g++','-std=c++17','-O3','ym95.cpp','-o','ym95'],['./ym95','10000','952026'],[P,'verify.py','candidates.tsv']],['candidates.tsv']),
 'YM55':('DRNAS_YM55_Yang_Mills_i_memorija.zip','YM55',[[P,'discover55.py']],['summary55.json','plaquette_convergence.csv']),
 'YM128':('DRNAS_YM128_nelokalna_gravitacija.zip','.',[[P,'run.py']],['results.json','catalog.csv','holdout.csv','curve.csv','polynomial_controls.csv']),
 'YM118':('DRNAS_YM118_ucenje_iz_pogresaka.zip','.',[[P,'run.py'],[P,'phase_transfer.py']],['summary.json','phase_summary.json','holdout_phase_averaged.csv']),
 'YM110':('DRNAS_YM110_autonomni_automat.zip','YM110',[['g++','-std=c++17','-O2','engine.cpp','-o','engine'],[P,'demo.py']],['results.json']),
 'YM127':('DRNAS_YM127_univerzalna_jezgra.zip','.',[['g++','-O2','-std=c++17','engine.cpp','-o','engine'],['./engine'],[P,'verify.py']],['verification.json','definitions.tsv','derived.tsv','ledger.tsv']),
 'YM130':('DRNAS_YM130_adaptivno_istrazivanje.zip','.',[['g++','-O3','-std=c++17','engine.cpp','-o','engine'],['./engine'],[P,'verify.py']],['summary.json','policy_trace.csv','resolved.csv','verification.csv']),
 'YM139':('DRNAS_YM139_gravitacijska_sprega.zip','YM139',[[P,'ym139.py']],['summary.json','geometry_search.csv','coupling_sweep.csv']),
}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def extract(path,dst):
 with zipfile.ZipFile(path) as z:
  infos=z.infolist()
  if len(infos)>10000 or sum(i.file_size for i in infos)>256_000_000:raise ValueError('archive size')
  seen=set()
  for i in infos:
   n=PurePosixPath(i.filename)
   if n.is_absolute() or '..' in n.parts or '\\' in i.filename or stat.S_ISLNK(i.external_attr>>16) or n in seen:raise ValueError('unsafe member')
   seen.add(n)
  z.extractall(dst)
def run(name,seconds):
 fname,sub,cmds,outputs=PLANS[name];path=ARCH/fname
 r={'module':name,'status':'UNKNOWN','physical_validation':False,'verified_claims':[],'research_only':True,'stages':[]}
 try:
  pin=json.loads((ROOT/'ym_archive_pins.json').read_text())[fname]
  if sha(path)!=pin:raise ValueError('archive digest mismatch')
  r['archive_sha256']=pin;deadline=time.monotonic()+seconds
  with tempfile.TemporaryDirectory() as tmp:
   extract(path,tmp);cwd=Path(tmp)/sub
   for f in outputs:(cwd/f).unlink(missing_ok=True)
   env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
   for cmd in cmds:
    start=time.monotonic();left=deadline-start
    if left<=0:raise subprocess.TimeoutExpired(cmd,seconds)
    with tempfile.TemporaryFile() as log:
     p=subprocess.run(cmd,cwd=cwd,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=left)
     log.seek(0);tail=log.read(32768).decode('utf-8','replace')
    r['stages'].append({'command':cmd,'returncode':p.returncode,'seconds':round(time.monotonic()-start,5),'raw_log_prefix':tail})
    if p.returncode:r['research_state']='STAGE_FAILED';return r
   r['outputs']={f:{'sha256':sha(cwd/f),'bytes':(cwd/f).stat().st_size} for f in outputs if (cwd/f).is_file()}
   r['research_state']='COMPLETED' if len(r['outputs'])==len(outputs) else 'MISSING_OUTPUT'
   for f in ('verification.json','summary.json','summary55.json','results.json'):
    if f in r['outputs'] and (cwd/f).stat().st_size<=100000:r['unverified_report']=json.loads((cwd/f).read_text())
 except subprocess.TimeoutExpired:r['research_state']='TIMEOUT'
 except (OSError,ValueError,KeyError,zipfile.BadZipFile) as exc:r['research_state']='ERROR';r['diagnostic']=str(exc)
 return r
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('module',choices=PLANS);p.add_argument('--seconds',type=float,default=90);a=p.parse_args()
 if not 0<a.seconds<=600:p.error('invalid seconds')
 r=run(a.module,a.seconds);print(json.dumps(r,indent=2,allow_nan=False));sys.exit(r.get('research_state')!='COMPLETED')
