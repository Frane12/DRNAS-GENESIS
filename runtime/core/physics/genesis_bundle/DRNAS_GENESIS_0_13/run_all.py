"""GENESIS 0.41.1 NHC-gated offline dispatcher. Raw engine entry points are research-only."""
import argparse,json,sys,subprocess,tempfile,time
from pathlib import Path
from run_all_research_raw import ENGINES
from memory_firewall import MemoryFirewall
from nemesis import challenge
from nhc import ROOT,strict_json,canonical,assess,candidates,unknown,SUPPORTED

def main():
 p=argparse.ArgumentParser(description='GENESIS 0.41.1 / NHC publication gate');p.add_argument('engine',choices=ENGINES);p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);p.add_argument('--audit');p.add_argument('--memory',help='NHC SQLite proof memory');p.add_argument('--memory-only',action='store_true');p.add_argument('--memory-seconds',type=float,default=10,help='additional budget per memory verification');p.add_argument('--nemesis-seconds',type=float,default=1,help='extra bounded exact witness search; 0 disables');p.add_argument('--adaptive',action='store_true',help='bounded adaptive portfolio for reasoning/nonnegative');a=p.parse_args()
 if not 0<=a.nemesis_seconds<=60 or not 0<a.seconds<=600 or not 1<=a.budget<=100000 or not 0<a.memory_seconds<=600:p.error('invalid budget')
 if a.adaptive and (a.engine not in ('reasoning','invariant','noether','gauge','nonabelian') or a.audit or a.memory_only):p.error('--adaptive requires reasoning or invariant and excludes --audit/--memory-only')
 if a.memory_only and (not a.memory or a.audit):p.error('--memory-only requires --memory and excludes --audit')
 if a.memory and Path(a.memory).resolve() in {Path(a.task).resolve(),Path(a.audit).resolve() if a.audit else None}:p.error('memory aliases input')
 try:
  path=Path(a.task)
  if path.stat().st_size>2_000_000:raise ValueError('oversized task')
  t=strict_json(path.read_bytes())
  if not isinstance(t,dict):raise ValueError('task object required')
  memory=MemoryFirewall(a.memory) if a.memory else None
  if a.engine=='invariant' and not a.audit and not a.memory_only:
   from invariant_adaptive import run
   r=run(t,a.seconds,a.budget,memory,a.nemesis_seconds)
   print(json.dumps(r,indent=2,allow_nan=False));return 0
  if a.engine=='nonabelian' and not a.audit and not a.memory_only:
   from nonabelian_adaptive import run
   r=run(t,a.seconds,a.budget,memory,a.nemesis_seconds)
   print(json.dumps(r,indent=2,allow_nan=False));return 0
  if a.engine=='gauge' and not a.audit and not a.memory_only:
   from gauge_adaptive import run
   r=run(t,a.seconds,a.budget,memory,a.nemesis_seconds)
   print(json.dumps(r,indent=2,allow_nan=False));return 0
  if a.engine=='noether' and not a.audit and not a.memory_only:
   from noether_adaptive import run
   r=run(t,a.seconds,a.budget,memory,a.nemesis_seconds)
   print(json.dumps(r,indent=2,allow_nan=False));return 0
  if a.adaptive:
   from adaptive_research import run
   r=run(t,a.seconds,a.budget,memory,a.nemesis_seconds)
   if memory and r['status']=='PASS':
    saved=memory.remember(a.engine,t,r,a.memory_seconds)
    r['memory']={'source':'ADAPTIVE','write':'VERIFIED' if saved['status']=='PASS' else 'NOT_STORED'}
   print(json.dumps(r,indent=2,allow_nan=False));return 0
  cached=memory.replay(a.engine,t,a.memory_seconds) if memory and not a.audit else None
  start=time.monotonic()
  nstate='DISABLED';ncount=0;nr=None
  if a.nemesis_seconds and not a.audit and not a.memory_only:
   witness,nstate,ncount=challenge(a.engine,t,a.nemesis_seconds,min(a.budget,4096))
   if witness:
    nr=assess(a.engine,t,[witness],a.seconds)
    nstate='VERIFIED_COUNTEREXAMPLE' if nr['status']=='PASS' else 'UNVERIFIED_CANDIDATE'
    if nr['status']!='PASS':nr=None
  start=time.monotonic()
  if a.engine not in SUPPORTED:
   r=unknown(a.engine,t,'NO_REGISTERED_VERIFIER')
  elif nr is not None:
   if cached and cached['status']=='PASS' and any(x['claim']=='CERTIFIED_NONNEGATIVE' for x in cached['verified_claims']):
    r=unknown(a.engine,t,'CONFLICTING_CERTIFICATES')
   else:r=nr
  elif cached and (cached['status']=='PASS' or a.memory_only):
   r=cached
  elif a.audit:
   path=Path(a.audit)
   if path.stat().st_size>4_000_000:raise ValueError('oversized certificate')
   r=assess(a.engine,t,[strict_json(path.read_bytes())],a.seconds)
  else:
   # Immutable snapshot: generator and verifier see the same parsed input.
   with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)/'task.json';path.write_bytes(canonical(t))
    gen_limit=max(.01,a.seconds*.7)
    args=[sys.executable,str(ROOT/ENGINES[a.engine]),str(path),'--seconds',str(gen_limit),'--budget',str(a.budget)]
    try:
     proc=subprocess.run(args,capture_output=True,timeout=gen_limit)
     if proc.returncode or len(proc.stdout)>4_000_000:r=unknown(a.engine,t,'GENERATOR_FAILED')
     else:
      out=strict_json(proc.stdout)
      r=assess(a.engine,t,candidates(a.engine,out),max(0,a.seconds-(time.monotonic()-start)))
    except subprocess.TimeoutExpired:r=unknown(a.engine,t,'GENERATOR_TIMEOUT')
  r['nemesis']={'state':nstate,'tested_points':ncount}
  if memory:
   if cached and r is cached:r['memory']={'source':'REPLAY','write':'NOT_NEEDED'}
   elif r['status']=='PASS':
    saved=memory.remember(a.engine,t,r,a.memory_seconds)
    r['memory']={'source':'FRESH','write':'VERIFIED' if saved['status']=='PASS' else 'NOT_STORED'}
   else:r['memory']={'source':'FRESH','write':'NOT_STORED'}
   memory.record_attempt(a.engine,t,r['reason'])
  print(json.dumps(r,indent=2,allow_nan=False));return int(bool(a.audit) and r['status']!='PASS')
 except (ValueError,TypeError,KeyError,OSError,RecursionError) as exc:
  print(json.dumps({'nhc_version':'0.2.0','status':'UNKNOWN','reason':'INVALID_INPUT_OR_OUTPUT','verified_claims':[]}));return 1
if __name__=='__main__':raise SystemExit(main())
