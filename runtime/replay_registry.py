#!/usr/bin/env python3
"""Replay reviewed registry plans. Completion is not scientific validation."""
import argparse,concurrent.futures,json,os,signal,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',default='registry_runs');p.add_argument('--seconds',type=float,default=120);p.add_argument('--jobs',type=int,default=1);p.add_argument('--only',nargs='*');a=p.parse_args()
 if not 1<=a.jobs<=8 or not 0<a.seconds<=3600:p.error('jobs 1..8; seconds 0..3600')
 mods=json.loads((ROOT/'core/integration/modules.json').read_text());mods=[m for m in mods if m['plan']]
 if a.only:
  unknown=set(a.only)-{m['id'] for m in mods}
  if unknown:p.error('unknown IDs: '+', '.join(sorted(unknown)))
  mods=[m for m in mods if m['id'] in a.only]
 out=Path(a.out).resolve();out.mkdir(parents=True,exist_ok=True)
 def run(m):
  d=out/m['id'];d.mkdir(exist_ok=True)
  with (d/'stdout.json').open('w') as stdout,(d/'stderr.log').open('w') as stderr:
   proc=subprocess.Popen([sys.executable,str(ROOT/'core/integrated.py'),'--replay',m['id'],'--out',str(d/'runs'),'--seconds',str(a.seconds)],stdout=stdout,stderr=stderr,start_new_session=True)
   try:rc=proc.wait(timeout=a.seconds+10)
   except subprocess.TimeoutExpired:
    os.killpg(proc.pid,signal.SIGKILL);proc.wait();rc=-9
  try:r=json.loads((d/'stdout.json').read_text())
  except Exception:r={}
  return {'id':m['id'],'returncode':rc,'status':r.get('status','UNKNOWN'),'research_state':r.get('research_state','ERROR'),'execution_kind':m['plan']['execution_kind']}
 rows=[]
 with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as pool:
  for row in pool.map(run,mods):
   rows.append(row);(out/'summary.json').write_text(json.dumps(rows,indent=2));print(json.dumps(row),flush=True)
 return int(any(r['research_state']!='COMPLETED' for r in rows))
if __name__=='__main__':raise SystemExit(main())
