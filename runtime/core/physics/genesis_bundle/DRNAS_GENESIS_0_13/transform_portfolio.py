"""Compose the transformation proof search and retained 0.26 discovery method.
No certificate is accepted without its own checker; unknown is not instability.
"""
import argparse,json,time
from pathlib import Path
from transform_engine import run as transform_run
from discovery_engine import run as discovery_run
from audit_transform import verify as vt
from audit_discovery import verify as vd

def verify(t,c):
 try:
  method=c['method'];proof=c['proof']
  return (method=='transform' and vt(t,proof)) or (method=='discovery' and vd(t,proof))
 except (ValueError,TypeError,KeyError):return False

def run(t,seconds=20,budget=2000):
 start=time.monotonic();a=transform_run(t,seconds*0.5,max(1,budget//2));out={'transform':a,'certificates':[],'status':'UNKNOWN'}
 for c in a['certificates']:
  p={'method':'transform','proof':c}
  if verify(t,p):out['certificates'].append(p)
 if out['certificates']:
  out['status']='CERTIFIED';return out
 remaining=seconds-(time.monotonic()-start);left=budget-a['work']
 if remaining<=0 or left<=0:return out
 b=discovery_run(t,remaining,left);out['discovery']=b
 for c in b['certificates']:
  p={'method':'discovery','proof':c}
  if verify(t,p):out['certificates'].append(p)
 if out['certificates']:out['status']='CERTIFIED_DISCOVERIES'
 return out

def main():
 p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);p.add_argument('--audit');a=p.parse_args();t=json.loads(Path(a.task).read_text())
 if a.audit:
  ok=verify(t,json.loads(Path(a.audit).read_text()));print(json.dumps({'accepted':ok}));return 0 if ok else 1
 print(json.dumps(run(t,a.seconds,a.budget),indent=2));return 0
if __name__=='__main__':raise SystemExit(main())
