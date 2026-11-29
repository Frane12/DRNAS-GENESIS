#!/usr/bin/env python3
"""Single offline entrypoint: registry, original YM replay and NHC-certified CORE/GENESIS."""
import argparse,json,sys
from pathlib import Path
from integration.controller import Controller
from integration.runtime import Budget,GENESIS
from integration.research import modules
sys.path.insert(0,str(GENESIS))
from nhc import strict_json

def main():
 p=argparse.ArgumentParser(description=__doc__);g=p.add_mutually_exclusive_group(required=True)
 g.add_argument('--list',action='store_true');g.add_argument('--task');g.add_argument('--replay');g.add_argument('--extract',help='exact archive filename');p.add_argument('--out',default='integrated_runs');p.add_argument('--memory');p.add_argument('--seconds',type=float,default=60)
 a=p.parse_args()
 if a.list:print(json.dumps(modules(),indent=2,ensure_ascii=False));return 0
 if a.extract:
  from integration.vault import materialize
  print(materialize(a.extract,a.out,Budget(a.seconds)));return 0
 if a.task and Path(a.task).stat().st_size>2_000_000:p.error('task exceeds 2 MB')
 task={'kind':'ym','module':a.replay} if a.replay else strict_json(Path(a.task).read_bytes())
 r=Controller(a.out,a.memory).run(task,Budget(a.seconds));print(json.dumps(r,indent=2,ensure_ascii=False,allow_nan=False))
 return 1 if r.get('reason') in ('ERROR','GLOBAL_TIMEOUT') or r.get('research_state') in ('ERROR','STAGE_FAILED','TIMEOUT') else 0
if __name__=='__main__':raise SystemExit(main())
