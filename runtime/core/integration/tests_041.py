"""Regression of six new engines through the unified public entrypoint."""
from pathlib import Path
import json,sys,tempfile,copy
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from integration.controller import Controller
from integration.runtime import Budget,GENESIS
from memory_firewall import MemoryFirewall
rows=[];receipts=[]
def rec(name,ok):
 rows.append({'name':name,'passed':bool(ok)})
 if not ok:print('FAIL',name,flush=True)
with tempfile.TemporaryDirectory() as d:
 d=Path(d);ctl=Controller(d/'runs',d/'proof.sqlite');mem=MemoryFirewall(d/'proof.sqlite')
 for engine in ['product_gauge','anomaly','spectrum','mass','rg','rg2']:
  task=json.loads((ROOT.parent/'examples'/f'genesis_{engine}.json').read_text());r=ctl.run(task,Budget(45));receipts.append({'engine':engine,'result':r})
  rec(engine+'_fresh',r['status']=='PASS' and len(r['verified_claims'])==1 and r['integration_version']==(ROOT.parent/'INTEGRATION_VERSION').read_text().strip())
  rec(engine+'_scope',r['physical_validation'] is False and bool(r['verified_claims'][0]['scope']))
  rec(engine+'_memory_write',r.get('memory',{}).get('write')=='VERIFIED')
  replay=ctl.run(dict(task,memory_only=True),Budget(30));rec(engine+'_replay',replay['status']=='PASS')
  poisoned=copy.deepcopy(r);poisoned['verified_claims'][0]['certificate']['physical_law']='PROVEN';rec(engine+'_poison_rejected',mem.remember(engine,task['task'],poisoned,10)['status']=='UNKNOWN')
  rec(engine+'_original_survives',mem.replay(engine,task['task'],10)['status']=='PASS')
  bad=ctl.run({'kind':'genesis','engine':engine,'task':{'fake':True}},Budget(5));rec(engine+'_invalid',bad['status']=='UNKNOWN' and not bad['verified_claims'])
  low=ctl.run(task,Budget(.001));rec(engine+'_timeout',low['status']=='UNKNOWN' and not low['verified_claims'])
summary={'passed':sum(x['passed'] for x in rows),'total':len(rows),'rows':rows,'receipts':receipts}
(ROOT.parent/'integration_041_results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({k:v for k,v in summary.items() if k not in ('rows','receipts')}));raise SystemExit(summary['passed']!=summary['total'])
