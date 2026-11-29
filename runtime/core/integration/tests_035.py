"""End-to-end checks for the cumulative 0.35 update; scoped mathematical claims only."""
from pathlib import Path
import json,sys,tempfile,copy
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from integration.controller import Controller
from integration.runtime import Budget,GENESIS
from integration.research import modules
sys.path.insert(0,str(GENESIS))
from nhc import SUPPORTED,assess
from run_all_research_raw import ENGINES
from memory_firewall import MemoryFirewall
rows=[];receipts=[]
def rec(name,ok):
 rows.append({'test':name,'pass':bool(ok)})
 print(name,bool(ok),flush=True)
def claim(r,want):return r.get('status')=='PASS' and any(x['claim']==want for x in r.get('verified_claims',[]))
rec('registered_core_and_new_engines',{'core_native','invariant','noether','gauge','nonabelian'}<=SUPPORTED and len(SUPPORTED)>=16 and len(ENGINES)>=34)
rec('all_YM_numbers_retained',{m['ym_number'] for m in modules() if m['plan']}>=set(range(1,140)))
rec('all_execution_routes_retained',sum(bool(m['plan']) for m in modules())==196)
fixtures=[('invariant','example_invariant_oscillator.json','INVARIANT_CERTIFIED'),('noether','example_noether_free.json','NOETHER_IDENTITY_CERTIFIED'),('gauge','example_gauge_synthesize.json','VARIATIONAL_SYMMETRY_CERTIFIED'),('nonabelian','example_nonabelian_su2.json','YM_PAIR_CERTIFIED'),('nonabelian','example_nonabelian_su3_family.json','YM_FAMILY_CERTIFIED')]
negative=[('invariant','example_invariant_false.json','INVARIANT_REFUTED'),('noether','example_noether_false.json','NOETHER_IDENTITY_REFUTED'),('gauge','example_gauge_broken.json','VARIATIONAL_SYMMETRY_REFUTED'),('nonabelian','example_nonabelian_su3_broken.json','YM_PAIR_REFUTED')]
with tempfile.TemporaryDirectory() as d:
 d=Path(d);ctl=Controller(d/'runs',d/'memory.sqlite');mem=MemoryFirewall(d/'memory.sqlite')
 for engine,file,want in fixtures:
  t=json.loads((GENESIS/file).read_text());r=ctl.run({'kind':'genesis','engine':engine,'task':t},Budget(90));receipts.append({'fixture':file,'result':r})
  rec(file+'_unified',claim(r,want) and r.get('integration_version')==(ROOT.parent/'INTEGRATION_VERSION').read_text().strip())
  rec(file+'_scoped',r.get('physical_validation') is False)
  rec(file+'_memory_metadata',r.get('memory',{}).get('write')=='VERIFIED')
  z=ctl.run({'kind':'genesis','engine':engine,'task':t,'memory_only':True},Budget(30));rec(file+'_replay',claim(z,want))
  # A claimed proof receipt with forged evidence must not poison a valid cache.
  if r.get('verified_claims'):
   bad=copy.deepcopy(r);bad['verified_claims'][0]['certificate']['unsupported_claim']='proved mass gap'
   rec(file+'_forged_memory',mem.remember(engine,t,bad,10)['status']=='UNKNOWN')
   rec(file+'_cache_survives',mem.replay(engine,t,10)['status']=='PASS')
  else:rec(file+'_forged_memory',False);rec(file+'_cache_survives',False)
 for engine,file,want in negative:
  t=json.loads((GENESIS/file).read_text());r=ctl.run({'kind':'genesis','engine':engine,'task':t},Budget(90));receipts.append({'fixture':file,'result':r})
  rec(file+'_verified_refutation',claim(r,want))
 for engine in ['invariant','noether','gauge','nonabelian']:
  z=ctl.run({'kind':'genesis','engine':engine,'task':{'fabricated':True}},Budget(8));rec(engine+'_invalid_closed',z.get('status')=='UNKNOWN' and not z.get('verified_claims'))
  z=ctl.run({'kind':'genesis','engine':engine,'task':{}},Budget(.001));rec(engine+'_timeout_closed',z.get('status')=='UNKNOWN' and not z.get('verified_claims'))
 r=ctl.run({'kind':'core','source_text':'p cnf 1 2\n1 0\n-1 0\n'},Budget(20));rec('native_CORE_UNSAT_preserved',claim(r,'UNSAT'))
 r=ctl.run({'kind':'core','source_text':'p op psd 2\n1 2\n2 1\n'},Budget(20));rec('native_CORE_NEMESIS_preserved',claim(r,'COUNTEREXAMPLE'))
 r=ctl.run({'kind':'genesis_research','engine':'invariant','task':json.loads((GENESIS/'example_invariant_oscillator.json').read_text())},Budget(20));rec('raw_new_engine_no_proof',r.get('research_state')=='COMPLETED' and r['status']=='UNKNOWN' and not r.get('verified_claims') and r.get('memory',{}).get('write')=='NOT_STORED')
summary={'total':len(rows),'passed':sum(x['pass'] for x in rows),'failed':[x for x in rows if not x['pass']],'rows':rows,'receipts':receipts,'note':'Development integration checks, not independent physics experiments.'}
p=ROOT.parent/'integration_035_results.json';p.write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({k:v for k,v in summary.items() if k not in ('rows','receipts')},indent=2));raise SystemExit(bool(summary['failed']))
