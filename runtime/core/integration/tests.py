"""Integration adversarial controls. Synthetic development checks, not physics validation."""
import copy,json,sqlite3,sys,tempfile,time
from pathlib import Path
from fractions import Fraction
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from integration.controller import Controller
from integration.runtime import Budget,GENESIS,safe_path
sys.path.insert(0,str(GENESIS))
from nhc import assess,digest
from nhc_verify import check
from core_native import generate
from core_counterexample import challenge
from memory_firewall import MemoryFirewall
rows=[]
def record(name,condition):
 rows.append({'name':name,'passed':bool(condition)})
 if not condition:print('FAILED',name,flush=True)
fixtures=[('sat','p cnf 2 2\n1 2 0\n-1 2 0\n','SAT'),('unsat','p cnf 1 2\n1 0\n-1 0\n','UNSAT'),('pd','p op pd 2\n3 1\n1 2\n','PROVED'),('psd','p op psd 2\n1 1\n1 1\n','PROVED'),('sop','p sop lower 1 2 1\n2 I\n1 Z\n','PROVED')]
with tempfile.TemporaryDirectory() as d:
 d=Path(d);mem=MemoryFirewall(d/'proofs.db');ctl=Controller(d/'runs',d/'shared.db')
 for name,src,want in fixtures:
  t={'source_text':src};c=generate(t,10);r=assess('core_native',t,[c],10)
  record(name+'_live',r['status']=='PASS' and r['verified_claims'][0]['claim']==want)
  record(name+'_memory_write',mem.remember('core_native',t,r,10)['status']=='PASS')
  record(name+'_memory_replay',mem.replay('core_native',t,10)['status']=='PASS')
  for attack in ('evidence','task','status','extra','code'):
   f=copy.deepcopy(c)
   if attack=='evidence':f['evidence']='fabricated theorem\n'
   elif attack=='task':f['task_sha256']='0'*64
   elif attack=='status':f['status']='PHYSICAL_LAW'
   elif attack=='extra':f['physical_validation']=True
   elif attack=='code':f['exit_code']=True
   record(name+'_'+attack,check('core_native',t,f)=={'accepted':False})
  poisoned=copy.deepcopy(r);poisoned['verified_claims'][0]['certificate']['evidence']='bad';record(name+'_fake_pass_memory',mem.remember('core_native',t,poisoned,10)['status']!='PASS')
  record(name+'_valid_cache_survives',mem.replay('core_native',t,10)['status']=='PASS')
 # Exact NEMESIS witness, zero-form PD rejection, and invalid-witness attacks.
 for name,src in [('offdiag','p op psd 2\n1 2\n2 1\n'),('pdzero','p op pd 2\n0 0\n0 1\n')]:
  t={'source_text':src};c,st,n=challenge(t,2,4096);record(name+'_witness',bool(c) and check('core_native',t,c).get('accepted') is True)
  f=copy.deepcopy(c);f['evidence']=json.dumps({'vector':[0,0]});record(name+'_zero_vector',check('core_native',t,f)=={'accepted':False})
  result=ctl.run({'kind':'core','source_text':src},Budget(15));record(name+'_controller',result['status']=='PASS' and result['nemesis']['state']=='VERIFIED_COUNTEREXAMPLE')
 for label,task in [('unsupported',{'kind':'genesis','engine':'field','task':{}}),('invalid',{'kind':'core','source_text':'not a valid input'}),('narrative',{'kind':'core','source_text':fixtures[0][1],'claim':'new physics'})]:
  r=ctl.run(task,Budget(5));record(label+'_closed',r['status']=='UNKNOWN' and not r.get('verified_claims'))
 t={'kind':'nonnegative','n':1,'polynomial':[['1',[2]],['-2/3',[1]],['1/9',[0]]],'box':[['0','1']]}
 a=ctl.run({'kind':'genesis','engine':'reasoning','task':t},Budget(20));record('latest_adaptive',a['status']=='PASS' and bool(a.get('adaptive')))
 t2={'kind':'nonnegative','n':1,'polynomial':[['7',[2]],['-42',[1]],['63',[0]]],'box':[['2','5']]}
 b=ctl.run({'kind':'genesis','engine':'reasoning','task':t2},Budget(20));record('cross_task_transfer',b['status']=='PASS' and b.get('adaptive',{}).get('source')=='NORMALIZED_MEMORY')
 # Explicit raw mode may execute legacy code, but never publish or store its claims.
 rawtask=json.loads((GENESIS/'example_catalog.json').read_text())
 rr=ctl.run({'kind':'genesis_research','engine':'catalog','task':rawtask},Budget(20))
 record('raw_runs',rr.get('research_state')=='COMPLETED')
 record('raw_never_proves',rr['status']=='UNKNOWN' and not rr['verified_claims'])
 record('raw_never_stores',rr.get('memory',{}).get('write')=='NOT_STORED')
 rr=ctl.run({'kind':'genesis_research','engine':'../../other','task':{}},Budget(5))
 record('raw_engine_allowlist',rr['status']=='UNKNOWN' and rr.get('reason')=='ERROR')
 for path in ('../escape','/tmp/escape','a/../../escape','a\\b'):
  try:safe_path(d,path);ok=False
  except ValueError:ok=True
  record('path_'+path,ok)
 for seconds in (float('nan'),float('inf'),-1,0,True):
  try:Budget(seconds);ok=False
  except ValueError:ok=True
  record('invalid_budget_'+str(seconds),ok)
 # Small external limit must not yield a verified result merely from an archived report.
 r=ctl.run({'kind':'ym','module':'ym139_gravitacijska_sprega'},Budget(.001));record('timeout_not_truth',r['status']=='UNKNOWN' and not r.get('verified_claims'))
summary={'checks':len(rows),'passed':sum(x['passed'] for x in rows),'failed':[x for x in rows if not x['passed']],'rows':rows}
p=ROOT.parent/'integration_test_results.json';p.write_text(json.dumps(summary,indent=2));print(json.dumps({k:v for k,v in summary.items() if k!='rows'},indent=2));sys.exit(bool(summary['failed']))
