"""End-to-end bridge checks. No test claims to evaluate an LLM's understanding."""
from pathlib import Path
import copy,json,tempfile,sys,subprocess
import bridge
rows=[]
def rec(name,ok):
 rows.append({'name':name,'passed':bool(ok)})
 if not ok:print('FAIL',name,flush=True)
def reject(name,p):
 try:bridge.validate(p);ok=False
 except (ValueError,TypeError,KeyError):ok=True
 rec(name,ok)
kit=Path(__file__).resolve().parent
load=lambda n:json.loads((kit/'examples'/n).read_text())
cap=bridge.capabilities();rec('28_nhc_routes',len(cap['nhc_engines'])==28 and 'navier_stokes' in cap['nhc_engines']);rec('45_genesis_research_routes',len(cap['research_engines'])==45);rec('197_YM_routes',sum(x['runnable'] for x in cap['ym_modules'])==197)
base=load('core_sat.json')
for key,value in [('status','PASS'),('certificate',{}),('shell','echo injected'),('out','/tmp/escape'),('seconds',9999)]:
 p=copy.deepcopy(base);p[key]=value;reject('outer_'+key,p)
for key,value in [('physical_validation',True),('certificate',{}),('source_path','../../private')]:
 p=copy.deepcopy(base);p['task'][key]=value;reject('task_'+key,p)
p=copy.deepcopy(base);p['task']['memory_only']='true';reject('boolean_type',p)
p=copy.deepcopy(base);p['task']={'kind':'genesis','engine':'field','task':{}};reject('unsupported_verifier',p)
p=copy.deepcopy(base);p['task']={'kind':'genesis_research','engine':'../../shell','task':{}};reject('engine_path',p)
p=copy.deepcopy(base);p['task']={'kind':'ym','module':'ym999'};reject('unknown_ym',p)
p=copy.deepcopy(base);p['task']={'kind':'portfolio','tasks':[]};reject('nested_plan_not_supported',p)
p=copy.deepcopy(base);p['assumptions']=[float('nan')];reject('nonfinite',p)
p=copy.deepcopy(base);p['task']['source_text']='';reject('empty_source',p)
with tempfile.TemporaryDirectory() as d:
 d=Path(d);out=d/'runs';mem=d/'proof.sqlite'
 r=bridge.handle(load('clarify_relativity.json'),out,mem);rec('clarify_no_execution',r['job_state']=='AWAITING_INPUT' and r['verdict']=='NOT_RUN' and not out.exists())
 for name in ['core_sat','negative_matrix','genesis_product_gauge','genesis_rg2']:
  p=load(name+'.json');r=bridge.handle(p,out,mem,30)
  rec(name+'_completed',r['job_state']=='COMPLETED');rec(name+'_claims',bool(r['claims']));rec(name+'_scope',all('scope' in x for x in r['claims']));rec(name+'_no_physical_claim',r['physical_validation'] is False)
  want='VERIFIED_COUNTEREXAMPLE' if name=='negative_matrix' else 'VERIFIED_CLAIMS';rec(name+'_correct_verdict',r['verdict']==want)
  rec(name+'_evidence',len(r['evidence'])>=2)
  p['task']['memory_only']=True;replay=bridge.handle(p,out,mem,20);rec(name+'_proof_replay',replay['verdict']==want)
 p=copy.deepcopy(base);p['task']={'kind':'genesis','engine':'rg2','task':{'invented':True}}
 r=bridge.handle(p,out,None,5);rec('invalid_inner_never_proves',r['verdict']=='UNKNOWN' and not r['claims'])
 r=bridge.handle(base,out,None,.001);rec('timeout_not_false',r['verdict']=='UNKNOWN' and r['job_state']=='TIMED_OUT')
 p=copy.deepcopy(base);p['task']={'kind':'genesis_research','engine':'product_gauge','task':{'mode':'higgs','m2':'-2','lambda':'1'}}
 r=bridge.handle(p,out,None,10);rec('research_never_proves',r['verdict']=='RESEARCH_ONLY' and not r['claims'])
 p=copy.deepcopy(base);p['task']['source_text']='p cnf 1 2\n1 0\n-1 0\n';r=bridge.handle(p,out,None,10);rec('unsat_is_a_verified_claim',r['verdict']=='VERIFIED_CLAIMS' and r['claims'][0]['claim']=='UNSAT')
 for raw in ['{"action":"execute","action":"clarify"}','{"value":NaN}']:
  try:bridge.strict_json(raw);ok=False
  except ValueError:ok=True
  rec('strict_json_'+raw,ok)
result={'passed':sum(x['passed'] for x in rows),'total':len(rows),'rows':rows,'scope':'Bridge validation and real engine execution; not NLP quality or physical validation.'}
(kit/'bridge_test_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2));raise SystemExit(result['passed']!=result['total'])
