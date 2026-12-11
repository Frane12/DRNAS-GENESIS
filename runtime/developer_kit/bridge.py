#!/usr/bin/env python3
"""Local structured bridge 1.0. No LLM, HTTP server or production sandbox included."""
import argparse,json,math,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'core'))
from integration.controller import Controller
from integration import campaign
from integration.runtime import Budget,GENESIS,digest,sha
from integration.research import modules
from integration.registered_replay import modules as replay_modules
from integration.tasks import CORE_MODES, MATH_ENGINES, NS_METHODS, check_fields, math_request
from integration.ns_fourier import parse as parse_navier_stokes,MAX_MODES,MAX_WAVE
from integration.ns_reconstruction import VERSION as NS_VERSION
sys.path.insert(0,str(GENESIS))
from nhc import SUPPORTED,strict_json
from run_all_research_raw import ENGINES
VERSION='1.0'
MAX_INPUT_BYTES=2_000_000
REFUTATIONS={'AFFINE_FEASIBLE_MODEL','COUNTEREXAMPLE','UNSTABLE','UNSTABLE_ORIGIN','INVARIANT_REFUTED','NOETHER_IDENTITY_REFUTED','VARIATIONAL_SYMMETRY_REFUTED','YM_PAIR_REFUTED','GAUGE_POLYNOMIAL_REFUTED','CHARGE_ASSIGNMENT_REFUTED','SPECTRUM_REFUTED','FULL_MASS_OBSTRUCTED','RG_REQUIREMENT_REFUTED','RG2_SIGN_REFUTED'}

def capabilities():
 return {'bridge_version':VERSION,'integration_version':(ROOT/'INTEGRATION_VERSION').read_text().strip(),
 'nhc_engines':sorted(SUPPORTED),'research_engines':sorted(ENGINES),'ym_modules':[{'id':m['id'],'ym_number':m['ym_number'],'runnable':bool(m['plan'])} for m in modules()],
 'examples':sorted(p.name for folder in ('examples','developer_kit/examples') for p in (ROOT/folder).glob('*.json')),
 'input':'proposal.schema.json','limits':{'input_bytes':MAX_INPUT_BYTES,'seconds_max':600,'max_portfolio_tasks':300},
 'ns_residual':{'kind':'ns_residual','scope':'conditional full critical norm envelopes','adaptive_time_steps':True,'resume':'same input and output root','PDE_premises':'separate audit required'},
 'ns_lemma':{'kind':'ns_lemma','domain':'homogeneous rational balance implications','resume':'same input and output root'},
 'navier_stokes':{'version':NS_VERSION,'kind':'navier_stokes','max_modes':MAX_MODES,'max_wave_component':MAX_WAVE,'max_order':3,'methods':NS_METHODS},
 'math':{'operations':list(MATH_ENGINES)},
 'symbolic_research':{'kind':'symbolic_research','scope':'typed scalar/vector/matrix research; no certified claims'},
 'ar_dynamics':{'kind':'genesis','engine':'ar_dynamics','goals':['lyapunov','invariants','reduction']},
 'research_replay':sorted(replay_modules()),
 'autonomous':{'kind':'autonomous','core_modes':CORE_MODES,'single_shared_deadline':True,'stops_at_checked_claim':True,'target_claim_optional':True,'continue_search':'periodic NS with persistent strategy selection'},
 'research_campaign':{'kind':'research_campaign','max_seeds':campaign.MAX_SEEDS,
 'ns_obligations':'shared homogeneous balances, checked outcomes and open analytical obligations',
 'max_sweep_samples':campaign.MAX_SAMPLES,'max_controls':campaign.MAX_CONTROLS,
 'assistant':'developer_kit/assistant.py','dossier':'campaign.json'},
 'natural_language_planner':'NOT_INCLUDED','http_server':'NOT_INCLUDED','sandbox':'NOT_INCLUDED'}

def require(ok,message):
 if not ok:raise ValueError(message)

def text(value,limit=4000):return type(value) is str and 0<len(value.strip())<=limit

def check_depth(value,depth=0):
 require(depth<=32,'JSON exceeds 32 nested levels')
 if isinstance(value,dict):
  for x in value.values():check_depth(x,depth+1)
 elif isinstance(value,list):
  for x in value:check_depth(x,depth+1)
 elif isinstance(value,float):require(math.isfinite(value),'Nonfinite value')

def validate(p):
 require(type(p) is dict,'Proposal must be an object');check_depth(p)
 require(p.get('schema_version')==VERSION,'Unsupported schema_version')
 require(text(p.get('user_message'),20000),'user_message required')
 if p.get('action')=='clarify':
  require(set(p)=={'schema_version','action','user_message','questions'},'Unknown/missing clarify fields')
  qs=p['questions'];require(type(qs) is list and 1<=len(qs)<=3 and all(text(x,1000) for x in qs),'One to three questions required');return
 require(p.get('action')=='execute','action must be clarify or execute')
 require(set(p)=={'schema_version','action','user_message','summary','assumptions','task'},'Unknown/missing execute fields')
 require(text(p['summary']),'summary required')
 a=p['assumptions'];require(type(a) is list and len(a)<=32 and all(text(x,1000) for x in a),'Invalid assumptions')
 validate_task(p['task'])

def valid_cap(cap):
 return type(cap) in (int,float) and 0<cap<=600

def validate_task(t):
 k=check_fields(t)
 for key in ('memory_only','adaptive'):
  if key in t:require(type(t[key]) is bool,key+' must be boolean')
 if k=='core':
  require(text(t.get('source_text'),1000000),'source_text required')
  if 'mode' in t:require(t['mode'] in CORE_MODES,'Invalid mode')
 if k in ('genesis','genesis_research'):
  require(type(t.get('engine')) is str and t['engine'] in ENGINES,'Unknown engine')
  require(type(t.get('task')) is dict,'Inner task object required')
  if k=='genesis':require(t['engine'] in SUPPORTED,'No registered NHC verifier: use explicit research mode')
 if k=='ym':require(t.get('module') in {m['id'] for m in modules() if m['plan']},'Exact runnable YM id required')
 if k=='ym130_bridge':require(type(t.get('max_shapes',2)) is int and 1<=t.get('max_shapes',2)<=16,'max_shapes must be 1..16')
 if k=='ns_residual':
  from integration.ns_residual_contract import validate as validate_residual
  validate_residual(t)
 if k=='ns_lemma':
  from integration.ns_lemma import problem
  problem(t)
 if k=='navier_stokes':parse_navier_stokes(t)
 if k=='math':math_request(t.get('task'))
 if k=='symbolic_research':require(type(t.get('task')) is dict,'Symbolic task object required')
 if k=='research_replay':
  require(type(t.get('module')) is str and t['module'] in replay_modules(),'Exact research replay id required')
 if k=='autonomous':
  problem=t.get('problem')
  require(check_fields(problem) not in ('autonomous','portfolio','research_campaign'),'Nested research controller is unavailable')
  require(valid_cap(t.get('per_attempt_seconds',600)),'Invalid attempt limit')
  if 'target_claim' in t:require(campaign.valid_claim(t['target_claim']),'Invalid target claim')
  if 'continue_search' in t:
   require(type(t['continue_search']) is bool and problem['kind']=='navier_stokes' and not problem.get('memory_only'),'continue_search requires an executable periodic NS task')
  validate_task(problem)
 if k=='research_campaign':campaign.validate(t,validate_task)
 if k=='portfolio':
  tasks=t.get('tasks')
  require(type(tasks) is list and 1<=len(tasks)<=300,'Portfolio requires 1..300 tasks')
  require(valid_cap(t.get('per_task_seconds',30)),'Invalid task limit')
  for task in tasks:
   require(check_fields(task) not in ('portfolio','research_campaign'),'Nested research controller is unavailable')
   validate_task(task)

def present(r):
 """Only call with a fresh local Controller receipt. Never accept a client receipt."""
 claims=r.get('verified_claims',[]);status=r.get('status','UNKNOWN')
 if status=='PASS' and claims:
  negative=any(c.get('claim') in REFUTATIONS for c in claims)
  verdict='VERIFIED_COUNTEREXAMPLE' if negative else 'VERIFIED_CLAIMS'
  reply='Provjera je potvrdila protuprimjer ili prepreku navedenom zahtjevu.' if negative else 'Provjera je potvrdila navedene matematičke tvrdnje u zadanom modelu.'
 elif status=='PASS':
  verdict='UNKNOWN';reply='Nedostaje provjerena tvrdnja; rezultat se ne prikazuje kao dokaz.';claims=[]
 else:
  verdict='RESEARCH_ONLY' if r.get('reason')=='RESEARCH_OUTPUT_NOT_CERTIFIED' or r.get('research_state')=='COMPLETED' else 'UNKNOWN'
  reply='Istraživačko izvođenje je završilo; rezultat nema dokazni status.' if verdict=='RESEARCH_ONLY' else 'Zadatak nije dao potvrđenu tvrdnju. To ne znači da je tvrdnja netočna.'
  claims=[]
 work=Path(r['work']);evidence=[]
 for name in ('request.json','result.json','proof.json','campaign.json','residual_certificate.json','residual_audit.json'):
  f=work/name
  if f.is_file():evidence.append({'name':name,'sha256':sha(f),'bytes':f.stat().st_size})
 result={'verdict':verdict,'raw_status':status,'claims':claims,'reply_hr':reply,'physical_validation':False,
 'reason':r.get('reason'),'nemesis':r.get('nemesis'),'memory':r.get('memory'),
 'evidence':evidence,'request_sha256':r.get('request_sha256'),
 'elapsed_s':r.get('elapsed_s'),'integration_version':r.get('integration_version'),
 'limitations':['Dokaz vrijedi samo za scope i pretpostavke pojedine tvrdnje.','Nije potvrđena empirijska valjanost fizikalnog modela.']}
 if 'symbolic_research' in r:result['symbolic_research']=r['symbolic_research']
 if 'ns_residual' in r:
  data=r['ns_residual']
  messages={'CONDITIONAL_ENVELOPE':'Kritična ograda provjerena je uvjetno na zadane pune norme; PDE pretpostavke i opća regularnost ostaju zasebne obveze.',
            'BOUND_INSUFFICIENT':'Ograda ne pokriva traženo vrijeme. Sačuvan je provjereni prefiks; to nije dokaz singularnosti.',
            'IN_PROGRESS':'Drugi radnik već obrađuje isti rezidualni zadatak.',
            'PENDING':'Rezidualni lanac nije dovršen; spremljeno stanje provjerit će se pri nastavku.'}
  result.update(ns_residual=data,verdict=data['outcome'],reply_hr=messages.get(data['outcome'],'Postignuta je granica pretrage rezidualnog lanca; opća regularnost ostaje otvorena.'))
 if 'ns_lemma' in r:
  data=r['ns_lemma']
  messages={'IMPLICATION_PROVED':'Iz zadanih bilanci slijedi zadana nejednakost.',
            'IMPLICATION_REFUTED':'Egzaktan skalarni primjer zadovoljava sve zadane bilance i krši zaključak.'}
  result.update(ns_lemma=data,verdict=data['outcome'],reply_hr=messages.get(data['outcome'],'Pretraga ostaje otvorena.'))
 if 'navier_stokes' in r:result['navier_stokes']=r['navier_stokes']
 if 'research_replay' in r:result['research_replay']=r['research_replay']
 if 'autonomy' in r:result['autonomy']=r['autonomy']
 if 'campaign' in r:
  result.update(verdict='RESEARCH_RESULTS',campaign=r['campaign'],
                reply_hr='Ishodi pokusa i provjereni opsezi tvrdnji zapisani su u dosjeu.')
 if status in ('COMPLETED','COMPLETED_WITH_PENDING') and 'results' in r:
  result.update(verdict='BATCH_RESULTS',reply_hr='Svaki dovršeni zadatak ima vlastiti ishod i dokazni zapis.',
                portfolio={'pending':r['pending'],'results':[
                 {'input_index':item['input_index'],'result':present(item['result'])} for item in r['results']]})
 return result

def handle(proposal,out,memory=None,seconds=60):
 # Paths/budget are trusted application configuration, not LLM fields.
 validate(proposal);require(type(seconds) in (int,float) and math.isfinite(seconds) and 0<seconds<=600,'seconds must be in (0,600]')
 base={'schema_version':VERSION,'proposal_sha256':digest(proposal)}
 if proposal['action']=='clarify':return dict(base,job_state='AWAITING_INPUT',questions=proposal['questions'],verdict='NOT_RUN',claims=[])
 receipt=Controller(out,memory).run(proposal['task'],Budget(seconds))
 state='FAILED' if receipt.get('reason')=='ERROR' or receipt.get('research_state') in ('ERROR','STAGE_FAILED','MISSING_PRODUCT') else 'TIMED_OUT' if receipt.get('reason')=='GLOBAL_TIMEOUT' or receipt.get('research_state')=='TIMEOUT' else 'COMPLETED'
 residual=receipt.get('ns_residual',{}).get('outcome')
 if residual in ('PENDING','IN_PROGRESS'):state='PENDING' if state=='COMPLETED' else state
 outcome=receipt.get('ns_lemma',{}).get('outcome')
 if outcome in ('PENDING','IN_PROGRESS') and state=='COMPLETED':state=outcome
 if receipt.get('autonomy',{}).get('continuation') in ('ANOTHER_WORKER','RETRY_PENDING'):state='PENDING'
 graph=receipt.get('campaign',{})
 if graph.get('status') in ('PENDING','ANOTHER_WORKER'):state='PENDING'
 if graph.get('status')=='AWAITING_ANALYTIC_INPUT':state='AWAITING_INPUT'
 result=dict(base,job_state=state,summary=proposal['summary'],assumptions=proposal['assumptions'],**present(receipt))
 work=Path(receipt['work']);(work/'conversation_request.json').write_text(json.dumps(proposal,ensure_ascii=False,indent=2,allow_nan=False)+'\n');(work/'conversation_result.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
 # Local CLI evidence locator only. A web server must replace it with an authorized job id.
 result['local_work_directory']=str(work)
 return result

def main():
 p=argparse.ArgumentParser(description=__doc__);group=p.add_mutually_exclusive_group(required=True);group.add_argument('--capabilities',action='store_true');group.add_argument('--request');p.add_argument('--out',default='chat_runs');p.add_argument('--memory');p.add_argument('--seconds',type=float,default=60);a=p.parse_args()
 if a.capabilities:print(json.dumps(capabilities(),ensure_ascii=False,indent=2));return 0
 try:
  path=Path(a.request);require(path.stat().st_size<=MAX_INPUT_BYTES,'Input exceeds 2 MB');proposal=strict_json(path.read_bytes());result=handle(proposal,a.out,a.memory,a.seconds)
 except (ValueError,TypeError,KeyError,OSError,RecursionError) as e:
  result={'schema_version':VERSION,'job_state':'REJECTED','verdict':'NOT_RUN','claims':[],'error':str(e)}
 print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
 return 1 if result['job_state'] in ('REJECTED','FAILED','TIMED_OUT') else 0
if __name__=='__main__':raise SystemExit(main())
