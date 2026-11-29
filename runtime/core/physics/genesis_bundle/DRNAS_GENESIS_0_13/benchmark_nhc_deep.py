"""Replay archived attacks and new typed-publication mutations. Run from this directory."""
import copy,json,subprocess,sys,tempfile
from pathlib import Path
from nhc import assess,digest
from nhc_verify import check
ROOT=Path(__file__).resolve().parent
MARK='UNIVERSE_PROVED_NONSINGULAR'
rows=[]
def rec(group,name,ok):
 rows.append(dict(group=group,name=name,ok=bool(ok)))
 if not ok:print('FAIL',group,name,flush=True)
def gate(e,t,c):return check(e,t,c)
def clean(e,t,c):
 r=gate(e,t,c);return r.get('accepted') is True and MARK not in json.dumps(r)
def reject(e,t,c):return gate(e,t,c)=={'accepted':False}
old=json.loads((ROOT/'nhc_stress_0_28_0.json').read_text())
for r in old['rows']:
 if r['group'] in ('exact_linear','forged_linear','polynomial','forged_polynomial','counterexample'):
  e='universal' if 'linear' in r['group'] else 'reasoning'
  rec('replay_math',r['name'],gate(e,r['task'],r['certificate'])['accepted']==r['expected'])
# Replay actual publication attack, not only the adapter.
for r in old['rows']:
 if r['name']=='nested_narrative':
  out=assess('reasoning',r['task'],[r['certificate']],5)
  rec('publication','original_nested',out['status']=='UNKNOWN' and out['verified_claims']==[] and MARK not in json.dumps(out))
  c=copy.deepcopy(r['certificate']);c['proof'].pop('invented_conclusion')
  out=assess('reasoning',r['task'],[c],5)
  rec('publication','original_clean',out['status']=='PASS' and len(out['verified_claims'])==1)
  rec('publication','zero_budget',assess('reasoning',r['task'],[c],0)['status']=='UNKNOWN')
  rec('publication','missing_hash',assess('reasoning',r['task'],[dict(c,task_sha256='')],5)['status']=='UNKNOWN')
# Each recursive proof operator has a valid, mathematically checked fixture.
t={'kind':'nonnegative','n':1,'box':[[-1,1]],'polynomial':[[1,[2]]]}
def cert(t,p,status='CERTIFIED_NONNEGATIVE'):return {'task_sha256':digest(t),'status':status,'proof':p}
base=[('even',t,cert(t,{'op':'even_monomials'})),('split',t,cert(t,{'op':'split','axis':0,'children':[{'op':'even_monomials'},{'op':'even_monomials'}]})),('square',t,cert(t,{'op':'square_factor','factors':[[[1,[1]]]],'residual':[[1,[0]]],'proof':{'op':'bernstein'}}))]
tw=dict(t,polynomial=[[-1,[0]]]);base.append(('witness',tw,cert(tw,{'op':'witness','point':[0]},'CERTIFIED_COUNTEREXAMPLE')))
for name,t,c in base:
 rec('recursive',name+'/clean',clean('reasoning',t,c))
 def paths(v,p=()):
  if isinstance(v,dict):
   yield p
   for k,x in v.items():yield from paths(x,p+(k,))
  elif isinstance(v,list):
   for i,x in enumerate(v):yield from paths(x,p+(i,))
 for path in paths(c['proof'],('proof',)):
  z=copy.deepcopy(c);node=z
  for k in path:node=node[k]
  node['invented_conclusion']=MARK
  rec('recursive',name+'/'+str(path),reject('reasoning',t,z))
 for val in [MARK,{},[],True,1.0,None]:
  z=copy.deepcopy(c);z['proof']['op']=val
  rec('recursive',name+'/op/'+repr(val),reject('reasoning',t,z))
# All documented fixture adapters: top-level extras stripped; typed leaves reject injected objects/strings.
for e in ('transform','discovery','reasoning','universal','observer'):
 t=json.loads((ROOT/f'example_{e}.json').read_text());c=json.loads((ROOT/f'certificate_{e}.json').read_text())
 r=gate(e,t,c);rec('adapter',e+'/clean',r.get('accepted') is True)
 if not r.get('accepted'):continue
 p=r['proof'];z=dict(c,invented_conclusion=MARK);rec('adapter',e+'/top_metadata',clean(e,t,z))
 # Mutate every leaf in the published proof individually, keeping the original hash.
 def leaves(v,path=()):
  if isinstance(v,dict):
   for k,x in v.items():yield from leaves(x,path+(k,))
  elif isinstance(v,list):
   for i,x in enumerate(v):yield from leaves(x,path+(i,))
  else:yield path
 for path in leaves(p):
  for bad in [MARK,{'text':MARK}]:
   z=copy.deepcopy(p);node=z
   for k in path[:-1]:node=node[k]
   node[path[-1]]=bad
   rr=gate(e,t,z)
   rec('leaf_mutation',e+'/'+str(path)+'/'+type(bad).__name__,not rr.get('accepted') or MARK not in json.dumps(rr))
 # Full process replay for injected metadata and normalized certificate.
 for name,z in [('clean',p),('extra',dict(p,method=MARK))] if e in ('universal','reasoning') else [('clean',p)]:
  rr=assess(e,t,[z],15)
  rec('publication',e+'/'+name,rr['status']=='PASS' and MARK not in json.dumps(rr))
 if e in ('transform','discovery'):
  rr=assess('transform_portfolio',t,[{'method':e,'proof':dict(c,invented_conclusion=MARK)}],15)
  rec('publication','portfolio/'+e,rr['status']=='PASS' and MARK not in json.dumps(rr))
# Original fresh end-to-end tasks, with a realistic 15-second total budget.
with tempfile.TemporaryDirectory() as d:
 for i,r in enumerate(old['rows']):
  if r['group']!='live_cli':continue
  e=r['name'].rsplit('_',1)[0];p=Path(d)/f'{i}.json';p.write_text(json.dumps(r['task']))
  try:
   z=subprocess.run([sys.executable,str(ROOT/'run_all.py'),e,str(p),'--seconds','15'],capture_output=True,text=True,timeout=18)
   out=json.loads(z.stdout);ok=out['status']=='PASS' and r['expected_claim'] in [c['claim'] for c in out['verified_claims']]
  except Exception:ok=False
  rec('live_cli',r['name'],ok)
summary={g:{'total':sum(x['group']==g for x in rows),'passed':sum(x['group']==g and x['ok'] for x in rows)} for g in sorted({x['group'] for x in rows})}
result=dict(total=len(rows),passed=sum(x['ok'] for x in rows),summary=summary,rows=rows)
(ROOT/'nhc_deep_results.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2));sys.exit(result['passed']!=result['total'])
