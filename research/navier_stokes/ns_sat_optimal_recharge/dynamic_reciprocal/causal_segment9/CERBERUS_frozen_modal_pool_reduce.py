#!/usr/bin/env python3
"""CERBERUS predeclared multiobjective finite pool selector; preserve all failures."""
import json,sys,math,hashlib
from pathlib import Path
base=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
files=sorted(base.rglob('report.json'));assert len(files)==10
reports=[json.load(open(x)) for x in files];assert {(x['count'],x['panel']) for x in reports}=={(n,p) for n in (8,16,32,64,128) for p in ('fixed_energy','bounded_H2')}
allrows=[];seeds={}
for r in reports:
 assert len(r['candidates'])==8
 for c in r['candidates']:
  s=c['seed'];sha=s['field_sha'];assert sha not in seeds and len(s['modes'])==2*s['independent_active_vectors'];seeds[sha]=s
  for x in c['results']:
   allrows.append(dict(sha=sha,panel=s['panel'],count=s['independent_active_vectors'],family=s['family'],sign=s['sign'],nu=x['nu'],status=x['status'],normalized=x.get('normalized'),physical=x.get('physical'),errors=x.get('errors',x.get('prior_failures',[]))))
assert len(allrows)==400 and len(seeds)==80
groups={};selected={}
def objectives(r):
 d=r['normalized'];p=r['physical']
 o={'raw_net':d['raw_net'],'product_rate':d['log_product_prime'],'C0_raw_return':d['C0prime'],'rank1':-1. if d['rank1_fraction'] is None else d['rank1_fraction'],'negative_raw_pressure':-d['raw_pressure'],'near_square_saturation':-1e300 if d['square_relative_gap'] is None else -d['square_relative_gap']}
 if r['nu']>0:
  o.update(normalized_net=d['net_shifted_physical'],negative_joint=-d['Pjoint'],positive_lambda_RX=d['lambda_RX'],weighted_C0_return=d['weighted_C0_return'])
 return o
def dominates(a,b):
 return all(a[k]>=b[k] for k in a) and any(a[k]>b[k] for k in a)
def pick(rows):
 return sorted(rows,key=lambda x:(-x[1],x[0]))[0][0]
for panel in ('fixed_energy','bounded_H2'):
 for n in (8,16,32,64,128):
  for nu in (.01,.0001,1e-6,1e-8,0.):
   name=f'{panel}-{n}-nu{nu}';rows=[r for r in allrows if r['panel']==panel and r['count']==n and r['nu']==nu];good=[r for r in rows if r['status']=='passed'];g=dict(total=len(rows),passed=len(good),failed=[r['sha'] for r in rows if r['status']!='passed'])
   if not good:groups[name]=g;continue
   ob={r['sha']:objectives(r) for r in good};g['pareto_front']=[a for a in ob if not any(dominates(b,ob[a]) for k,b in ob.items() if k!=a)]
   g['all_objectives']=ob;g['criterion_winners']={k:pick([(a,v[k]) for a,v in ob.items()]) for k in next(iter(ob.values()))}
   growth=[r for r in good if r['normalized']['log_product_prime']>0 and r['normalized']['raw_net']>0]
   g['positive_joint_growth']=[r['sha'] for r in growth]
   # Strict adverse target is a separate subset, not assumed nonempty.
   adverse=[r for r in growth if nu>0 and r['normalized']['chi']>1 and r['normalized']['Pjoint']<0 and r['normalized']['lambda_RX']>0]
   g['adverse_joint']=[r['sha'] for r in adverse]
   g['simultaneous_C0_adverse']=[r['sha'] for r in adverse if r['normalized']['weighted_C0_return']>0 and r['normalized']['raw_pressure']>0 and r['normalized']['raw_pressure_mean']>0]
   # Frozen finite continuation choice: raw-net maximum among positive joint growth and normalized-net maximum among active positive joint growth; retain adverse minimum Pjoint as separate if nonempty.
   choices={}
   if growth:choices['raw_net']=pick([(r['sha'],r['normalized']['raw_net']) for r in growth])
   act=[r for r in growth if nu>0 and r['normalized']['chi']>1]
   if act:choices['normalized_net']=pick([(r['sha'],r['normalized']['net_shifted_physical']) for r in act])
   if adverse:choices['adverse_min_Pjoint']=pick([(r['sha'],-r['normalized']['Pjoint']) for r in adverse])
   g['predeclared_continuation_shortlist']=choices
   for why,sha in choices.items():
    key=f'{sha}_nu{nu}';s=seeds[sha]
    if key not in selected:selected[key]={'field_sha':sha,'nu':nu,'panel':panel,'count':n,'why':[]}
    selected[key]['why'].append(name+':'+why)
   groups[name]=g
# Retain all candidates, no global worst claim.
for k,v in selected.items():
 s=dict(seeds[v['field_sha']]);s['chosen']=dict(nu=v['nu'],U=s['U'],Z=s['Z'],A=s['A']);s['selection']=v
 json.dump(s,open(out/(k+'.json'),'w'),sort_keys=True)
report=dict(scope='Predeclared 80 distinct initial modal fields, 400 physical evaluations, all failures retained. Pareto and separate subset selectors on actual measured local tangents. No CDCL claim, no universal worst field or finite-history result yet.',pool_count=len(seeds),evaluation_count=len(allrows),passed=sum(r['status']=='passed' for r in allrows),failed=sum(r['status']!='passed' for r in allrows),groups=groups,shortlist=selected,all_candidates=[{k:v for k,v in r.items() if k!='physical'} for r in allrows],seed_metadata={k:{z:v for z,v in x.items() if z!='modes'} for k,x in seeds.items()})
json.dump(report,open(out/'summary.json','w'),sort_keys=True)
print('CERBERUS_POOL_SUMMARY',json.dumps({k:v for k,v in report.items() if k not in ('groups','all_candidates','seed_metadata','shortlist')}),flush=True)
for k,v in groups.items():print('CERBERUS_GROUP',k,json.dumps({j:q for j,q in v.items() if j!='all_objectives'}),flush=True)
