#!/usr/bin/env python3
"""Frozen CORE512 result reducer. No changes to field generation or acceptance."""
import json,sys,glob,math
from fractions import Fraction
from pathlib import Path
files=sorted(Path(sys.argv[1]).rglob('result-f*.json'));rows=[];shards=[]
for p in files:
 d=json.loads(p.read_text());shards.append((d['family'],d['shard_sha'],len(d['rows'])));rows+=d['rows']
if len(rows)!=512 or len({r['id'] for r in rows})!=512:raise SystemExit(f'partial {len(rows)} rows; no complete claim')
status={};fails=[];stats={};nom=[];active=[]
for r in rows:
 status[r['status']]=status.get(r['status'],0)+1
 if r['status']!='PASS_NUMERIC':fails.append(r['id'])
 if 'terms' not in r:continue
 bestrow=None
 for k,x in r['terms'].items():
  s=stats.setdefault(k,dict(rows=0,grid_fail_rows=0,alternate_fail_rows=0,grid_fail_terms={},alternate_fail_terms={},scalar_pass_mixed=0,scalar_pass_leaf_caught=0,scalar_pass_sign_caught=0,scalar_pass_buried=0,ratio_rows_nominal={v:0 for v in ['1000000','1000000000','1000000000000']},ratio_rows_discrepancy_lower={v:0 for v in ['1000000','1000000000','1000000000000']}))
  s['rows']+=1;s['grid_fail_rows']+=bool(x['grid_fail']);af=set(x['base']['alternate_fail']+x['refine']['alternate_fail']);s['alternate_fail_rows']+=bool(af)
  for t in x['grid_fail']:s['grid_fail_terms'][t]=s['grid_fail_terms'].get(t,0)+1
  for t in af:s['alternate_fail_terms'][t]=s['alternate_fail_terms'].get(t,0)+1
  m=x['mutation']
  for key in ['scalar_pass_mixed','scalar_pass_leaf_caught','scalar_pass_sign_caught','scalar_pass_buried']:s[key]+=m[key]
  for kk,vs in m['requested_threshold_counts'].items():
   s['ratio_rows_nominal'][kk]+=bool(vs['nominal']);s['ratio_rows_discrepancy_lower'][kk]+=bool(vs['discrepancy_lower'])
  b=m.get('best') or {};score=(m['scalar_pass_leaf_caught'], b.get('discrepancy_lower',0.), b.get('ratio_nominal') or 0.)
  candidate=dict(id=r['id'],family=r['family'],field_sha=r['field_sha'],K=r['K'],key=k,score=score,mutation=m['best'],status=r['status'])
  if bestrow is None or tuple(score)>tuple(bestrow['score']):bestrow=candidate
  nu=float(k.split(':')[1]);idx=[.01,.0001,.000001,1e-8,0.].index(nu);chi=r['exact']['chi'][idx]
  if chi and Fraction(chi)>1:active.append(candidate|{'chi_exact':chi})
 if bestrow:nom.append(bestrow)
nom=sorted(nom,key=lambda x:tuple(x['score']),reverse=True)
active=sorted(active,key=lambda x:tuple(x['score']),reverse=True)
out=dict(schema='CORE512-summary-v1',shards=shards,rows=512,status=status,FAIL_ids=fails,terms=stats,top_mutation_diagnostics=nom[:16],top_active_adversary=active[:16],scope='Numerical raw 7+5 convergence and actual multi-sign mutation diagnostic; discrepancy_lower is not a rigorous continuum interval. Exact pair certificate separate. No GR.')
print('CORE512_FULL_SUMMARY',json.dumps(out,sort_keys=True),flush=True);Path('core512_summary.json').write_text(json.dumps(out,indent=2,sort_keys=True))
