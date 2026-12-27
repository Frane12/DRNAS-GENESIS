#!/usr/bin/env python3
"""Frozen failure diagnosis; no original criteria/field changes."""
import json,sys,gc
from pathlib import Path
from fractions import Fraction
from core512_direct_mutation_audit import grid,LEAF,close
root=Path(sys.argv[1]);manifest=Path(sys.argv[2]);out=[]
for fin in sorted(root.rglob('result-f*.json')):
 d=json.loads(fin.read_text());fid=fin.stem.split('f')[-1];sh=json.loads((manifest/f'core512_f{fid}.json').read_text());F={x['id']:x for x in sh['fields']}
 failures=[x for x in d['rows'] if x['status']=='FAIL_NUMERIC' and 'terms' in x];selected=failures[:1]
 if fid=='3':selected+=next(([x] for x in failures if x['meta'].get('requested_cancellation')==10**12 and x not in selected),[])
 if fid=='5':selected+=next(([x] for x in failures if x['meta'].get('stealth_delta')=='1/1000000000000000' and x not in selected),[])
 for row in selected:
  f=F[row['id']];assert f['field_sha']==row['field_sha'];L=max(24,6*f['K']+2);a=grid(f,L+32);gc.collect();b=grid(f,L+48);gc.collect()
  o=dict(id=row['id'],family=row['family'],field_sha=row['field_sha'],original_status=row['status'],grids=[L,L+16,L+32,L+48],terms={})
  ef=row['exact'];Pex=float(Fraction(ef['P']))
  o['P_exact']=ef['P'];o['P_samples']=[row['grid_summary'][0]['p']*row['grid_summary'][0]['Z'],row['grid_summary'][1]['p']*row['grid_summary'][1]['Z'],a['p']*a['Z'],b['p']*b['Z']]
  o['P_abs_error']=[abs(x-Pex) for x in o['P_samples']]
  for k,x in row['terms'].items():
   orig=x['refine'];t=a['values'][k];u=b['values'][k]
   o['terms'][k]=dict(original_grid_fail=x['grid_fail'],original_alternate_fail=list(sorted(set(x['base']['alternate_fail']+x['refine']['alternate_fail']))),third=t,fourth=u,refine_to_third_fail=[LEAF[i] for i,(l,r) in enumerate(zip(orig['leaf'],t['leaf'])) if not close(l,r)],third_to_fourth_fail=[LEAF[i] for i,(l,r) in enumerate(zip(t['leaf'],u['leaf'])) if not close(l,r)],absolute_deltas=[abs(l-r) for l,r in zip(t['leaf'],u['leaf'])])
  o['refined_control_status']='PASS_NUMERIC' if all(not x['third_to_fourth_fail'] and not x['third']['alternate_fail'] and not x['fourth']['alternate_fail'] for x in o['terms'].values()) else 'FAIL_NUMERIC'
  out.append(o)
  failcounts={};altcounts={}
  for k,x in o['terms'].items():
   for name in x['third_to_fourth_fail']:failcounts[name]=failcounts.get(name,0)+1
   for name in set(x['third']['alternate_fail']+x['fourth']['alternate_fail']):altcounts[name]=altcounts.get(name,0)+1
  print('CORE512_REFINED_FAILURE',json.dumps(dict(id=o['id'],grids=o['grids'],status=o['refined_control_status'],failed_terms=failcounts,alternate_fail_terms=altcounts,P_abs_error=o['P_abs_error'])),flush=True)
  Path('core512_refined_failures.json').write_text(json.dumps(out,allow_nan=False))
print('CORE512_REFINED_FINISH',len(out),flush=True)
