#!/usr/bin/env python3
"""Recompute stored full norm envelopes and independently replay all scalar rows.

DNS observations are separately compared, not promoted to interval certificates.
Use --rebuild to regenerate all five source references from original data.
"""
import argparse,hashlib,json,sys
from pathlib import Path
from fractions import Fraction as Q
import build_cases as b
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[4]
sys.path.insert(0,str(ROOT/'runtime/core'))
from integration.runtime import Budget,digest
from integration.ns_residual_audit import audit


def main():
 p=argparse.ArgumentParser();p.add_argument('--rebuild',action='store_true');args=p.parse_args()
 data=HERE/'validation'
 def read(name):return json.loads((data/name).read_text())
 assert hashlib.sha256(Path(b.g.__file__).read_bytes()).hexdigest()==b.PIN
 proposal=json.loads((ROOT/'runtime/developer_kit/examples/ns_fluid_frontier.json').read_text())
 baseline=read('baseline.json');comparison=[]
 for i,t in enumerate(proposal['task']['tasks'],1):
  ref=read(f'case{i}_reference.json');assert b.convert(ref)==t
  if args.rebuild:assert json.loads(json.dumps(b.g.run(Q(ref['nu']),Q(ref['amp']),Q(ref['h']),ref['steps'],ref['geometry'])))==ref
  cert=read(f'case{i}_residual_certificate.json');checked=audit(t,cert,Budget(20))
  stored=read(f'case{i}_residual_audit.json')
  for key in ['error_upper','time_covered','integrated_gradient_upper']:
   assert checked[key]==stored[key],(i,key)
  old=Q(baseline[i-1]['endpoint_candidate']);new=Q(checked['error_upper'])
  row={'case':i,'outcome':stored['outcome'],'time_covered':checked['time_covered'],'new_upper':str(new)}
  if baseline[i-1]['pass'] and checked['outcome']=='CONDITIONAL_ENVELOPE':
   row.update(original_upper=str(old),reduction_percent=float(100*(1-new/old)))
  comparison.append(row)
 t=read('new_request.json')['task'];assert b.convert(read('new_case.json'))==t
 cert=read('new_residual_certificate.json');checked=audit(t,cert,Budget(20))
 assert checked['outcome']=='CONDITIONAL_ENVELOPE'
 endpoints={}
 for row in cert['rows']:
  if Q(row['hi'])==1:endpoints[row['segment']]=float(Q(row['error_upper']))
 dns=[read(name) for name in ['new_dns16.json','new_dns16fine.json','new_dns24.json']]
 ratios=[]
 for run in dns:
  for i,row in enumerate(run['rows']):
   assert row['Xminus1']<endpoints[i]
   ratios.append(row['Xminus1']/endpoints[i])
 diffs=[max(abs(a['Xminus1']-c['Xminus1']) for a,c in zip(dns[0]['rows'],dns[1]['rows'])),
        max(abs(a['Xminus1']-c['Xminus1']) for a,c in zip(dns[1]['rows'],dns[2]['rows']))]
 result={'scope':'Exact scalar implications conditional on full norm envelopes; floating periodic DNS is a numerical cross-check, not R3 proof.',
  'original_cases':comparison,'new_case':{'nu':t['viscosity'],'T':checked['time_covered'],'error_upper':checked['error_upper'],
  'dns_runs':3,'endpoints':len(ratios),'max_endpoint_ratio':max(ratios),'time_refinement_max_X_difference':diffs[0],
  'space_refinement_max_X_difference':diffs[1],'max_tail_fraction':[r['max_tail_fraction'] for r in dns]},
  'continuation':{'status':read('continuation.json')['status'],'time_covered':[r['result']['time_covered'] for r in read('continuation.json')['cycles']]},
  'continuum_R3':'UNKNOWN','proof_memory_admission':False}
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()
