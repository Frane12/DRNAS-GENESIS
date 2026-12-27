#!/usr/bin/env python3
"""Read ORIGINAL frozen manifest only; no floating regeneration. Adaptive same-state spherical diagnostics."""
import argparse,json,traceback,gc
from pathlib import Path
from CERBERUS_frozen_modal_pool import *
from CERBERUS_adaptive_rejected_cubature import physical_at
def main():
 a=argparse.ArgumentParser();a.add_argument('--frozen',required=True);a.add_argument('--count',type=int,required=True);a.add_argument('--panel',required=True);a.add_argument('--family',type=int,default=0);a.add_argument('--sign',type=int,default=-1);a.add_argument('--out',required=True);a=a.parse_args()
 seeds=json.load(open(a.frozen));s=next(x for x in seeds if x['independent_active_vectors']==a.count and x['panel']==a.panel and x['family_index']==a.family and x['sign']==a.sign)
 assert canonical(s['modes'])==s['field_sha'];K=max(max(abs(z) for z in k) for k,v in s['modes']);N=32;u=embed(s['modes'],N)
 out=Path(a.out);out.mkdir(exist_ok=True,parents=True);rows=[]
 for nu in (.0001,0.):
  rec=dict(seed=s,nu=nu,attempts=[])
  for L in (96,128,160,192,224):
   try:
    r=physical_at(L)(u,N,K,0.,nu);d=normalized(r,nu);at=dict(grid=L,status='passed',physical=r,normalized=d)
   except Exception as e:at=dict(grid=L,status='failed',error=repr(e),traceback=traceback.format_exc())
   rec['attempts'].append(at);print('CERBERUS_MANIFEST_ADAPTIVE_ATTEMPT',s['field_sha'],nu,L,json.dumps({k:v for k,v in at.items() if k!='physical'}),flush=True);gc.collect()
   q=[r for r in rec['attempts'] if r['status']=='passed']
   if len(q)>=2:
    x,y=q[-2:];keys=('U','Z','A','P','Pprime','K','Kprime','p0','pw','geom_net','C0prime')
    rec['diagnostic_agreement']={k:abs(x['physical'][k]-y['physical'][k])/max(1.,abs(y['physical'][k])) for k in keys}
    if max(rec['diagnostic_agreement'].values())<1e-6:break
  q=[r for r in rec['attempts'] if r['status']=='passed'];rec['status']='matched_original_guards' if len(q)>=2 and max(rec['diagnostic_agreement'].values())<1e-6 else 'unresolved'
  rows.append(rec);json.dump(rows,open(out/'adaptive.json','w'),sort_keys=True)
 print('CERBERUS_MANIFEST_ADAPTIVE_SUMMARY',json.dumps([{'sha':r['seed']['field_sha'],'nu':r['nu'],'status':r['status'],'passed_grids':[a['grid'] for a in r['attempts'] if a['status']=='passed'],'agreement':r.get('diagnostic_agreement')} for r in rows]),flush=True)
if __name__=='__main__':main()
