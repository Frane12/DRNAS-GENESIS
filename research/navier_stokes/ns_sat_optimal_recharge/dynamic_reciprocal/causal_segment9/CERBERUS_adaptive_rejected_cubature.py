#!/usr/bin/env python3
"""Frozen rejected CERBERUS input retry. Increase cubature only, preserve all original guards."""
import argparse,json,math,gc,traceback,types,inspect
from pathlib import Path
import numpy as np
from CERBERUS_frozen_modal_pool import *
import CORE_same_seed_refined_signed_physical_history as P
def audit_guard(ok,stage,l):
 if not ok:
  keys=('N','Nd','K','nu','Up','Z','Zp','A','stretch','Cpt','Cperr','geom_error','Beerror','geom_net','Beprime','Cpd','Berr')
  d={k:float(l[k]) for k in keys if k in l and isinstance(l[k],(int,float,np.number))}
  if stage=='quadratic_support':d.update(tail=float(np.linalg.norm(l['raw'][:,l['mask2']])),norm=float(np.linalg.norm(l['raw'])))
  if stage=='cubic_pressure_support':d.update(tail=float(np.linalg.norm(l['pth'][l['mask3']])),norm=float(np.linalg.norm(l['pth'])))
  raise AssertionError(dict(stage=stage,values=d))
def physical_at(Nd):
 src=inspect.getsource(P.physical)
 src=src.replace('Nd=max(96,((6*K+1+15)//16)*16);',f'Nd={Nd};assert Nd>6*K;')
 repl=[
 ('assert np.linalg.norm(raw[:,mask2])<1e-9*max(1.,np.linalg.norm(raw))','audit_guard(np.linalg.norm(raw[:,mask2])<1e-9*max(1.,np.linalg.norm(raw)),"quadratic_support",locals())'),
 ('assert abs(Up+2*nu*Z)<1e-9*max(1.,abs(Up))','audit_guard(abs(Up+2*nu*Z)<1e-9*max(1.,abs(Up)),"energy",locals())'),
 ('assert abs(Zp-2*(stretch-nu*A))<1e-9*max(1.,abs(Zp))','audit_guard(abs(Zp-2*(stretch-nu*A))<1e-9*max(1.,abs(Zp)),"enstrophy",locals())'),
 ('assert np.linalg.norm(pth[mask3])<1e-9*max(1.,np.linalg.norm(pth))','audit_guard(np.linalg.norm(pth[mask3])<1e-9*max(1.,np.linalg.norm(pth)),"cubic_pressure_support",locals())'),
 ('assert Be>0','audit_guard(Be>0,"entropy_positive",locals())'),
 ('assert abs(Cperr)<5e-8*max(1.,abs(Cpt))','audit_guard(abs(Cperr)<5e-8*max(1.,abs(Cpt)),"centered_covariance",locals())'),
 ]
 for a,b in repl:
  assert src.count(a)==1,(a,src.count(a));src=src.replace(a,b)
 ns=dict(vars(P),audit_guard=audit_guard);exec(compile(src,'original_physical_with_traced_guards.py','exec'),ns)
 return ns['physical']
def main():
 a=argparse.ArgumentParser();a.add_argument('--frozen',required=True);a.add_argument('--prior',required=True);a.add_argument('--out',required=True);a=a.parse_args()
 seeds={s['field_sha']:s for s in json.load(open(a.frozen))};pr=json.load(open(a.prior));assert pr['count']==16 and pr['panel']=='fixed_energy';out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
 rows=[]
 # First rejected minus-phase flat and radial families, selected before resolution results. Two viscosities.
 for family in (0,1):
  cand=next(c for c in pr['candidates'] if c['seed']['family_index']==family and c['seed']['sign']==-1);seed=cand['seed'];f=seeds[seed['field_sha']]
  assert f==seed and canonical(seed['modes'])==seed['field_sha']
  K=max(max(abs(z) for z in k) for k,v in seed['modes']);N=32;u=embed(seed['modes'],N)
  for nu in (.0001,0.):
   orig=next(r for r in cand['results'] if r['nu']==nu);assert orig['status']=='failed';rec=dict(seed=seed,nu=nu,prior=orig,attempts=[])
   for L in (96,128,160,192):
    try:
     r=physical_at(L)(u,N,K,0.,nu);d=normalized(r,nu);at=dict(grid=L,status='passed',physical=r,normalized=d)
    except Exception as e:at=dict(grid=L,status='failed',error=repr(e),traceback=traceback.format_exc())
    rec['attempts'].append(at);print('CERBERUS_ADAPTIVE_ATTEMPT',seed['field_sha'],nu,L,json.dumps({k:v for k,v in at.items() if k!='physical'}),flush=True);gc.collect()
   rec['status']='passed_original_guards' if any(r['status']=='passed' for r in rec['attempts']) else 'unresolved'
   passed=[r for r in rec['attempts'] if r['status']=='passed']
   if len(passed)>=2:
    x,y=passed[-2:];keys=('U','Z','A','P','Pprime','K','Kprime','p0','pw','geom_net','C0prime')
    rec['diagnostic_agreement']={k:abs(x['physical'][k]-y['physical'][k])/max(1.,abs(y['physical'][k])) for k in keys}
   rows.append(rec);json.dump(rows,open(out/'adaptive.json','w'),sort_keys=True)
 print('CERBERUS_ADAPTIVE_SUMMARY',json.dumps([{'sha':r['seed']['field_sha'],'nu':r['nu'],'status':r['status'],'passed_grids':[a['grid'] for a in r['attempts'] if a['status']=='passed'],'agreement':r.get('diagnostic_agreement')} for r in rows]),flush=True)
if __name__=='__main__':main()
