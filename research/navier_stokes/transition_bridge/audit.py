import argparse,csv,json
from pathlib import Path
import numpy as np
Q=('P','D','H','E','Z','R','tail_D','tail_Z')
B=('P','D','H','Bstock','W','pressure','mixed_C','vector_heat','longitudinal_heat','record_normalizer','projected_rate','full_eulerian_rate')
def load(p):
 with open(p) as f:return [{k:(v=='True' if v in ('True','False') else float(v)) for k,v in row.items()} for row in csv.DictReader(f)]
def audit(p):
 r=json.loads((p/'run.json').read_text())
 g=load(p/'global.csv');s=load(p/'signed.csv')
 if not g:return dict(meta=r)
 for i,a in enumerate(g):
  assert abs(a['H']-(a['P']-a['D']))<1e-12
  assert abs(a['R']-a['P']/a['D'])<1e-12
  if i:assert a['E']<=g[i-1]['E']+1e-10
  assert a['eligible']==(a['tail_D']<=.05 and a['tail_Z']<=.01)
 for a in s:
  assert abs(a['full_stock_rate']-sum(a[k] for k in ('pressure','mixed_C','vector_heat','longitudinal_heat','record_normalizer')))<1e-11
  assert abs(a['projected_rate']-a['full_eulerian_rate']-a['signed_projection_defect'])<1e-11
  assert abs(a['full_stock_rate']-a['full_eulerian_rate']-a['quadrature_defect'])<1e-11
 cross=[]
 for a,b in zip(g,g[1:]):
  if (a['H']>0)!=(b['H']>0):
   cross.append(dict(bracket=[a['t'],b['t']],direction='up' if b['H']>0 else 'down',tail_D=[a['tail_D'],b['tail_D']],both_eligible=a['eligible'] and b['eligible']))
 i=next((i for i,a in enumerate(g) if not a['eligible']),len(g))
 m=max(g,key=lambda a:a['H'])
 step=load(p/'steps.csv')
 if r['termination']!='in_progress':assert step[-1]['step']==r['nsteps'] and abs(step[-1]['t']-g[-1]['t'])<1e-10
 return dict(meta=r,first=g[0],last=g[-1],prefix_eligible_last=g[i-1],peak_H=m,H_cross=cross,
  sampled_nonpositive_H_count=sum(a['H']<=0 for a in g),rows=len(g),signed_rows=len(s),
  max_tail_D=max(a['tail_D'] for a in g),max_tail_Z=max(a['tail_Z'] for a in g),
  max_proj_B=max((abs(a['signed_projection_defect']) for a in s),default=None),
  max_quad_B=max((abs(a['quadrature_defect']) for a in s),default=None),
  dt_range=[min((a['dt'] for a in step),default=None),max((a['dt'] for a in step),default=None)])
def comp(a,b,fields,eligible=False):
 y={round(r['t'],9):r for r in b}; pairs=[(r,y[round(r['t'],9)]) for r in a if round(r['t'],9) in y]
 def q(r):
  return r['tail_D']<=.05 and r['tail_Z']<=.01
 if eligible:
  i=next((i for i,(r,s) in enumerate(pairs) if not(q(r) and q(s))),len(pairs));pairs=pairs[:i]
 return dict(n=len(pairs),end=pairs[-1][0]['t'] if pairs else None,max_abs={k:max(abs(x[k]-y[k]) for x,y in pairs) for k in fields} if pairs else {})
parser=argparse.ArgumentParser();parser.add_argument('--primary',required=True,type=Path);parser.add_argument('--half',type=Path);parser.add_argument('--n64',required=True,type=Path);args=parser.parse_args()
a,h,c=args.primary,args.half,args.n64
r={'main':audit(a),'matched_N64':{mode:comp(load(a/'global.csv'),load(c),Q,mode=='eligible') for mode in ('all','eligible')},'matched_N64_B':{mode:comp(load(a/'signed.csv'),load(c),B,mode=='eligible') for mode in ('all','eligible')}}
if h is not None and (h/'global.csv').exists():
 r['half']=audit(h)
 r['matched_half']={mode:comp(load(a/'global.csv'),load(h/'global.csv'),Q,mode=='eligible') for mode in ('all','eligible')}
 r['matched_half_B']={mode:comp(load(a/'signed.csv'),load(h/'signed.csv'),B,mode=='eligible') for mode in ('all','eligible')}
print(json.dumps(r,indent=2))
