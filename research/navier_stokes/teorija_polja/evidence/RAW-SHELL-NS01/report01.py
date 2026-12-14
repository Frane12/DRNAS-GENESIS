"""Aggregate completed numerical checks without treating them as proof."""
from pathlib import Path
import json
from clock01 import clock
from shell01 import dump

def read(f):return json.loads(Path(f+'.json').read_text())
ar,fr,re,cl=[read(f) for f in ('archive','fresh','refine','clock')]
runs=fr['rows']+re['rows']+cl['rows']
all_rows=ar['rows']+runs
assert [len(x['rows']) for x in (ar,fr,re,cl)]==[128,508,102,152]
assert len(all_rows)==890
for r in all_rows:
    assert r['cost']<=r['variance_cost']+1e-8 and r['margin']>=-1e-8
assert read('exact')['failures']==0
def gains(ss):
    v=[100*(1-r['one_sided_cost']/r['raw_cost']) for r in ss]
    return [min(v),max(v)]
def pick(tag,k):
    return next(s for s in ar['summary'] if s['tag']==tag and s['K']==k)
old=[]
for k in (22,23):
    aa,bb,cc=[pick(t,k) for t in ('n96','n96fine','n128fine')]
    assert all(r['full']==1 for r in [aa,bb,cc])
    a,b,c=(r['signed_max'] for r in (aa,bb,cc))
    old.append(dict(K=k,n96=a,n96fine=b,n128fine=c,time_percent_of_n96=100*(b-a)/a,
                    space_percent_of_n96fine=100*(c-b)/b))
ss=fr['summary']+re['summary']
cvs=[clock([r for r in runs if r['tag']==tag]) for tag in sorted({r['tag'] for r in runs})]
assert len(cvs)==12
out=dict(scope='periodic volume means, time quadrature, no universal or continuum bound',
         global_R3='OPEN',uniform_cost='OPEN',exact=read('exact'),archive_windows=old,
         archive_rows=len(ar['rows']),integrations=len(cvs),trajectory_rows=len(runs),
         max_identity_defect=max(x['defect'] for x in all_rows),
         min_margin=min(x['margin'] for x in all_rows),
         max_checked_operator_defect=max(x['adv_defect'] or 0. for x in all_rows),
         direct_cost_reduction_percent=gains(ss),
         archive_cost_reduction_percent=gains([s for s in ar['summary'] if s['tag']!='n128cut96']),
         strong_max_sigma=max(x['sigma'] for x in cvs if not x['tag'].endswith('-weak')),
         clocks=cvs,control_Jb=fr['control_Jb'],
         refinement=[dict(a=p['a'],b=p['b'],delta=p['delta_end'],values=p['integral_end'])
                     for p in fr['pairs']+re['pairs']])
dump('report.json',out)
print('SHELL_REPORT',json.dumps({k:v for k,v in out.items() if k!='clocks'},allow_nan=False))
