"""Independent arithmetic replay of stored endpoints and sampled Galerkin identities.
Does not rerun PDE integration or establish continuum spatial convergence.
"""
from pathlib import Path
from fractions import Fraction as F
import json, math
import numpy as np
ROOT=Path(__file__).parent
p=json.loads((ROOT/'cert.json').read_text());rr=p['records'];lo=[F(x['G_lower']) for x in rr];hi=[F(x['G_upper']) for x in rr]
assert len(rr)==8 and all(x<=y for x,y in zip(lo,hi))
checks=[lo[i]>hi[i+1] if i%2==0 else lo[i+1]>F(101,100)*hi[i] for i in range(7)]
assert all(checks)
rs=[json.loads(l) for l in (ROOT/'dns.jsonl').read_text().splitlines()];assert len(rs)==4
assert [(r['n'],r['dt'],r['pert']) for r in rs]==[(48,.025,0),(48,.025,.01),(64,.025,.01),(64,.0125,.01)]
rows=[a for r in rs for a in r['rows']];assert len(rows)==698
for r in rs:
 a=r['rows'];nu=r['nu'];assert all(x['E']>=y['E'] for x,y in zip(a,a[1:]));assert a[-1]['t']==8
 for x in a:
  assert all(math.isfinite(v) for k,v in x.items() if k!='Gbands')
  assert abs(x['Gdot']-2*(x['I']-nu*x['P']))<1e-10
  assert x['c']**2<=x['eta']+1e-12
  assert x['Gdot']/x['G']<=min(x['Q'],x['Qgeom'])+1e-12
  assert x['orth_u']<1e-12 and x['orth_w']<1e-12
  assert x['I_defect']<1e-12
  assert x['div']<1e-12
summ=[]
for r in rs:
 a=r['rows'];g=np.array([x['G'] for x in a]);d=np.array([x['Gdot'] for x in a]);t=np.array([x['t'] for x in a]);p=d>0;s=np.where(p&~np.r_[False,p[:-1]])[0];e=np.where(p&~np.r_[p[1:],False])[0]
 summ.append(dict(n=r['n'],dt=r['dt'],pert=r['pert'],samples=len(a),tailG=max(x['tailG'] for x in a),cfl=max(x['cfl'] for x in a),G0=g[0],G8=g[-1],episodes=[dict(t0=float(t[i]),t1=float(t[j]),ratio=float(g[j]/g[i]),completed=bool(i>0 and j<len(t)-1)) for i,j in zip(s,e)]))
assert [sum(q['completed'] for q in r['episodes']) for r in summ]==[3,2,2,2]
a,b=rs[2:];idx={round(x['t'],8):x for x in b['rows']};pairs=[(x,idx[round(x['t'],8)]) for x in a['rows'] if round(x['t'],8) in idx]
space=list(zip(rs[1]['rows'],rs[2]['rows']));mx=lambda pairs:max(abs(x['G']-y['G'])/max(x['G'],y['G']) for x,y in pairs)
out=dict(exact_endpoint_checks=sum(checks),certified_gain_intervals=[[str(lo[i+1]/hi[i]),str(hi[i+1]/lo[i])] for i in (1,3,5)],samples=len(rows),dns=summ,dt_common_samples=len(pairs),dt_max_rel_G=mx(pairs),spatial_max_rel_G=mx(space),orth_u=max(x['orth_u'] for x in rows),orth_w=max(x['orth_w'] for x in rows),I_defect=max(x['I_defect'] for x in rows),max_div=max(x['div'] for x in rows),status='PASS stored arithmetic; R3 UNKNOWN; spatial convergence NOT_ESTABLISHED')
print(json.dumps(out,indent=2))
