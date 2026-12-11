"""Replay sampled FT31-H directional bound; not a convergence or PDE certificate."""
import json, sys, math
from pathlib import Path
import numpy as np
p=Path(sys.argv[1])
r=json.loads(p.read_text().splitlines()[-1]); rows=r['rows']; t=np.array([x['t'] for x in rows]);g=np.array([x['G'] for x in rows]);d=np.array([x['Gdot'] for x in rows])
assert len(rows)==121 and abs(t[-1]-r['H'])<1e-12
assert all(x['E']>=y['E']-1e-12 for x,y in zip(rows,rows[1:]))
for x in rows:
 assert all(math.isfinite(v) for k,v in x.items() if k!='Gbands')
 assert abs(x['G']-x['Gh']-x['Gz'])<1e-9
 assert abs(x['Gdot']-2*(x['I']-r['nu']*x['P']))<1e-10
 assert x['Gdot']<=min(x['Gdot_bound'],x['Gdot_splitbound'])+1e-9
 assert x['Gdot']/x['G']<=min(x['Q'],x['Qgeom'])+1e-10
 assert x['div']<1e-11 and x['orth_u']<1e-10 and x['orth_w']<1e-10
 assert x['I_defect']<1e-10 and x['c']**2<=x['eta']+1e-10
pos=d>0; st=np.where(pos&~np.r_[False,pos[:-1]])[0]; en=np.where(pos&~np.r_[pos[1:],False])[0]
out={'n':r['n'],'dt':r['dt'],'samples':len(rows),'episodes':[dict(t0=float(t[i]),t1=float(t[j]),ratio=float(g[j]/g[i]),completed=bool(i>0 and j<len(t)-1),next_t=float(t[j+1]) if j<len(t)-1 else None) for i,j in zip(st,en)],'G_at_8':float(g[np.argmin(abs(t-8))]),'G_at_12':float(g[-1]),'max_tailG':max(x['tailG'] for x in rows),'max_fixed20_tail':max(x['tailG_fixed20'] for x in rows),'max_vertical_fraction':max(x['Gz']/x['G'] for x in rows),'max_defect_directional':max(x['Gdot']-x['Gdot_bound'] for x in rows),'max_defect_split':max(x['Gdot']-x['Gdot_splitbound'] for x in rows),'max_div':max(x['div'] for x in rows),'max_cfl':max(x['cfl'] for x in rows),'status':'sampled arithmetic PASS; convergence and R3 UNKNOWN'}
print(json.dumps(out,indent=2))
