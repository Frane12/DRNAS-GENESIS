"""Postprocess the executed DQ histories; exact scalar maximum and sampled geometric caps."""
from fractions import Fraction as F
from random import Random
import json, math
from pathlib import Path
p=Path(__file__).parent
rng=Random(41632)
for i in range(2000):
 x=F(rng.randint(0,200),rng.randint(1,100));a=F(rng.randint(0,100),rng.randint(1,100));b=F(rng.randint(1,100),rng.randint(1,100))
 assert a*x**3-b*x**4<=F(27,256)*a**4/b**3
 if a:
  t=b*x/a
  assert 27-256*t**3+256*t**4==(4*t-3)**2*(16*t*t+8*t+3)>=0
  assert a*(3*a/(4*b))**3-b*(3*a/(4*b))**4==F(27,256)*a**4/b**3
cases=[json.loads((p/f'part{i}.json').read_text()) for i in range(12)];nu=.02
summary={'scope':'normalized T3 retained Fourier Galerkin; no continuum certificate; R3 OPEN','nu':nu,'L':1.5,'T':.05,'exact_gram':json.loads((p/'exact.json').read_text()),'exact_young':2000,'stage_counts':{'nondegenerate':sum(x['nondegenerate'] for x in cases),'degenerate':sum(x['degenerate'] for x in cases)},'max_defects':{k:max(x['defects'][k] for x in cases) for k in cases[0]['defects']},'sampled_gamma_checks':0,'sampled_gamma_slack_min':None,'cases':[]}
for x in cases:
 a,b=x['rows'][0],x['rows'][-1];i=b['integrals'];gs=[];cs=[];sl=[]
 for r in x['rows']:
  if r['Q']<=1e-22*max(1,r['D']):continue
  g=r['V']/r['R']; assert -1e-12<=g<=1+1e-12
  c=r['mass']*g*r['N2']/(4*nu**2*r['X']); slack=g*r['N2']/(4*nu)-(r['P']-nu*r['R']);assert slack>=-1e-10
  gs.append(g);cs.append(c);sl.append(slack);summary['sampled_gamma_checks']+=1
 if sl: summary['sampled_gamma_slack_min']=min(sl) if summary['sampled_gamma_slack_min'] is None else min(summary['sampled_gamma_slack_min'],min(sl))
 summary['cases'].append(dict(n=x['n'],dt=x['dt'],kind=x['kind'],P0=a['P'],N2_0=a['N2'],V0=a['V'],P_T=b['P'],V_T=b['V'],X_T=b['X'],Y0=a['Y'],YT=b['Y'],X_integral=i[2],source_integral=i[3],mR_integral=i[4],simple_bound=((a['Y']-b['Y'])/2+i[5])/nu,gamma0=gs[0] if gs else None,gammaT=gs[-1] if gs else None,gamma_max=max(gs) if gs else None,chi_N_max=max(cs) if cs else None,chi_N_final=cs[-1] if cs else None))
(p/'summary.json').write_text(json.dumps(summary,indent=2)); print(json.dumps(summary,separators=(',',':')))
