#!/usr/bin/env python3
"""Actual Galerkin tracks: diagnostics and complete/partial event brackets."""
import csv,json,hashlib
import numpy as np
from pathlib import Path
root=Path(__file__).parent
rows={}
for p in sorted(root.glob('n*')):
 if not p.is_dir() or not (p/'history.csv').exists():continue
 raw=(p/'history.csv').read_bytes(); a=np.genfromtxt(p/'history.csv',delimiter=',',names=True)
 t=a['t'];R=a['P']/a['D'];Ydots=a['Ydot'];Rd=a['Pdot']*a['D']-a['P']*a['Ddot']
 crossings=lambda v:[list(map(float,t[i:i+2])) for i in np.flatnonzero((v[:-1]>0)&(v[1:]<=0))]
 val=lambda i:{k:float(a[k][i]) for k in a.dtype.names if k!='step'}|{'ratio':float(R[i]),'log_margin_loss_from_ratio_crest':float(np.log(np.max(R[:i+1])/R[i]))}
 rs=np.flatnonzero((a['Z'][:-1]<2*a['Z'][0])&(a['Z'][1:]>=2*a['Z'][0]))
 prescs=np.diff(a['prms'])/np.diff(t); pr_avg=(a['prms_dot'][1:]+a['prms_dot'][:-1])/2
 rows[p.name]=dict(sha256=hashlib.sha256(raw).hexdigest(),steps=len(t)-1,first=val(0),last=val(len(t)-1),
                   crest=val(int(np.argmax(R))),ratio_turns=crossings(Rd),Ydot_turns=crossings(Ydots),Y_turns=crossings(a['Y']),
                   pressure_turns=crossings(a['prms_dot']),doubling_brackets=[list(map(float,t[i:i+2])) for i in rs],
                   positive_Ydot_count=int(np.sum(Ydots>0)),min_Ydot=float(min(Ydots)),min_Y=float(min(a['Y'])),
                   max_tail=float(max(a['tail'])),tail_stop=bool(a['tail'][-1]>.005),
                   max_abs_energy_tangent_error=float(max(abs(a['energy_residual']))),
                   pressure_norm_derivative_secant_relative_error=float(np.max(abs(prescs-pr_avg))/max(abs(pr_avg))),
                   energy_trapezoid_error=float(a['E'][-1]-a['E'][0]+np.trapezoid(2*.01*a['Z'],t)))
 # Interpolation for diagnostics only, no claim of matched full-field norm.
 rows[p.name]['common_sample_values']={str(tt):{k:float(np.interp(tt,t,a[k])) for k in ['Z','P','D','Y','Ydot','prms_dot','Dddot','tail']} for tt in [.003,.005,.008,.01,.012] if t[-1]>=tt}
 print(p.name,'Z ratio',a['Z'][-1]/a['Z'][0],'R',R.max(),'->',R[-1],'min Ydot',min(Ydots),'tail',a['tail'][-1], 'doublings',rows[p.name]['doubling_brackets'],'pturn',rows[p.name]['pressure_turns'],flush=True)
(root/'analysis.json').write_text(json.dumps(rows,indent=2)+'\n')
