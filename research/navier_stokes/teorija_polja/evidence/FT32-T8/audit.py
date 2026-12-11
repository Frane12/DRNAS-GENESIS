import json, hashlib, zipfile
from pathlib import Path
import numpy as np
ROOT=Path(__file__).parent
out=[]
for p in sorted(ROOT.glob('run*.json')):
 d=json.loads(p.read_text());r=d['rows']; t=np.array([a['t'] for a in r]); E=np.array([a['E'] for a in r]); P=np.array([a['pressure'] for a in r]); V=np.array([a['viscous_flux'] for a in r]); D=np.array([a['diss'] for a in r]); J=P+V; F=J-D; ge=np.array([a['gridE'] for a in r]); gd=np.array([a['gridD'] for a in r]); integ=lambda a:np.trapezoid(a,t,axis=0)
 # Two independent volume-side estimates of net outward boundary transport,
 # agreeing in exact continuum; discrepancy is a diagnostic, not error bound.
 Qinside=-np.cumsum(J,axis=1); Qoutside=J.sum(axis=1)[:,None]-np.cumsum(J,axis=1)
 out.append(dict(file=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),nu=d['nu'],nx=d['nx'],dt=d['dt'],particles=d['particles'],samples=len(t),global_energy_initial=float(ge[0]),global_energy_final=float(ge[-1]),global_energy_defect_relative=float(abs(ge[-1]-ge[0]+integ(gd))/ge[0]),particle_energy_final_defect_relative=float(E[-1].sum()/ge[-1]-1),integrated_boundary_closure=float(integ(J.sum(axis=1))),integrated_outward_inner=integ(Qinside).tolist(),integrated_outward_outer=integ(Qoutside).tolist(),groups=[dict(distance=[i,i+1],E_initial=float(E[0,i]),E_final=float(E[-1,i]),E_peak=float(E[:,i].max()),peak_t=float(t[E[:,i].argmax()]),J_integral=float(integ(J)[i]),D_integral=float(integ(D)[i]),positive_J=int((J[:,i]>0).sum()),positive_F=int((F[:,i]>0).sum()),F_final=float(F[-1,i]),cross_down=[[float(t[j]),float(t[j+1]),float(F[j,i]),float(F[j+1,i])] for j in np.flatnonzero((F[:-1,i]>0)&(F[1:,i]<0))],budget_defect=float(E[-1,i]-E[0,i]-integ(F)[i])) for i in range(8)]))
(ROOT/'summary.json').write_text(json.dumps(out,indent=2))
