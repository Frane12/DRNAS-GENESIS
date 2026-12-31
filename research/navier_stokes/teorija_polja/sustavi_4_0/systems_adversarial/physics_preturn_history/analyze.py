#!/usr/bin/env python3
"""Archived DRNAS MAC histories, no new integration; scan every completed positive Y excursion."""
import glob,csv,zipfile,hashlib,sys,json
import numpy as np
from pathlib import Path
paths=sys.argv[1:] or [glob.glob(s)[0] for s in ['library-read-4*/*.zip','library-read-i*/*.zip','library-read-67*/*.zip']]
out=[]
for file in paths:
 with zipfile.ZipFile(file) as z:
  raw=z.read('history.csv'); rows=list(csv.DictReader(raw.decode().splitlines()))
  x=lambda key:np.array([float(r[key]) for r in rows])
  t,Z,P,D,Y,Pd,Dd,Yd,Hs,stretch,vo,vs,rem,omega=[x(k) for k in ['t','enstrophy_mean','P_mac','D','Y','Pdot_mac','Ddot','Ydot','pressure_signed','stretch2','visc_omega','visc_strain','R_mac','omega_max']]
  ratio=P/D
  relative=Pd*D-P*Dd
  # Signed channel closure: R_mac is a measured remainder, not a physical pressure contribution.
  sources=stretch+Hs+vo+vs+x('R_center')+rem
  # The recorded R_mac converts the center derivative to the MAC derivative.
  pc=x('Pdot_center')
  # Check each trace as saved, keep all short/weak excursions.
  pos=Y>0; starts=np.flatnonzero(pos & ~np.r_[False,pos[:-1]]); ends=np.flatnonzero(pos & ~np.r_[pos[1:],False])
  br=lambda i:[float(t[i]),float(t[i+1])] if 0<=i<len(t)-1 else None
  def cross(a,l,r,sign=1):
   # Negative to nonnegative for sign=1, positive to nonpositive for sign=-1.
   return [br(i) for i in range(l,r) if sign*a[i]<0<=sign*a[i+1]]
  es=[]
  for a,b in zip(starts,ends):
   # Complete only when known previous and following nonpositive nodes.
   if a==0 or b==len(t)-1: es.append(dict(complete=False,start=float(t[a]),end_observed=float(t[b]),nodes=int(b-a+1),ratio_peak_time=float(t[a+np.argmax(ratio[a:b+1])]),ratio_max_value=float(np.max(ratio[a:b+1])),relative_turns=cross(relative,a-1,b,-1) if a>0 else cross(relative,a,b,-1),Ydot_turns=cross(Yd,max(a-1,0),b,-1),final_Y=float(Y[b])));continue
   r=b+1
   def imax(v):return a+int(np.argmax(v[a:r+1]))
   def times(i): return float(t[i])
   j,k,l=imax(ratio),imax(Y),imax(Z)
   def vals(i):
    # F'/F - Y/Z and D'/D - Y/Z are normalized production and scale rates,
    # conditional on the archived MAC Y approximating the true Z' (not exact continuum).
    return dict(t=float(t[i]),P=float(P[i]),D=float(D[i]),Y=float(Y[i]),Pdot=float(Pd[i]),Ddot=float(Dd[i]),P_log_rate=float(Pd[i]/P[i]),D_log_rate=float(Dd[i]/D[i]),pressure_signed=float(Hs[i]),k2=float(D[i]/(2*float(rows[0]['nu'])*Z[i])),alpha=float(P[i]/(2*Z[i])))
   c=dict(complete=True,entrance=br(a-1),exit=br(b),nodes=int(b-a+1),gain=float(Z[l]/Z[a]-1),
          ratio_max=times(j),ratio_max_value=float(ratio[j]),Y_max=times(k),Z_max=times(l),
          at_ratio_crest=vals(j),at_Y_crest=vals(k),at_exit_left=vals(b),ratio_max_lead=float(t[l]-t[j]),Y_max_lead=float(t[l]-t[k]),
          pressure_sign_at_entry=float(Hs[a]),pressure_sign_at_exit=float(Hs[b]),
          pressure_neg_cross=cross(Hs,a-1,b,-1),relative_turns=cross(relative,a-1,b,-1),
          Ydot_turns=cross(Yd,a-1,b,-1),Pdot_turns=cross(Pd,a-1,b,-1),
          Ddot_positive_fraction=float(np.mean(Dd[a:r]>0)),
          Ddot_min=float(np.min(Dd[a:r])),P_at_exit=float(P[b]),D_at_exit=float(D[b]),
          Pdot_at_exit=float(Pd[b]),Ddot_at_exit=float(Dd[b]),pressure_at_exit=float(Hs[b]),stretch_at_exit=float(stretch[b]),visc_omega_at_exit=float(vo[b]),visc_strain_at_exit=float(vs[b]),Rcenter_at_exit=float(x('R_center')[b]),Rmac_at_exit=float(rem[b]),
          sampled_Ydot_at_exit=float(Yd[b]),balance_at_exit=float(Y[b]))
   es.append(c)
  d=dict(file=Path(file).name,sha256=hashlib.sha256(raw).hexdigest(),scene=rows[0]['scene'],nu=float(rows[0]['nu']),N=int(float(rows[0]['N'])),nodes=len(t),t_end=float(t[-1]),closure_Y=float(np.max(abs(Y-(P-D)))),closure_Ydot=float(np.max(abs(Yd-(Pd-Dd)))),closure_Pdot=float(np.max(abs(Pd-sources))),closure_Pdot_center_to_mac=float(np.max(abs(Pd-pc-rem))),pressure_entirely_nonpositive=bool(np.all(Hs<=0)),excursions=es)
  out.append(d);print(d['file'],d['scene'],d['nodes'],'closure',d['closure_Ydot'],d['closure_Pdot'])
  for c in es:print(c)
Path('physics_preturn_history/results.json').write_text(json.dumps(out,indent=2)+'\n')
