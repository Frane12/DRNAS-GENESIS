import argparse,csv,hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
trap=np.trapezoid
def read(data,sha):
 assert hashlib.sha256(data).hexdigest()==sha
 f=zipfile.ZipFile(io.BytesIO(data)); assert f.testzip() is None
 m=json.loads(f.read('local-temporal.json'))
 quality=json.loads(f.read('brake-refine15.json'))
 rows=list(csv.DictReader(io.StringIO(f.read('local-temporal.csv').decode())))
 assert all(r['near_active'] in {'True','False'} for r in rows)
 tables={}
 for R in [.25,.5]:
  group=[r for r in rows if float(r['R'])==R]
  a={k:np.array([float(r[k]) for r in group]) for k in group[0] if k!='near_active'}
  assert all(np.isfinite(v).all() for v in a.values())
  assert (np.diff(a['t'])>0).all()
  assert np.allclose(a['H'],a['Bnear']-a['D'])
  assert np.allclose(a['Q'],a['H']/a['Z']**2)
  assert np.array_equal(a['H']>0,[r['near_active']=='True' for r in group])
  tables[R]=a
 return m,quality,tables
def report(m,q,tables,bounds):
 d={}
 for R,a in tables.items():
  t=a['t']; Z=a['Z']; D=a['D']; B=a['Bnear']+a['Bfar']; nu=m['nu']; P=D/nu; G=np.maximum(B,0)**4/(Z**2*P**3)
  N=a['Dprime_nonlinear_projected_total']; V=-a['Dprime_viscous_total']; gap=a['g_full_frozen']-a['g_projected']
  Y=D/np.where(B>0,B,np.nan)
  F=a['total_Q']
  assert np.allclose(F,(B-D)/Z**2)
  assert np.allclose(np.maximum(F,0), G*np.nan_to_num(Y**3*np.maximum(1-Y,0))/nu**3)
  def peak(x):
   i=int(np.argmax(x)); return [float(t[i]),float(x[i]),i==len(t)-1]
  def dose(x,lo=t[0],hi=t[-1]):
   ts=np.r_[lo,t[(t>lo)&(t<hi)],hi]
   return float(trap(np.interp(ts,t,x),ts))
  d[str(R)]={'near_H_max':peak(a['H']),'near_active_rows':int(sum(a['H']>0)),'near_J_samples':dose(np.maximum(a['Q'],0)**2*Z),'G_peak':peak(G),'D_peak':peak(D),'N_peak':peak(N),'V_peak':peak(V),'G_final':float(G[-1]),'phase_at_G_peak':float(Y[G.argmax()]),'phase_final':float(Y[-1]),'global_F_final':float(F[-1]),'global_active_rows':int(sum(F>0)),'J_samples':dose(np.maximum(F,0)**2*Z),'G_dose':dose(G*Z),'G2_dose':dose(G**2*Z),'gap_peak_abs':peak(abs(gap)),'gap_signed_total':dose(gap*Z),'gap_absolute_total':dose(abs(gap)*Z),'g_projected_dose':dose(a['g_projected']*Z),'g_full_frozen_dose':dose(a['g_full_frozen']*Z),'compensation_final':float(V[-1]/N[-1]),'compensation_total':dose(V)/dose(N),'quality':{k:float(np.max(a[k])) for k in ['enstrophy_tail','dissipation_tail','high_derivative_tail']},'kmax_eta_min':float(a['kmax_eta'].min()),'windows':[]}
  for lo,hi in zip(bounds[:-1],bounds[1:]):
   d[str(R)]['windows'].append({'interval':[float(lo),float(hi)],'N':dose(N,lo,hi),'V':dose(V,lo,hi),'compensation':dose(V,lo,hi)/dose(N,lo,hi),'mag':dose(-a['Dprime_viscous_magnitude'],lo,hi)/dose(a['Dprime_nonlinear_projected_magnitude'],lo,hi),'dir':dose(-a['Dprime_viscous_direction'],lo,hi)/dose(a['Dprime_nonlinear_projected_direction'],lo,hi),'G_at_end':float(np.interp(hi,t,G)),'gap_signed':dose(gap*Z,lo,hi),'projected':dose(a['g_projected']*Z,lo,hi),'full':dose(a['g_full_frozen']*Z,lo,hi)})
 return {'settings':{k:m[k] for k in ('nu','dt_factor')},'samples':len(t),'time':[float(t[0]),float(t[-1])],'R':d,'refinement':q}
SHAS={'96':'35c59a5f8f4bd57a75572a5c07bac1380017f676429677e863e5af2240aa77c2','96half':'66d4ad54f03d7e148f08774ba07733f8df6dd43112f600c86c40fc825045ea57','128':'31ebda4633626b2ca956e915754b0954c6924e957db6082632c4919dab043457'}
def combined(data):
 x={k:read(data[k],v) for k,v in SHAS.items()}
 m,q,t=x['96']; ep=m['budgets']['0.5']['episodes'][0]; tt=t[.5]['t']; bounds=[tt[0],ep['t0'],ep['t1'],tt[-1]]
 assert all(np.array_equal(item[2][R]['t'],tt) for item in x.values() for R in [.25,.5])
 return {k:report(*item,bounds) for k,item in x.items()}
if __name__=='__main__':
 p=argparse.ArgumentParser(); p.add_argument('archives',nargs=3,type=Path,metavar='ZIP'); a=p.parse_args()
 print(json.dumps(combined({k:p.read_bytes() for k,p in zip(SHAS,a.archives)}),indent=2,allow_nan=False))
