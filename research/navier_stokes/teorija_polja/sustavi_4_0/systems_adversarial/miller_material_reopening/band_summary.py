"""Reproducible matching and signed channel summaries."""
import numpy as np,json
from pathlib import Path
from scipy.linalg import eigh
D=Path(__file__).parent
runs={n:json.loads((D/f'band{n}.json').read_text()) for n in ('48','48half','64','80') if (D/f'band{n}.json').exists()}
summ={}
for n,d in runs.items():
 r=d['rows'];z=[a['zones']['core'] for a in r];t=np.array([a['t'] for a in r])
 out=dict(completed_to=t[-1],n=len(r),max_jet_partition=np.max([a['jet_partition'] for a in r],axis=0).tolist(),max_alpha_split=max(a['alpha_split'] for a in r),max_rhs_error=max(a['rhs_error'] for a in r),max_closure=np.max([z['closure'] for a in r for z in a['zones'].values()],axis=0).tolist(),min_top_gap=min(np.diff(eigh(np.array(z['B']),np.array(z['G']),eigvals_only=True))[-1] for a in r for z in a['zones'].values()),windows=[])
 for aa,bb in [(.15,.2),(.15,.25),(.15,.3),(.15,.325),(.15,.35),(.25,.35),(.15,.4)]:
  if t[0]>aa+1e-8 or t[-1]<bb-1e-8:continue
  rr=[x for x in r if aa-1e-8<=x['t']<=bb+1e-8];tt=[x['t'] for x in rr];zs=[x['zones']['core'] for x in rr]
  sums=np.trapezoid([a['rprime_parts'] for a in zs],tt,axis=0);delta=zs[-1]['r']-zs[0]['r'];a,b=rr[0],rr[-1]
  mat=[]
  for key,vol in zip(['core','near','outer'],d['volume_weights']):
   ga=np.trace(np.array(a['zones'][key]['G_pair']),axis1=-2,axis2=-1).sum(axis=1)
   gb=np.trace(np.array(b['zones'][key]['G_pair']),axis1=-2,axis2=-1).sum(axis=1)
   mat.append((vol*(gb-ga)).tolist())
  de=np.array([x['E'] for x in b['spectral']])-np.array([x['E'] for x in a['spectral']])
  out['windows'].append(dict(a=aa,b=bb,delta_r=delta,rprime_integral=sums.tolist(),quadrature_defect=float(sums.sum()-delta),material_delta=mat,spectral_delta=de.tolist(),spatial_quadrature_defect=(np.sum(mat,axis=0)-de).tolist()))
 summ[n]=out
a,b=runs['48']['rows'],runs['48half']['rows']
summ['dt_half']=[dict(t=x['t'],core_r_absdiff=abs(x['zones']['core']['r']-min(a,key=lambda y:abs(y['t']-x['t']))['zones']['core']['r']),core_rprime_parts_maxdiff=float(np.max(abs(np.array(x['zones']['core']['rprime_parts'])-min(a,key=lambda y:abs(y['t']-x['t']))['zones']['core']['rprime_parts'])))) for x in b]
(D/'band_results.json').write_text(json.dumps(dict(runs=runs,summary=summ),separators=(',',':')))
