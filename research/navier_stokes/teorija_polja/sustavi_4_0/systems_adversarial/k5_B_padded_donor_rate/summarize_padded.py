"""Signed padding and material endpoint-rate controls on identical labels."""
import numpy as np,json
from scipy.integrate import simpson
results={}
for N,g in [(48,'48half'),(64,'64')]:
 d=json.load(open(f'padded{N}.json'));a=json.load(open('k'+g+'.json'))['rows'];r=d['rows'];t=np.array([v['t'] for v in r]);ev=[0]+[i for i,v in enumerate(r) if v['event']]
 D=np.array([v['donor'] for v in r]);Dn=np.array([v['native'] for v in r]);w=np.array([v['rate_w'] for v in r]);s=np.array([v['rate_S'] for v in r]);ex=np.array([v['exact_increment'] for v in r[1:]]) if len(r)>1 else np.zeros((0,3,2,3,3,3))
 eclose=float(np.max(abs(D[1:,0]-D[:-1,0]-ex.sum(axis=2)))) if len(r)>1 else 0
 info=dict(N=N,dt=d['dt'],nodes=len(r),padding=[d['M'],d['M2']],alias_trap=d['alias_trap'],field_sum=max(e['field_sum'] for v in r for e in v['errors']),tensor_sum=max(e['tensor_sum'] for v in r for e in v['errors']),padded_vs_larger=max(max(e['padded_vs_larger']) for v in r for e in v['errors']),native_vs_padded=max(max(e['native_vs_padded']) for v in r for e in v['errors']),archive_error=max(v.get('archive_error',0) for v in r),exact_increment_residual=eclose,records=[],windows=[])
 for j,(i,k) in enumerate(zip(ev,ev[1:])):
  I=slice(i,k+1);T=t[I];M=simpson(D[I],x=T,axis=0);native=simpson(Dn[I],x=T,axis=0);trap=np.trapezoid(D[I],x=T,axis=0)
  B0=np.array(min(a,key=lambda z:abs(z['t']-T[0]))['particle_B'])[1];e,Q=np.linalg.eigh(B0)
  fixed=np.einsum('ki,mskl,li->msi',Q,M[:,:,1],Q);old=np.einsum('ki,mskl,li->msi',Q,native[:,:,1],Q)
  weak=np.einsum('ki,mskl,lj->msij',Q[:,:2],M[:,:,1],Q[:,:2]);weak_trap=np.einsum('ki,mskl,lj->msij',Q[:,:2],trap[:,:,1],Q[:,:2])
  Rw=simpson(w[I],x=T,axis=0);Rs=simpson(s[I],x=T,axis=0);rt=np.trapezoid(w[I]+s[I],x=T,axis=0);delta=D[k,0]-D[i,0];exact=ex[i:k].sum(axis=0)
  # two-time terms exact individually as defined by endpoint convention, not a continuous rate integral.
  info['records'].append(dict(interval=[T[0],T[-1]],fixed=fixed.tolist(),native_fixed=old.tolist(),difference=(fixed-old).tolist(),matrix=M.tolist(),trace=np.trace(M[:,:,1],axis1=-2,axis2=-1).tolist(),weak_plane_eigen=np.linalg.eigvalsh(weak).tolist(),weak_plane_trap=np.linalg.eigvalsh(weak_trap).tolist(),receiver_rate=Rw.tolist(),strain_rate=Rs.tolist(),delta=delta.tolist(),residual=(delta-Rw-Rs).tolist(),trapezoid_residual=(delta-rt).tolist(),exact_w=exact[:,0].tolist(),exact_S=exact[:,1].tolist()))
 for lo,hi in [(0,.15),(.275,.35),(.4,.475)]:
  i=np.argmin(abs(t-lo));k=np.argmin(abs(t-hi))
  if k<=i or abs(t[k]-hi)>1e-8:continue
  I=slice(i,k+1);T=t[I];delta=D[k,0]-D[i,0];Rw=simpson(w[I],x=T,axis=0);Rs=simpson(s[I],x=T,axis=0);exact=ex[i:k].sum(axis=0)
  info['windows'].append(dict(interval=[T[0],T[-1]],receiver_rate=Rw.tolist(),strain_rate=Rs.tolist(),delta=delta.tolist(),residual=(delta-Rw-Rs).tolist(),exact_w=exact[:,0].tolist(),exact_S=exact[:,1].tolist()))
 results[str(N)]=info
 print('\n',N,{k:v for k,v in info.items() if k not in ['records','windows']})
 for j,rec in enumerate(info['records']):
  print('RECORD',j+1,'traces',np.array(rec['trace']).round(6),'weak eigen C',np.array(rec['weak_plane_eigen'])[:,2].round(6),'trap',np.array(rec['weak_plane_trap'])[:,2].round(6),'fixed C',np.array(rec['fixed'])[:,2].round(6),'native correction',np.max(np.abs(rec['difference'])),flush=True)
 for rec in info['records']+info['windows']:
  print('rate window',rec['interval'])
  for key in ['delta','receiver_rate','strain_rate','residual','exact_w','exact_S']:
   print(' ',key,'B traces',np.trace(np.array(rec[key])[:,1],axis1=-2,axis2=-1).round(5))
open('padded_summary.json','w').write(json.dumps(results,indent=2))
