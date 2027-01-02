import numpy as np,json
from scipy.integrate import simpson
results={}
def trace(A):return np.trace(A,axis1=-2,axis2=-1)
for N,g in [(48,'48half'),(64,'64')]:
 d=json.load(open(f'angle{N}.json'));r=d['rows'];t=np.array([v['t'] for v in r]);ev=[0]+[i for i,v in enumerate(r) if v['event']]
 dense=json.load(open(f'dense{g}.json'))['rows'];Bd=np.array([v['B'] for v in dense])[:,1];td=np.array([v['t'] for v in dense]);de=[0]+[i for i,v in enumerate(dense) if v['event']]
 A=np.array([v['actual_B'] for v in r])[:,1];P=np.array([[a['value'] for a in v['result']] for v in r]);I=np.array([[a['strength'] for a in v['result']] for v in r]);O=np.array([[a['angular'] for a in v['result']] for v in r])
 S=np.array([[np.array([np.full_like(np.array(v['result'][0]['strength'])[0],np.nan) if a is None else a for a in f['strain']]) for f in v['result']] for v in r])
 E=np.array([[f['exact'] for f in v['result']] for v in r[1:]]) if len(r)>1 else np.zeros((0,2,3,3,3,3,3))
 rclose=np.max(abs(P[1:]-P[:-1]-E.sum(axis=3))) if len(r)>1 else 0
 info=dict(N=N,dt=d['dt'],nodes=len(r),B_error=max(v['B_error'] for v in r),split_error=max(max(f['split_error'])for v in r for f in v['result']),angular_cross=max(max(f['angular_cross_error'])for v in r for f in v['result']),exact_error=float(rclose),min_w2=min(v['min_w2']for v in r),zeros=sum(v['zero_count']for v in r),records=[],crossings=[],windows=[])
 for a,b in zip(de,de[1:]):
  Q=np.linalg.eigh(Bd[a])[1][:,:2];f=np.linalg.eigvalsh(np.einsum('ki,tkl,lj->tij',Q,Bd[a:b+1],Q))[:,0];changes=np.where(np.sign(f[:-1])!=np.sign(f[1:]))[0]
  info['crossings'].append(dict(interval=[td[a],td[b]],min=float(f.min()),max=float(f.max()),brackets=[[td[a+j],td[a+j+1],f[j],f[j+1]] for j in changes]))
 for i,k in zip(ev,ev[1:]):
  ix=np.arange(i,k+1);T=t[ix];Q=np.linalg.eigh(A[i])[1][:,:2]
  # Different observation density in each window: use only native archive nodes for direct whole-record comparison.
  use=np.array([x for x in ix if r[x]['archive_node']]);tt=t[use]
  II=simpson(I[use],x=tt,axis=0);OO=simpson(O[use],x=tt,axis=0);SS=simpson(S[use,0],x=tt,axis=0);dP=P[k]-P[i];exact=E[i:k].sum(axis=0)
  rr=dict(interval=[T[0],T[-1]],strength=II.tolist(),angular=OO.tolist(),strain=SS.tolist(),delta=dP.tolist(),residual=(dP[0]-II[0]-OO[0]-SS).tolist(),exact=exact.tolist(),weak_basis=Q.tolist(),exact_residual=float(np.max(abs(dP-exact.sum(axis=2)))))
  info['records'].append(rr)
 # early before crossing, early after crossing, matched non-event. Window boundaries must be observed on both grids.
 for lo,hi,rec in [(0,.025,0),(.035,.05,0),(.275,.35,1)]:
  i=np.argmin(abs(t-lo));k=np.argmin(abs(t-hi))
  if k<=i or abs(t[k]-hi)>1e-8 or abs(t[i]-lo)>1e-8:continue
  Q=np.linalg.eigh(Bd[de[rec]])[1][:,:2];D=Q@Q.T
  sl=slice(i,k+1);T=t[sl]
  scores={key:np.einsum('tfskl,kl->tfs',arr[sl,:,:,1],D) for key,arr in [('strength',I),('angular',O),('strain',S),('donor',P)]}
  plane=np.linalg.eigvalsh(np.einsum('ki,tkl,lj->tij',Q,A[sl],Q))[:,0]
  row=dict(interval=[t[i],t[k]],nodes=len(T),weak_min=plane.tolist(),times=T.tolist(),scores={key:ar.tolist() for key,ar in scores.items()},integrals={key:simpson(ar,x=T,axis=0).tolist() for key,ar in scores.items() if key!='donor'},delta=(scores['donor'][-1]-scores['donor'][0]).tolist())
  info['windows'].append(row)
 results[str(N)]=info
 print('\n',N,{k:v for k,v in info.items() if k not in ['records','windows']})
 for rr in info['records']:
  print('RECORD',rr['interval'],'self strength angle strain endpoint residual',*[trace(np.array(rr[key])[0,1,1]).round(6) for key in ['strength','angular','delta']],trace(np.array(rr['strain'])[1,1]),trace(np.array(rr['residual'])[1,1]))
 for rr in info['windows']:
  print('WINDOW',rr['interval'],'weak_min',rr['weak_min'][0],rr['weak_min'][-1])
  for key,val in rr['integrals'].items():print(key,np.array(val).round(5),'self rate minmax',np.min(np.array(rr['scores'][key])[:,0,1]),np.max(np.array(rr['scores'][key])[:,0,1]))
open('angle_summary.json','w').write(json.dumps(results,indent=2))
