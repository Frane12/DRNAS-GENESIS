import numpy as np,json,glob
from scipy.linalg import eigh
def eig(A):return np.linalg.eigvalsh(A)
results={}
for f in sorted(glob.glob('construct_*.json')+glob.glob('pressure_*.json')):
 d=json.load(open(f));runs=[]
 for k in range(2):
  Q=np.array(d['initial']['rows'][k]['Q']); rows=[]
  for x in d['times']:
   r=x['rows'][k];G=np.array(r['G']);Bk=np.array(r['B']);R=np.array(r['R']);I0=np.array(r['Is'])+np.array(r['Iv']);O0=np.array(r['Os'])+np.array(r['Ov']);B0=I0+O0
   rk=eigh(Bk,G,eigvals_only=True)[-1];r0=eigh(B0,G,eigvals_only=True)[-1]
   delta=max(abs(eigh(R,G,eigvals_only=True)));err=np.linalg.norm(Q.T@R@Q,ord=2)
   row=dict(t=x['t'],G_min=float(eig(G)[0]),Bk=eig(Q.T@Bk@Q).tolist(),B0=eig(Q.T@B0@Q).tolist(),I0=eig(Q.T@I0@Q).tolist(),O0=eig(Q.T@O0@Q).tolist(),trace_B0=float(np.trace(B0)),rk=float(rk),r0=float(r0),relative_error_bound=float(delta),plane_error_bound=float(err),closure=float(np.max(abs(Bk-B0-R))),margin=float(eig(Q.T@Bk@Q)[0]-err))
   assert abs(rk-r0)<=delta+1e-10
   rows.append(row)
  runs.append(rows)
 results[f]=runs
json.dump(results,open('full_rhs_replay.json','w'),indent=2)
for f,rs in results.items():
 for i,r in enumerate(rs):
  hits=[j for j in range(len(r)-2) if min(y['B0'][0] for y in r[j:j+3])>.002]
  j=hits[0] if hits else None
  if j is not None:
   a=r[j]; print(f,i,'event',a['t'],'B0',a['B0'],'I0',a['I0'],'O0',a['O0'],'trace',a['trace_B0'],'Rbound',a['plane_error_bound'],'rel',a['r0'],'rk',a['rk'],'relbound',a['relative_error_bound'],'prevB0',r[j-1]['B0'])
print('max closure',max(y['closure'] for rs in results.values() for r in rs for y in r))
