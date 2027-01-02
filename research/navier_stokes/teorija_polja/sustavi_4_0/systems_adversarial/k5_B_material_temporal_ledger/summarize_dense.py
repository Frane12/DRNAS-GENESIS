"""Dense record balances, both volume-derived and independent moving face flux."""
import json,numpy as np
from pathlib import Path
from scipy.integrate import simpson
def stats(a):return dict(matrix=a.tolist(),trace=float(np.trace(a)),diag=np.diag(a).tolist(),eig=np.linalg.eigvalsh(a).tolist())
out={}
for f in ['dense48half','dense64']:
 path=Path(f+'.json')
 if not path.exists():continue
 d=json.load(open(path));r=d['rows'];events=[0]+[k for k,x in enumerate(r) if x['event']]; records=[]
 for j,(l,k) in enumerate(zip(events,events[1:])):
  t=np.array([x['t'] for x in r[l:k+1]]);tau=t[-1]-t[0];ws=t[-1]-t
  for z in range(3):
   extract=lambda name:np.array([x[name][z]for x in r[l:k+1]])
   G=extract('G');B=extract('B');Bp=extract('Bprime'); gain=G[-1]-G[0];inherit=tau*B[0]
   term1={name:extract('B'+name) for name in ['stretch','diss','flux_volume','projection','visc']}
   term2={name:extract('Bprime_'+name) for name in ['aa','visc','pressure','projection']}
   face=np.array([x['Bflux_face']for x in r[l:k+1]])[:,:,z]
   rec=dict(record=j+1,zone=z,t0=t[0],t1=t[-1],n=len(t),gain=stats(gain),inherit=stats(inherit),start=stats(G[0]),end=stats(G[-1]),
    instantaneous_B_split=float(np.max(abs(B-sum(term1[n]for n in ['stretch','diss','flux_volume','projection'])))),
    instantaneous_Bprime_split=float(np.max(abs(Bp-sum(term2.values())))))
   for rule,F in [('trap',lambda x:np.trapezoid(x,t,axis=0)),('simpson',lambda x:simpson(x,x=t,axis=0))]:
    wf=lambda x:F(x*ws.reshape((-1,)+(1,)*(x.ndim-1)))
    v1={name:F(a)for name,a in term1.items()};v2={name:wf(a)for name,a in term2.items()}
    closure1=gain-sum(v1[n]for n in ['stretch','diss','flux_volume','projection'])
    closure2=gain-inherit-sum(v2.values())
    faces=[stats(v)for v in F(face)]
    rec[rule]=dict(first={n:stats(v)for n,v in v1.items()},second={n:stats(v)for n,v in v2.items()},first_residual=stats(closure1),second_residual=stats(closure2),Bprime_slope_residual=stats(B[-1]-B[0]-F(Bp)),face=faces,flux_discrepancies=[stats(v-v1['flux_volume'])for v in F(face)],face_closure=[stats(closure1+v1['flux_volume']-v)for v in F(face)])
   records.append(rec)
   if z==1:
    v=rec['simpson'];print(f,'rec',j+1,'G',rec['gain']['trace'],'inherit',rec['inherit']['trace'],'1st', {k:round(x['trace'],6)for k,x in v['first'].items()},'res',v['first_residual']['trace'],'faces',[k['trace']for k in v['face']],'2nd',{k:round(x['trace'],6)for k,x in v['second'].items()},'res',v['second_residual']['trace'],'P eigen',v['second']['pressure']['eig'])
 errors=[x['archive_replay']for x in r if x['archive_node']]
 out[f]=dict(N=d['N'],dt=d['dt'],points=len(r),complete=len(events)==3,archive_max_error={k:max(e[k]for e in errors)for k in errors[0]},record=records)
Path('dense_summary.json').write_text(json.dumps(out,indent=2))
