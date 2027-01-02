"""Archived full matrix temporal budget on same material receivers."""
import numpy as np,json
from scipy.integrate import simpson
from pathlib import Path
out={}
def tr(a):return float(np.trace(a))
def stats(a):return dict(matrix=a.tolist(),trace=tr(a),diag=np.diag(a).tolist(),eig=np.linalg.eigvalsh(a).tolist())
def pad(a):
 a=np.array(a)
 return np.concatenate([a[:-1],np.zeros_like(a[:3]),a[-1:]]) if len(a)==7 else a
for name in ['k48half','k64']:
 d=json.load(open(name+'.json'));r=d['rows'];events=[0]+[k for k,x in enumerate(r) if x['event']]
 out[name]=[]
 for j,(l,k) in enumerate(zip(events,events[1:])):
  t=np.array([x['t'] for x in r[l:k+1]]);tau=t[-1]-t[0];ws=(t[-1]-t)
  # all zones independently, same fixed Cartesian tensors. Both integral rules and residuals.
  for z in range(3):
   a=np.array([x['particle_G'][z] for x in r[l:k+1]])
   b=np.array([x['particle_B'][z] for x in r[l:k+1]])
   b2=np.array([x['particle_Bprime'][z] for x in r[l:k+1]])
   aa=np.array([x['particle_Bprime_aa'][z] for x in r[l:k+1]])
   nu=np.array([x['particle_Bprime_visc'][z] for x in r[l:k+1]])
   defect=np.array([x['particle_Bprime_projection'][z] for x in r[l:k+1]])
   p=np.array([pad(x['particle_pressure_tensor'])[:,z] for x in r[l:k+1]])
   gp=a[-1]-a[0]; inherited=tau*b[0]
   P=p[:,-1]; C=np.stack([p[:,:3].sum(1),p[:,3:6].sum(1),p[:,6:9].sum(1)],axis=1)
   rec=dict(record=j+1,zone=z,t0=t[0],t1=t[-1],n=len(t),G0=stats(a[0]),G1=stats(a[-1]),gain=stats(gp),inherited=stats(inherited),
            instant_Bprime_split=float(np.max(abs(b2-aa-nu-defect-P))),instant_pressure_split=float(np.max(abs(C.sum(1)-P))))
   for rule,F in [('trap',lambda x:np.trapezoid(x,t,axis=0)),('simpson',lambda x:simpson(x,x=t,axis=0))]:
    wf=lambda x: F(x*ws.reshape((-1,)+(1,)*(x.ndim-1)))
    terms=dict(aa=wf(aa),visc=wf(nu),projection=wf(defect),pressure=wf(P))
    total=inherited+sum(terms.values()); residual=gp-total
    rec[rule]=dict(**{n:stats(v) for n,v in terms.items()},pressure_cohorts=[stats(y) for y in wf(C)],residual=stats(residual),residual_Bprime=stats(gp-inherited-wf(b2)),
                    first_derivative_residual=stats(gp-F(b)),slope_residual=stats(b[-1]-b[0]-F(b2)),unweighted_pressure=stats(F(P)))
   out[name].append(rec)
   if z==1: print(name,'record',j+1,'G',rec['gain']['trace'],'inherit',rec['inherited']['trace'], 'trap', {k:round(rec['trap'][k]['trace'],6) for k in ['aa','visc','projection','pressure','residual','first_derivative_residual','slope_residual']},'simpson',{k:round(rec['simpson'][k]['trace'],6) for k in ['aa','visc','projection','pressure','residual']},'p eigs',rec['simpson']['pressure']['eig'])
Path('temporal_ledger.json').write_text(json.dumps(out,indent=2))
