import numpy as np,json,glob,pathlib
from scipy.integrate import simpson
def pad(x):
 # 6 or 9 source rows plus direct independent pressure: add zero second cohort for pre-event nodes
 a=np.array(x)
 if len(a)==7:a=np.concatenate([a[:-1],np.zeros_like(a[:3]),a[-1:]])
 return a
def cohorts(A):return np.stack([A[:3].sum(0),A[3:6].sum(0),A[6:9].sum(0),A[-1]])
def eigen_basis(A,V):return np.diagonal(V.T@A@V,axis1=-2,axis2=-1)
ans={}
for f in sorted(glob.glob('k*.json')):
 d=json.load(open(f));r=d['rows'];times=np.array([i['t'] for i in r]);ev=[i for i,x in enumerate(r) if x['event']]
 T=np.stack([pad(x['particle_pressure_tensor']) for x in r]); S=np.stack([pad(x['pressure_tensor']) for x in r])
 groups=np.stack([cohorts(q) for q in T])
 G=np.array([x['particle_G'] for x in r]);B=np.array([x['particle_B'] for x in r]);I=np.array([x['particle_I'] for x in r]);O=np.array([x['particle_O'] for x in r])
 vals=dict(N=d['N'],dt=d['dt'],points=len(r),complete=len(ev)==2,records=[],watch=[],max_pressure_ledger=float(np.max(abs(T[:,:9].sum(axis=1)-T[:,9]))),max_soft_ledger=float(np.max(abs(S[:,:9].sum(axis=1)-S[:,9]))),max_q_error=max(x['q_relative_error'] for x in r),max_projection_defect=max(x['forcing_defect_relative'] for x in r),max_mask_voldrift=float(np.max(abs(np.array([x['mask_volume_drift'] for x in r])))),max_mask_clip=max(x['mask_clip_max'] for x in r),max_particle_Z_discrepancy=float(np.max(abs(np.trace(G,axis1=-2,axis2=-1).sum(axis=1)-np.array([x['Z'] for x in r])))),max_intensity_angular_error=float(np.max(abs(I+O-B))),max_angular_trace=float(np.max(abs(np.trace(O,axis1=-2,axis2=-1)))))
 for j,k in enumerate(ev):
  l=ev[j-1] if j else 0;tau=times[k]-times[l];Pint=np.trapezoid(groups[l:k+1],times[l:k+1],axis=0);norm=tau/r[l]['Z']; Psimp=simpson(groups[l:k+1],x=times[l:k+1],axis=0)
  vals['records'].append(dict(t=times[k],tau=tau,Z=r[k]['Z'],E=r[k]['E'],tail=r[k]['tail'],projection=r[k]['forcing_defect_relative'],particle_Z=np.trace(G[k],axis1=-2,axis2=-1).tolist(),trace_pressure=np.trace(groups[k],axis1=-2,axis2=-1).tolist(),integrated_trace=np.trace(Pint,axis1=-2,axis2=-1).tolist(),simpson_trace=np.trace(Psimp,axis1=-2,axis2=-1).tolist(),quadrature_max_abs=float(np.max(abs(Pint-Psimp))),integrated_eig=np.linalg.eigvalsh(Pint).tolist(),normalized_integrated_trace=(norm*np.trace(Pint,axis1=-2,axis2=-1)).tolist(),G_eig_delta=(np.linalg.eigvalsh(G[k])-np.linalg.eigvalsh(G[l])).tolist(),fixed_diag_delta=np.diagonal(G[k]-G[l],axis1=-2,axis2=-1).tolist()))
 for k,x in enumerate(r):
  if not (.4-1e-8<=times[k]<=.5+1e-8 or x['event']):continue
  E,V=np.linalg.eigh(G[k,0]); cur=dict(t=times[k],event=x['event'],principal_slopes=eigen_basis(B[k,0],V).tolist(),fixed_slopes=np.diag(B[k,0]).tolist(),intensity=eigen_basis(I[k,0],V).tolist(),angular=eigen_basis(O[k,0],V).tolist(),cohort_pressure=eigen_basis(groups[k,:,0],V).tolist(),eig_gap=np.diff(E).tolist(),G_eig=E.tolist())
  if 'particle_Bprime' in x:
   Bp=np.array(x['particle_Bprime'])[0];aa=np.array(x['particle_Bprime_aa'])[0];vi=np.array(x['particle_Bprime_visc'])[0];pr=np.array(x['particle_Bprime_projection'])[0]
   off=V.T@B[k,0]@V
   cur.update(full_Bprime=eigen_basis(Bp,V).tolist(),aa=eigen_basis(aa,V).tolist(),visc=eigen_basis(vi,V).tolist(),projection=eigen_basis(pr,V).tolist(),projection_norm=float(np.linalg.norm(pr)),Bprime_norm=float(np.linalg.norm(Bp)))
   if np.min(np.diff(E))>1e-9:
    rot=np.array([sum(2*off[i,j]**2/(E[i]-E[j]) for j in range(3) if j!=i)for i in range(3)])
    cur.update(eigenframe_mixing=rot.tolist(),ordinary_eigcurvature=(eigen_basis(Bp,V)+rot).tolist())
  vals['watch'].append(cur)
 ans[f]=vals
 print(f, 'records',[(z['t'],z['trace_pressure']) for z in vals['records']])
 print('A pressure record net',[(np.round(np.array(z['integrated_trace'])[:,0],3)).tolist() for z in vals['records']])
pathlib.Path('summary_k5.json').write_text(json.dumps(ans,indent=2))
