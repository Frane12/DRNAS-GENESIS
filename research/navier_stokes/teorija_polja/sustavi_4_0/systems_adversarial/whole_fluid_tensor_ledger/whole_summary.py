import json,glob,numpy as np
from scipy.integrate import simpson
results={}
for f in sorted(glob.glob('whole_[dK]*.json')):
 d=json.load(open(f));r=d['records'];t=np.array([x['t'] for x in r]); G=np.array([x['G'] for x in r]);K=np.array([x['K'] for x in r]);Gp=np.array([x['Gp'] for x in r]);Kp=np.array([x['Kp'] for x in r])
 eG=np.linalg.eigvalsh(Gp); eK=np.linalg.eigvalsh(Kp);dG=np.linalg.eigvalsh(G-G[0]);dK=np.linalg.eigvalsh(K-K[0])
 def pos(a):
  idx=np.where(a[:,0]>1e-8)[0];return float(t[idx[0]]) if len(idx) else None
 mx={k:max(abs(x[k]) for x in r) for k in ['G_closure','K_closure','AdvG','AdvK','pressure_trace','G_endpoint_error','K_endpoint_error']}
 shell=max(np.max(abs(np.array(x[key])-sum(np.array(s[key]) for s in x['shell']))) for x in r for key in ['G','K','Gp','Kp'])
 z=r[-1];globals=dict(case=d['case'],N=d['N'],dt=d['dt'],t=float(t[-1]),E0=float(np.trace(K[0])),E1=float(np.trace(K[-1])),Z0=float(np.trace(G[0])),Z1=float(np.trace(G[-1])),first_Gp_pos=pos(eG),first_dG_pos=pos(dG),max_Gp_eig=float(eG.max()),min_Gp_eig=float(eG.min()),max_err=mx,shell_closure=float(shell),tail_max=max(x['tail'] for x in r),end=dict(dG=dG[-1].tolist(),dK=dK[-1].tolist(),Gp=eG[-1].tolist(),Kp=eK[-1].tolist(),cum=z['cumulative'],coherence=float(np.linalg.eigvalsh(G[-1])[-1]/np.trace(G[-1]))),sampled={})
 for u in [0,.02,.03,.04,.05,.06,.07,.08,.1,.25,.5,.55,.76,.88,1.1]:
  if u>t[-1]+1e-10:continue
  j=np.argmin(abs(t-u))
  if abs(t[j]-u)>1e-8:continue
  globals['sampled'][str(u)]=dict(t=float(t[j]),Z=float(np.trace(G[j])),E=float(np.trace(K[j])),Gp=eG[j].tolist(),Kp=eK[j].tolist(),dG=dG[j].tolist(),dK=dK[j].tolist(),Kp_pressure=np.linalg.eigvalsh(r[j]['Kp_direct']).tolist(),G_coherence=float(np.linalg.eigvalsh(G[j])[-1]/np.trace(G[j])))
 results[f]=globals
# Material union A, B=W-A, C=box-W using exact volume weights and same times.
zones={}
for f,gf in [('flux_32_.02.json','whole_decay_32_.02.json'),('flux_48_.01.json','whole_decay_48_.01.json'),('flux_64_.02.json','whole_decay_64_.02.json')]:
 d=json.load(open(f));q=json.load(open(gf));r=d['times'];g=q['records'];Vbox=(2*np.pi)**3;va,vb,vc=d['volumes'];vw=d['nested_volume'];E=np.array(json.load(open('flux_summary.json'))['E'])
 err=max(np.max(abs(np.array(a['box']['G'])/Vbox-np.array(b['G']))) for a,b in zip(r,g));derr=max(np.max(abs(np.array(a['box']['D'])/Vbox-np.array(b['Gv']))) for a,b in zip(r,g))
 local=[]
 for lo,hi in [(0,1.1),(.76,1.1)]:
  ii=[i for i,x in enumerate(r) if lo-1e-10<=x['t']<=hi+1e-10];t=np.array([r[i]['t'] for i in ii]);A=np.array([r[i]['rows'][0]['G'] for i in ii]);W=np.array([r[i]['rows'][1]['G'] for i in ii]);G=np.array([g[i]['G'] for i in ii])*Vbox;vals=[A,W-A,G-W]
  SA=np.array([r[i]['rows'][0]['S'] for i in ii]);SW=np.array([r[i]['rows'][1]['S'] for i in ii]);SG=np.array([g[i]['Gs_direct'] for i in ii])*Vbox
  DA=np.array([r[i]['rows'][0]['D'] for i in ii]);DW=np.array([r[i]['rows'][1]['D'] for i in ii]);DG=np.array([g[i]['Gv'] for i in ii])*Vbox
  FA=np.array([r[i]['F']['0_10'] for i in ii]);FW=np.array([r[i]['F']['1_10'] for i in ii])
  S=[SA,SW-SA,SG-SW];D=[DA,DW-DA,DG-DW];F=[FA,FW-FA,-FW];L=[np.array([r[i]['rows'][0]['L'] for i in ii]),np.array([r[i]['rows'][1]['L'] for i in ii])-np.array([r[i]['rows'][0]['L'] for i in ii]),np.array([r[i]['box']['L'] for i in ii])-np.array([r[i]['rows'][1]['L'] for i in ii])]
  zz=[]
  for j,V in enumerate([va,vb,vc]):
   diff=vals[j][-1]-vals[j][0];s=simpson(S[j],x=t,axis=0);dd=simpson(D[j],x=t,axis=0);ff=simpson(F[j],x=t,axis=0);ll=simpson(L[j],x=t,axis=0)
   zz.append(dict(V=V,dG=diff.tolist(),dG_eig=(np.linalg.eigvalsh(diff)/V).tolist(),dG_diag_fixed=(np.diag(E.T@diff@E)/V).tolist(),S=s.tolist(),D=dd.tolist(),F=ff.tolist(),L=ll.tolist(),endpoint_resid_per_V=float(np.linalg.norm(diff-s-dd,2)/V),face_resid_per_V=float(np.linalg.norm(dd-ff+ll,2)/V)))
  local.append(dict(lo=lo,hi=hi,zones=zz,G_sum_error=float(np.max(abs(sum(np.array(x['dG']) for x in zz)-(G[-1]-G[0])))),flux_sum_error=float(np.max(abs(sum(np.array(x['F']) for x in zz))))))
 zones[f]=dict(G_replay_error=float(err),D_replay_error=float(derr),intervals=local)
json.dump(dict(global_data=results,material_zones=zones),open('whole_summary.json','w'),indent=2)
for f,a in results.items():print(f,'first+',a['first_Gp_pos'],a['first_dG_pos'],'Z/E',a['Z0'],a['Z1'],a['E0'],a['E1'],'end eig G/K',a['end']['dG'],a['end']['dK'],'errors',a['max_err'],'shell',a['shell_closure'])
for f,a in zones.items():print(f,'replay',a['G_replay_error'],a['D_replay_error'],'local .76→1.1',[(z['dG_eig'],z['endpoint_resid_per_V'],z['face_resid_per_V']) for z in a['intervals'][1]['zones']])
