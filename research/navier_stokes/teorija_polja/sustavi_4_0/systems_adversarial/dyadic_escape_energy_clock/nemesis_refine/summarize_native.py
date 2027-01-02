import os,glob,json,numpy as np
from scipy.integrate import simpson
results={}
for N in [64,96,128,144]:
 for typ,dt in [('b',.005),('h',.0025)]:
  key=typ+str(N);fn=key+'.log'
  if not os.path.exists(fn):continue
  rows=[];complete=False
  for s in open(fn):
   if s.startswith('COMPLETE'):complete=True
   if not s.startswith('DYAD '):continue
   v=list(map(float,s.split()[1:]));t,e,E,Z,L,Lc,Lp,Lv,KL,tail,*zb=v;p=np.array(zb)/Z
   rows.append(dict(t=t,event=int(e),E=E,Z=Z,L=L,Lc=Lc,Lprime=Lp,Lvisc=Lv,KL2=KL,tailD=tail,p=p.tolist(),p_sum=float(p.sum()),var=float(np.sum(p*(np.arange(len(p))-L)**2))))
  snaps=sorted([json.load(open(f)) for f in glob.glob(key+'_t*.json')],key=lambda x:x['t'])
  rec=dict(N=N,dt=dt,complete=complete,rows=rows,snapshots=len(snaps),intervals=[])
  index=[0]+[i for i,x in enumerate(rows) if x['event']]
  for a,b in zip(index[:-1],index[1:]):
   A,R=rows[a],rows[b];t=np.array([v['t'] for v in rows[a:b+1]]);lp=np.array([v['Lprime'] for v in rows[a:b+1]]);lv=np.array([v['Lvisc'] for v in rows[a:b+1]])
   delta=R['L']-A['L'];h2=float(np.sum((np.sqrt(A['p'])-np.sqrt(R['p']))**2));terms=[float(simpson(lp-lv,x=t)),float(simpson(lv,x=t))]
   i=dict(t=[A['t'],R['t']],event=R['event'],E=R['E'],Z=R['Z'],L=R['L'],Lc=R['Lc'],KL2=R['KL2'],deltaL=delta,deltaLc=R['Lc']-A['Lc'],Jensen_gap=R['KL2']/2,tailD=R['tailD'],H2=h2,Hprice=h2/(R['t']-A['t']),energy_clock_Hprice=h2/(A['E']-R['E']),H_variance_lower=delta**2/(2*(A['var']+R['var'])+delta**2),Lprime_end=R['Lprime'],Lvisc_end=R['Lvisc'],Lprime_integral=terms,closure=delta-sum(terms),trapezoid_closure=delta-float(np.trapezoid(lp,t)))
   start=[s for s in snaps if abs(s['t']-A['t'])<1e-8];stop=[s for s in snaps if abs(s['t']-R['t'])<1e-8]
   if start and stop:
    s0,s1=start[0],stop[0];ds=[s for s in snaps if A['t']-1e-8<=s['t']<=R['t']+1e-8];ts=np.array([s['t'] for s in ds]);ls=np.array([s['Lprime_terms'] for s in ds])
    hj=float(np.sum((np.sqrt(s0['local_share'])-np.sqrt(s1['local_share']))**2));tr=lambda x:np.trace(x,axis1=-2,axis2=-1);dG=np.array(s1['localGbc'])-np.array(s0['localGbc']);T=np.array(s1['T'])
    i.update(joint_H2=hj,joint_price=hj/(R['t']-A['t']),local_delta=tr(dG.sum(axis=(1,2))).tolist(),local_diag_delta=tr(np.stack([dG[:,q,q] for q in range(dG.shape[1])],axis=1)).sum(axis=1).tolist(),local_cross_delta=(tr(dG.sum(axis=(1,2)))-tr(np.stack([dG[:,q,q] for q in range(dG.shape[1])],axis=1)).sum(axis=1)).tolist(),local_Bphys=tr(np.array(s1['local_Bphys'])).tolist(),local_Bk=tr(np.array(s1['local_Bk'])).tolist(),local_quad_residual=tr(np.array(s1['local_quad_residual'])).item(),signed_terms=s1['Lprime_terms'],F_shell_end=s1['F_shell'],F_joint_quad_end=s1['F_joint_quad'],F_share_quad_end=s1['F_share_quad'],Lpp_end=s1['Lpp'],Lpp_pressure_retained_source=s1['Lpp_pressure_retained_source'],sampled_separated_integral=simpson(ls,x=ts,axis=0).tolist(),sampled_separated_nodes=len(ds),sampled_separated_closure=delta-float(simpson(ls,x=ts,axis=0).sum()))
   rec['intervals'].append(i)
  rec['audits']={k:max(s[k] for s in snaps) for k in ['rhs_error','rate_closure','T_antisym','T_closure','local_Bclosure'] } if snaps else {}
  results[key]=rec
json.dump(results,open('dyad_summary.json','w'),indent=2)
for k,x in results.items():
 print(k,x['complete'],'snapshots',x['snapshots'])
 for a in x['intervals']:print(a['event'],'t',round(a['t'][-1],8),'ΔL',round(a['deltaL'],7),'H2',round(a['H2'],6),'Qlower',round(a['energy_clock_Hprice'],4),'tail',round(a['tailD'],6),'terms',a.get('signed_terms'),'local',a.get('local_delta'),'action',a.get('F_joint_quad_end'))
