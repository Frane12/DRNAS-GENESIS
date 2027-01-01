import json,numpy as np,sys
from pathlib import Path
root=Path('/tmp/drphys');out={}
for p in [root/(s+'.json')for s in ('s32','s48','s48f','stress32','regen32','regen48','trace32')]:
 if not p.exists():continue
 d=json.load(open(p));r=d['rows'];t=np.array([v['t']for v in r]);z={'N':d['N'],'dt':d['dt'],'T':d['T'],'qorder':d['qorder'],'rows':len(r),'inverse_label_max':max(v['inverse_label_error']for v in r),'inverse_determinant_error_max':max(v['inverse_det_error']for v in r),'pressure_coeff_closure':max(w['pressure_coeff_closure']for v in r for w in v['source_split']),'pressure_hessian_coeff_closure':max(w['pressure_hessian_coeff_closure']for v in r for w in v['source_split']),'source_partition_min':min(w['partition_min']for v in r for w in v['source_split']),'source_overlap_excess':max(w['overlap_excess']for v in r for w in v['source_split']),'source_matrix_closure':max(max(w['closure'].values())for v in r for w in v['source_split']),'variants':[],'intervals':[]}
 for w in range(2):
  a=np.array([v['source_split'][w]['source_volume']for v in r]);z['variants'].append({'definition':r[0]['source_split'][w].get('definition','local_Poisson_source'),'edge':r[0]['source_split'][w]['edge'],'source_volume_initial':a[0].tolist(),'source_volume_final':a[-1].tolist(),'max_material_source_volume_error_vs_initial':np.abs(a[:,:3]-a[0,:3]).max().item()})
 for lo,hi in [(0,.12),(.12,.24),(.24,.36),(0,.24),(0,.36)]:
  sel=(t>=lo-1e-10)&(t<=hi+1e-10)
  if not sel.any() or abs(t[sel][0]-lo)>1e-9 or abs(t[sel][-1]-hi)>1e-9:continue
  rows=[r[i]for i in np.flatnonzero(sel)];tt=t[sel];integ=lambda v:np.trapezoid(np.array(v),tt,axis=0);q={ 'interval':[lo,hi],'globalK_change':rows[-1]['globalK']-rows[0]['globalK'],'Z_change':[rows[-1]['groups'][j]['Zmean']-rows[0]['groups'][j]['Zmean']for j in range(3)],'P_change':[rows[-1]['groups'][j]['P']-rows[0]['groups'][j]['P']for j in range(3)],'alpha_change':[rows[-1]['groups'][j]['alpha']-rows[0]['groups'][j]['alpha']for j in range(3)],'production_rate':{k:integ([[rr['production_rate'][j][k]for j in range(3)]for rr in rows]).tolist()for k in rows[0]['production_rate'][0]},'source':[]}
  q['production_rate_closure']=(np.array(q['P_change'])-sum(np.array(v)for v in q['production_rate'].values())).tolist()
  for w in range(2):
   ss=[rr['source_split'][w]for rr in rows];keys=ss[0]['source'][0]['combined'];Src={k:integ([[a['combined'][k]for a in e['source']]for e in ss]).tolist()for k in keys};compkeys=ss[0]['source'][0]['components'][0].keys();comp={k:integ([[a['components'][c][k]for a in e['source']for c in range(len(a['components']))]for e in ss]).tolist()for k in compkeys}
   va={'edge':ss[0]['edge'],'definition':ss[0].get('definition','local_Poisson_source'),'source_matrix_source_rows_receiver_cols':Src,'source_component_matrix_source_then_component_rows_receiver_cols':comp,'direct':{k:integ([e['direct'][k]for e in ss]).tolist()for k in ss[0]['direct']}}
   if 'Q_budget' in ss[0]:
    qb=ss[0]['Q_budget'];va['Q_change']=(np.array(ss[-1]['Q_budget']['Q'])-qb['Q']).tolist();va['Q_integrated_budget']={k:integ([e['Q_budget'][k]for e in ss]).tolist()for k in ('geometry','viscosity','projection','pressure','rhs')};va['Q_closure']=(np.array(va['Q_change'])-np.array(va['Q_integrated_budget']['rhs'])).tolist();va['Q_pressure_column_balance_max']=max(np.max(abs(np.sum(np.array([a['combined']['Qdot_source']for a in e['source']]),axis=1)))for e in ss).item()
   q['source'].append(va)
  z['intervals'].append(q)
 if 'stress_gram'in r[0]:
  gs=[x['stress_gram']for x in r];z['stress_gram']={'minimum_eigenvalue_min':min(x['gram_min_eigen']for x in gs),'full_sum_closure':max(max(abs(x['full_sum_stress']-x['full_direct']),abs(x['full_sum_q']-x['full_direct']))for x in gs),'commutator_max':max(max(x['commutator_pressure_hessian_coeff'])for x in gs)}
 out[p.stem]=z
(root/'summary_sources.json').write_text(json.dumps(out,indent=2));
for n,z in out.items():
 print('\n',n,'T',z['T'],'label',z['inverse_label_max'],'hess',z['pressure_hessian_coeff_closure'],'closure',z['source_matrix_closure']);
 for q in z['intervals']:
  if q['interval'] not in [[0,.12],[.12,.24],[0,.24],[0,.36]]:continue
  print('interval',q['interval'],'K',round(q['globalK_change'],8),'B dZ',round(q['Z_change'][1],6),'Pdot closure',np.round(q['production_rate_closure'],6));
  for v in q['source']:
   print(' ',v['definition'],v['edge'],'B K',np.round(np.array(v['source_matrix_source_rows_receiver_cols']['kinetic'])[:,1],6),'B alpha',np.round(np.array(v['source_matrix_source_rows_receiver_cols']['alpha'])[:,1],6),'B Pdot',np.round(np.array(v['source_matrix_source_rows_receiver_cols']['Pdot'])[:,1],6));
   if 'Q_change'in v:print('  Qchange',np.round(v['Q_change'],5),'Q closure',np.round(v['Q_closure'],5),'Q-pressure B row',np.round(np.array(v['source_matrix_source_rows_receiver_cols']['Qdot_source'])[:,1],5),'max column sum',v['Q_pressure_column_balance_max'])
   if 'Pdot_trace'in v['source_matrix_source_rows_receiver_cols']:print('  B trace',np.round(np.array(v['source_matrix_source_rows_receiver_cols']['Pdot_trace'])[:,1],5),'B dev',np.round(np.array(v['source_matrix_source_rows_receiver_cols']['Pdot_dev'])[:,1],5))
 if 'stress_gram'in z:print(z['stress_gram'])
