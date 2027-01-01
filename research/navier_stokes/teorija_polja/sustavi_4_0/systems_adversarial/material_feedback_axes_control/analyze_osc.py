import json,numpy as np
from scipy.integrate import simpson
from pathlib import Path
R=Path('/tmp/drphys');out={}
for name in ['osc32','osc48','osc48f','canonical32','tensor32','tensor48']:
 p=R/(name+'.json')
 if not p.exists():continue
 d=json.load(open(p));rows=d['rows'];times=np.array([r['t']for r in rows]);G=[r['full_polynomial']for r in rows];summary={'N':d['N'],'dt':d['dt'],'T':d['T'],'qorder':d['qorder'],'rows':len(rows),'HN':G[0]['HN'],'spatial_closure_max':max(abs(r['spatial_closure'])for r in G),'trace_poisson_max':max(r['trace_poisson_max']for r in G),'axis_contraction_closure_max':max(max(abs(np.sum(r['rates_axes'][j])-r['rates'][j])for j in r['rates'])for r in G),'pressure_matrix_closure_max':max(abs(np.sum(r['pressure_matrix'])-r['rates']['pressure'])for r in G),'oscillator_pointwise_closure_max':max(z['oscillator']['pointwise_identity_max']for r in rows for z in r['groups']),'oscillator_joint_pressure_closure_max':max(z['oscillator']['pressure_tensor_identity_max']for r in rows for z in r['groups']),'intervals':[]}
 if 'canonical_F_axes'in G[0]:summary['canonical_axis_spatial_closure_max']=max(np.max(np.abs(g['canonical_F_axis_closure']))for g in G).item();summary['q_component_closure_max']=max(np.max(np.abs(g['component_q_axis_closure']))for g in G).item();summary['P_component_closure_max']=max(np.max(np.abs(g['component_P_axis_closure']))for g in G).item();summary['m_component_closure_max']=max(np.max(np.abs(g['component_m_axis_closure']))for g in G).item();summary['trace_exchange_sum_max']=max(abs(g['canonical_trace_exchange_sum'])for g in G)
 if 'Ftensor'in G[0]:summary['tensor_spatial_closure_max']=max(np.max(np.abs(g['Ftensor_closure']))for g in G).item();summary['trace_exchange_tensor_trace_max']=max(abs(g['trace_exchange_tensor_trace'])for g in G);summary['trace_exchange_formula_closure_max']=max(g['trace_exchange_formula_closure']for g in G);summary['tensor_diagonal_closure_max']=max(g['tensor_diagonal_closure']for g in G)
 for lo,hi in [(0,.12),(.12,.24),(.24,.36),(0,.24),(0,.36)]:
  sel=(times>=lo-1e-10)&(times<=hi+1e-10)
  if not sel.any()or abs(times[sel][0]-lo)>1e-8 or abs(times[sel][-1]-hi)>1e-8:continue
  rr=[rows[i]for i in np.flatnonzero(sel)];tt=times[sel];gg=[r['full_polynomial']for r in rr];trap=lambda y:np.trapezoid(np.array(y),tt,axis=0);integ=lambda y:simpson(np.array(y),x=tt,axis=0)
  a={'interval':[lo,hi],'global_F_initial':gg[0]['F'],'global_F_final':gg[-1]['F'],'global_F_change':gg[-1]['F']-gg[0]['F'],'global_K_change':gg[-1]['global_energy']-gg[0]['global_energy'],'global_Z_change':gg[-1]['globalZ']-gg[0]['globalZ'],'global_rates':{k:float(integ([g['rates'][k]for g in gg]))for k in gg[0]['rates']},'global_F_simpson_closure':float(gg[-1]['F']-gg[0]['F']-integ([g['F_rhs_material']for g in gg])),'global_F_trapezoid_closure':float(gg[-1]['F']-gg[0]['F']-trap([g['F_rhs_material']for g in gg])),'pressure_matrix_integral':integ([g['pressure_matrix']for g in gg]).tolist(),'material':[]}
  for j in range(3):
   B=[v['groups'][j]['oscillator']for v in rr];x={'zone':j,'E_initial':B[0]['E'],'E_final':B[-1]['E'],'E_change':B[-1]['E']-B[0]['E'],'integrated':{k:float(integ([b[k]for b in B]))for k in ('rhs','damping','damping_growing','damping_shrinking','positive_residual_growing','negative_residual_growing','residual_growing','pressure_axial','pressure_q','joint_pressure_abs','separate_pressure_abs','tensor_norm','tensor_triangle')},'residual':{k:float(integ([b['residual'][k]for b in B]))for k in B[0]['residual']},'time_mean_growing_fraction':float(integ([b['growing_fraction']for b in B])/(hi-lo)),'time_mean_rotation_dominant_fraction':float(integ([b['rotation_dominant_fraction']for b in B])/(hi-lo))};x['closure']=x['E_change']-x['integrated']['rhs'];x['pressure_abs_ratio']=x['integrated']['joint_pressure_abs']/x['integrated']['separate_pressure_abs'];x['tensor_norm_ratio']=x['integrated']['tensor_norm']/x['integrated']['tensor_triangle'];a['material'].append(x)
  if 'canonical_F_axes'in gg[0]:
   a['F_axes_change']=(np.array(gg[-1]['canonical_F_axes'])-np.array(gg[0]['canonical_F_axes'])).tolist();a['canonical_rates']={k:integ([g['canonical_F_axis_rates'][k]for g in gg]).tolist()for k in gg[0]['canonical_F_axis_rates']};a['canonical_axis_closure']=(np.array(a['F_axes_change'])-sum(np.array(v)for v in a['canonical_rates'].values())).tolist();a['canonical_axis_trapezoid_closure']=(np.array(a['F_axes_change'])-trap([g['canonical_F_axis_euler']for g in gg])).tolist()
  if 'Ftensor'in gg[0]:
   a['Ftensor_change']=(np.array(gg[-1]['Ftensor'])-np.array(gg[0]['Ftensor'])).tolist();a['Ftensor_rates']={k:integ([g['Ftensor_rates'][k]for g in gg]).tolist()for k in gg[0]['Ftensor_rates']};a['Ftensor_integrated_closure']=(np.array(a['Ftensor_change'])-sum(np.array(v)for v in a['Ftensor_rates'].values())).tolist()
  summary['intervals'].append(a)
 out[name]=summary
(R/'oscillator_summary.json').write_text(json.dumps(out,indent=2));
for n,z in out.items():
 print(n,'HN',z['HN'],'space closure',z['spatial_closure_max'],'axis',z.get('canonical_axis_spatial_closure_max'),'tensor',z.get('tensor_spatial_closure_max'))
 for x in z['intervals']:
  if x['interval']not in [[0,.12],[0,.24],[0,.36]]:continue
  b=x['material'][1];print(x['interval'],'F',round(x['global_F_change'],8),'closure',x['global_F_simpson_closure'],'B E',round(b['E_change'],7),'B damp',round(b['integrated']['damping'],6),'B residual',round(sum(b['residual'].values()),6),'B grow',round(b['time_mean_growing_fraction'],4),'joint/split',round(b['pressure_abs_ratio'],4))
  if 'F_axes_change'in x:print('axes',np.round(x['F_axes_change'],7),'closure',np.round(x['canonical_axis_closure'],8),'trace_exchange',np.round(x['canonical_rates']['trace_exchange'],6))
  if 'Ftensor_change'in x:print('tensor_closure',np.max(abs(np.array(x['Ftensor_integrated_closure']))),'trace_ex',np.array(x['Ftensor_rates']['trace_exchange']).round(6).tolist())
