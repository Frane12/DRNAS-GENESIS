#!/usr/bin/env python3
"""Numerical 101 endpoint signed stock/weight diagnostic: no continuum TV."""
import argparse,json
import numpy as np
def runs(flags):
 out=[]
 for i,f in enumerate(flags):
  if not f:continue
  if len(out)==0 or out[-1][1]!=i:out.append([i,i+1])
  else:out[-1][1]=i+1
 return out
def one(rows,j):
 assert len(rows)==101
 t=np.array([r['t'] for r in rows]);dt=np.diff(t);v={k:np.array([r['orders'][j][k] for r in rows]) for k in rows[0]['orders'][j]}
 def sum_pair(x):return np.sum(x,axis=(1,2))
 stock=v['A_stock'];weighted=v['WA_over_Z_stock'];da=np.diff(stock,axis=0);dw=np.diff(weighted,axis=0)
 raw=sum_pair(da);we=sum_pair(dw);both=(raw>0)&(we<0)
 normkeys=['WA_N_over_Z','WA_V_over_Z','WA_orient_N_over_Z','WA_orient_V_over_Z','WA_local_amplitude_over_Z','WA_local_Z_over_Z','WA_center_B_over_Z','WA_over_Z_external_denominator']
 rawkeys=['A_N','A_V','A_orient_N','A_orient_V']
 trap=lambda x:dt[:,None,None]*(x[:-1]+x[1:])/2
 slopes={k:trap(v[k]) for k in rawkeys+normkeys+['A_prime','WA_over_Z_prime','Wflow_separate_over_Z']}
 integ={k:sum_pair(x) for k,x in slopes.items()}
 groups={k:integ[k] for k in rawkeys+normkeys+['A_prime','WA_over_Z_prime','Wflow_separate_over_Z']}
 groups['normalized_orientation']=integ['WA_orient_N_over_Z']+integ['WA_orient_V_over_Z']
 groups['normalization_centering']=integ['WA_local_Z_over_Z']+integ['WA_center_B_over_Z']+integ['WA_over_Z_external_denominator']
 groups['direct_nonlinear_viscous']=integ['WA_N_over_Z']+integ['WA_V_over_Z']
 groups['physical_amplitude_weight']=integ['WA_local_amplitude_over_Z']
 groups['raw_endpoint_change']=raw;groups['weighted_endpoint_change']=we
 groups['raw_telescope_residual']=raw-integ['A_prime'];groups['weighted_telescope_residual']=we-integ['WA_over_Z_prime']
 for q,k in [('raw','A_prime'),('weighted','WA_over_Z_prime')]:
  ks=rawkeys if q=='raw' else normkeys
  assert np.max(np.abs(integ[k]-sum(integ[z] for z in ks)))<1e-10
 allmat={k:x.tolist() for k,x in slopes.items()}
 allmat['raw_endpoint_change']=da.tolist();allmat['weighted_endpoint_change']=dw.tolist()
 return dict(intervals=[[float(t[i]),float(t[i+1])] for i in range(100)],aggregate_by_interval={k:x.tolist() for k,x in groups.items()},ordered_pair_signed_by_interval=allmat,
  both_raw_rising_weighted_falling_count=int(np.sum(both)),both_runs=runs(both),raw_rising_count=int(np.sum(raw>0)),weighted_falling_count=int(np.sum(we<0)),both_tangent_count=int(np.sum((integ['A_prime']>0)&(integ['WA_over_Z_prime']<0))),
  sums_all={k:float(np.sum(x)) for k,x in groups.items()},sums_both={k:float(np.sum(x[both])) for k,x in groups.items()},minmax={k:[float(np.min(x)),float(np.max(x))] for k,x in groups.items()},
  raw_endpoint_ordered_sampled_tv=float(np.sum(np.abs(da))),weighted_endpoint_ordered_sampled_tv=float(np.sum(np.abs(dw))))
p=argparse.ArgumentParser();p.add_argument('source');p.add_argument('out');a=p.parse_args()
r=json.load(open(a.source));z={N:{j:one(d['rows'],j) for j in ('1','2')} for N,d in r['grids'].items()}
d32=z['32'];d48=z['48'];overlap={}
for j in ('1','2'):
 flags=lambda d:(np.array(d[j]['aggregate_by_interval']['raw_endpoint_change'])>0)&(np.array(d[j]['aggregate_by_interval']['weighted_endpoint_change'])<0)
 f32=flags(d32);f48=flags(d48)
 overlap[j]={'both_grids_count':int(np.sum(f32&f48)),'both_grids_runs':runs(f32&f48),'grid_only_disagreement_count':int(np.sum(f32^f48))}
out=dict(scope=r['scope']+' All 101 original time-cell endpoints; trapezoids not certified continuum integrals. Raw rise/weighted fall classifications are sampled approximate center only.',source_hashes=r['coeff_hashes'],grids=z,grid_overlap=overlap)
json.dump(out,open(a.out,'w'),sort_keys=True)
for N,d in z.items():
 print('P4_FIRST100_DENSE_PAIR_SUMMARY',N,json.dumps({j:{k:x for k,x in q.items() if k not in ('intervals','aggregate_by_interval','ordered_pair_signed_by_interval')} for j,q in d.items()}),flush=True)
print('P4_DENSE_PAIR_GRID_OVERLAP',json.dumps(overlap),flush=True)
