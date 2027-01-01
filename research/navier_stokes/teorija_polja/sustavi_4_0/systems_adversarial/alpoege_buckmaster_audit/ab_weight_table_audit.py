"""Independent reconstruction of the stored mode-table rows; checks exact
binary64 overlaps and reports differences without assuming all rows must coincide.
Validation of the analytic interval bounds behind the tables is separate."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
p=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/abmeta/count');M=dict((n,h)for h,n in (s.split('  ',1)for s in Path('/tmp/ab_manifest').read_text().splitlines()))
for n in ('weights.json','weights.npz','weights_low.json','weights_low.npz','cells.json','errors.json','errors_folded.npz'):
 assert hashlib.sha256((p/n).read_bytes()).hexdigest()==M['count/'+n],n
J=lambda n:json.loads((p/n).read_text());d=J('weights.json');dlo=J('weights_low.json');C=J('cells.json')['cells'];ids=[tuple(c['id']) for c in C];assert ids==sorted(ids) and ids==list(map(tuple,dlo['cells']))
A=np.load(p/'weights.npz',allow_pickle=False);B,U,V=A['base'],A['corU'],A['corM'];dep=np.array(d['DEP']);N=len(ids);assert B.shape==(5,2,2,N) and U.shape==V.shape==(len(dep),4,2,N) and np.all(np.diff(dep)>0);assert np.all(A['zone']==1) and np.all(A['lmax']==78) and d['lev']==[78];assert all(np.isfinite(a).all() for a in (B,U,V));assert (U<=0).all() and (V<=0).all()
L=np.load(p/'weights_low.npz',allow_pickle=False)['values'];assert L.shape==(47,5,N) and np.isfinite(L).all() and dlo['top_block']==15 and dlo['depth_cap']==46
# Reconstruct the general row formula independently; the low table is sharper
# on specific rows and deliberately coarsened at its cap. No blanket equality.
def row(u,v):
 ai=int(abs(u)>78);bi=int(abs(v)>78);r=B[:,ai,bi].copy()
 for g,k,x in [(U,ai,abs(u)),(V,bi,abs(v))]:
  if k==0:
   t=g[np.searchsorted(dep,78-x,'right')-1,:,k];r[1]+=t[0];r[3]+=t[2]+2*t[1];r[4]+=t[3]
 return r
same=[];diff=[];rows=[]
for j in range(47):
 r=row(0,j);assert np.array_equal(r,row(15,j));delta=r-L[j];n=int(np.sum(r==L[j]));rows.append({'shift':j,'equal_entries':n,'min_general_minus_low':float(delta.min()),'max_general_minus_low':float(delta.max())});(same if n==r.size else diff).append(j)
assert same==list(range(22));assert all(rows[j]['max_general_minus_low']==0 for j in range(22,46));assert rows[46]['min_general_minus_low']==0
E=J('errors.json');W=set(map(tuple,np.load(p/'errors_folded.npz',allow_pickle=False)['harmonics'].tolist()));parts=nentries=0
for e in E['cells'].values():
 assert not any(x in e for x in ('lam','g0','gp')); used=set()
 for y in e.get('hi',[]):
  S=set(map(tuple,y['al']));k=y['N'];assert S and S<=W and S=={(-a,-b) for a,b in S} and type(k)==int and k>=0 and all(abs(a)>2*k for a,b in S);assert not used&S;used|=S;parts+=1;nentries+=len(S)
report={'cells':N,'same_rows_l0_to15_shift':same,'same_entries_per_l':len(same)*5*N,'row_diffs':rows,'long_harmonic_parts':parts,'long_harmonic_entries':nentries,'hi_negation_disjoint_and_band_test':'PASS','weight_base_min_theta_minus_c':float(B[0].min()),'weight_base_min_second_derivative_margin':float(B[1].min()),'status':'stored tables structure and binary64 overlap PASS; no independent pointwise interval tests B.29/B.30 or elimination positivity'}
print(json.dumps({k:v for k,v in report.items()if k!='row_diffs'},indent=2));Path('/tmp/abdeliver/ab_weight_table_audit.json').write_text(json.dumps(report,indent=2))
