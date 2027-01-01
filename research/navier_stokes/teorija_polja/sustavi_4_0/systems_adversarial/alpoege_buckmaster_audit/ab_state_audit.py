import os,numpy as np,json,pathlib,collections
root=pathlib.Path(os.environ.get('AB_DATA','ab_data'))/'orbit/fields/state'; ix=json.load(open(root/'index.json'))
rows=np.load(root/'rows.npy',mmap_mode='r',allow_pickle=False); cols=np.load(root/'cols.npy',mmap_mode='r',allow_pickle=False); vals=np.load(root/'values.npy',mmap_mode='r',allow_pickle=False)
spaces=ix['spaces'];scalars=ix['scalars']; n=len(vals)
dim=lambda s:1 if s.get('constant') else (len(s['breaks'])-1)*(s['p']-1)+s['nl']
sign={'u_r':1,'pressure':1,'u_theta':-1,'psi':-1,'omega':-1,'swirl':-1}
counts=collections.Counter();faults=[];worst_sym=0.;sym_missing=0;total_sym=0;maxabs=0.;stored_left=0;stored_plane=0;stored_right=0
intervals=sorted((s[-2],s[-2]+s[-1]) for s in scalars)
assert intervals[0][0]==0 and intervals[-1][1]==n and all(a[1]==b[0] for a,b in zip(intervals,intervals[1:]))
assert rows.dtype==np.int16 and cols.dtype==np.int16 and vals.dtype==np.complex128 and len(rows)==len(cols)==n
for idx,s in enumerate(scalars):
 j1,j2,name,e0,e1,kx,kq,ts,xs,start,count=s; sp=spaces[xs]; dt=dim(spaces[ts]);dx=dim(sp);rr=rows[start:start+count].astype(np.int64);cc=cols[start:start+count].astype(np.int64);v=vals[start:start+count]
 if len(v):
  if rr.min()<0 or rr.max()>=dt or cc.min()<0 or cc.max()>=dx:faults.append(('bounds',idx))
  if not np.all(np.isfinite(v)):faults.append(('finite',idx))
  maxabs=max(maxabs,float(np.max(abs(v))))
 if not (j1>=j2 and (j1+j2>0 or j1+j2==0 and j1>=0)):faults.append(('mode',idx))
 keys=rr*dx+cc; order=np.argsort(keys);keys=keys[order];vc=v[order]
 if len(keys)>1 and np.any(keys[1:]==keys[:-1]):faults.append(('duplicate',idx))
 counts['coefficients']+=count;counts['zeros']+=int(np.sum(v==0));counts[name]+=count
 # Independently inspect exact storage symmetry of self-paired modes where applicable
 if not sp.get('constant') and (j1+j2==0 or j1==j2):
  cells=len(sp['breaks'])-1;nl=sp['nl'];stride=sp['p']-1;origin=(len(sp['breaks'])//2)*stride;stored_left+=int(np.sum(cc<origin));stored_plane+=int(np.sum((cc>=origin)&(cc<origin+nl)));stored_right+=int(np.sum(cc>=origin+nl))
  node,slot=np.divmod(cc,stride);vertex=slot<nl
  reflected=np.where(vertex,(cells-node)*stride+slot,(cells-1-node)*stride+slot)
  sg=sign[name]*(-1)**kx*np.where(vertex,(-1.)**slot,(-1.)**(slot-nl))
  want=sg*(v if j1+j2==0 else np.conj(v))
  reflected_key=rr*dx+reflected
  loc=np.searchsorted(keys,reflected_key);good=loc<len(keys);good[good]&=keys[loc[good]]==reflected_key[good]
  got=np.zeros_like(v);got[good]=vc[loc[good]]
  # Distinguish missing reflected entries from available mismatches
  sym_missing+=int(np.sum(~good & (want!=0)));total_sym+=len(v)
  if np.any(good):worst_sym=max(worst_sym,float(np.max(abs(got[good]-want[good]))))
  counts['reflected_available_mismatch']+=int(np.sum(good & (got!=want)))
  counts['fixed_plane_mismatch']+=int(np.sum((reflected==cc)&(got!=want)))
 if j1==0 and j2==0 and np.any(v.imag!=0):faults.append(('zero_mode_not_real',idx))
 if idx%250==0:print('scalar',idx,'checked coefficients',counts['coefficients'],flush=True)
r=dict(scalars=len(scalars),coefficients=n,counts=dict(counts),faults=faults,all_scalar_intervals_cover_exactly=True,self_paired_coefficients=total_sym,missing_reflected_nonzero=sym_missing,max_available_reflection_difference=worst_sym,max_coefficient_abs=maxabs,stored_left=stored_left,stored_plane=stored_plane,stored_right=stored_right)
print(json.dumps(r,indent=2));json.dump(r,open('ab_state_audit.json','w'),indent=2)
