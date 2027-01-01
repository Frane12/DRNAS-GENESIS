"""Exact rank lower bounds on actual binary32 force/gradient column data.
No author modules, no claim of continuum coercivity or the generated Y_f rank."""
import numpy as np,glob,hashlib,json,sys
from pathlib import Path
P=65537;ROOT=Path('/tmp/ab2/raw/count/holds');M={n:h for h,n in (s.split('  ',1)for s in Path('/tmp/ab2/manifest').read_text().splitlines())}
def mod32(x,p=P):
 u=np.ascontiguousarray(x,dtype=np.float32).view(np.uint32);e=((u>>23)&255).astype(np.int32);assert (e!=255).all();m=(u&0x7fffff).astype(np.int64)+(e!=0)*2**23;ex=np.where(e,e-150,-149);powers=np.array([pow(2,j,p) for j in range(-149,105)],dtype=np.int64);v=m*powers[ex+149]%p;return np.where(u>>31,(-v)%p,v)
def rank_mod(a,p=P):
 a=a.copy();n,m=a.shape;k=0;cols=[]
 for j in range(m):
  idx=np.flatnonzero(a[k:,j]);
  if not len(idx):continue
  q=k+idx[0];a[[k,q]]=a[[q,k]];a[k,j:]=a[k,j:]*pow(int(a[k,j]),-1,p)%p
  if k+1<n:a[k+1:,j:]=(a[k+1:,j:]-a[k+1:,j,None]*a[k,j:][None,:])%p
  k+=1;cols.append(j)
  if k==n:break
 return k,cols
out=[];acc={f:np.empty((48 if f!='mixed' else 96,0),dtype=np.int64) for f in ['b','Xb','Xc','mixed']}
for path in sorted(ROOT.glob('*.npz')):
 sha=hashlib.sha256(path.read_bytes()).hexdigest();assert sha==M['count/holds/'+path.name]
 z=np.load(path,allow_pickle=False);groups={f:{} for f in ['b','Xb','Xc']}
 for n in z.files:
  f,i,j=n.rsplit('_',2);a=z[n];assert a.dtype==np.complex64 and a.shape[0]==48 and np.isfinite(a).all();assert (int(i),int(j))!=(0,0) or not a.imag.any();groups[f][int(i),int(j)]=a
 assert set(groups['b'])==set(groups['Xb']);rec={'cell':path.stem,'sha256':sha,'modes':{f:len(g) for f,g in groups.items()}};cells={}
 for f,g in groups.items():
  cells[f]=np.concatenate([mod32(a.real.reshape(48,-1)) for a in g.values()]+[mod32(a.imag.reshape(48,-1)) for a in g.values()],axis=1) if g else np.empty((48,0),np.int64)
 # mixed field: align same (n,l, tensor component, polynomial indices), missing modes are zeros.
 blocks=[]
 for mode in sorted(set(groups['Xb'])|set(groups['Xc'])):
  x,y=groups['Xb'].get(mode),groups['Xc'].get(mode);a=x if x is not None else y
  if x is None:x=np.zeros_like(a)
  if y is None:y=np.zeros_like(a)
  assert x.shape==y.shape
  for part in ('real','imag'):blocks.append(mod32(np.concatenate([getattr(x,part),getattr(y,part)],axis=0).reshape(96,-1)))
 cells['mixed']=np.concatenate(blocks,axis=1) if blocks else np.empty((96,0),np.int64)
 for f,A in cells.items():
  k,cols=rank_mod(A);rec[f+'_rank_mod']=k
  # Storing pivot columns alone preserves the previously witnessed modular span.
  acc[f]=np.concatenate([acc[f],A[:,cols]],axis=1);k2,c2=rank_mod(acc[f]);acc[f]=acc[f][:,c2];rec[f+'_cumulative_rank_mod']=k2
 out.append(rec);print(rec,flush=True)
 if all(acc[f].shape[1]==acc[f].shape[0] for f in acc):break
report={'prime':P,'records':out,'status':'exact modular ranks are rigorous lower bounds for the stored real coefficient arrays; no result for solenoidal quotient, error interval, all-domain pin Gram, or elimination Y_f'}
Path('/tmp/ab2/mixed_rank.json').write_text(json.dumps(report,indent=2));print('DONE',[(f,a.shape[1]) for f,a in acc.items()])
