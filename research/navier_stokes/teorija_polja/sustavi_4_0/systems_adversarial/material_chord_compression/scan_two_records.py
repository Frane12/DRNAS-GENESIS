"""Retrospective all-pair endpoint scan, explicitly separate from prospectively frozen pairs."""
import numpy as np,json,sys
from pathlib import Path
f=Path(sys.argv[1]);book=json.load(open(f/'run.json'));r=book['rows'];idx=next(i for i,v in enumerate(r) if v['Z']>=2*r[0]['Z']);x0=np.load(f/r[0]['path'])['x'];x1=np.load(f/r[idx]['path'])['x'];x2=np.load(f/r[-1]['path'])['x'];f0=np.prod(np.cos((x0-x0[0])/2)**8,axis=1)
def ramp(lo,hi):y=np.clip((f0-lo)/(hi-lo),0.,1.);return y*y*(3-2*y)
C=ramp(.72,.97);N=ramp(.24,.66)-C;f0=C-N;names=['all d0>=.2','d0>=.4','labeldiff>=.7','C to N'];stats={k:{'count':0,'both_log2':0,'both_positive':0,'max_min':-1e9} for k in names}
for i in range(0,len(x0),64):
 I=np.arange(i,min(i+64,len(x0)));J=np.arange(len(x0));d0=np.linalg.norm(x0[I,None]-x0[None,:],axis=-1);d1=np.linalg.norm(x1[I,None]-x1[None,:],axis=-1);d2=np.linalg.norm(x2[I,None]-x2[None,:],axis=-1);valid=(I[:,None]<J[None,:])&(d0>=.2);l1=np.log(np.maximum(d0,1e-300)/np.maximum(d1,1e-300));l2=np.log(np.maximum(d1,1e-300)/np.maximum(d2,1e-300));small=np.minimum(l1,l2);masks=[valid,valid&(d0>=.4),valid&(abs(f0[I,None]-f0[None,:])>=.7),valid&(((C[I,None]>.5)&(N[None,:]>.5))|((N[I,None]>.5)&(C[None,:]>.5)))]
 for name,m in zip(names,masks):
  S=stats[name];S['count']+=int(m.sum());S['both_log2']+=int((m&(small>=np.log(2))).sum());S['both_positive']+=int((m&(small>0)).sum());v=np.where(m,small,-1e9);k,l=np.unravel_index(v.argmax(),v.shape)
  if v[k,l]>S['max_min']:S.update(max_min=float(v[k,l]),ids=[int(I[k]),int(l)],d=[float(d0[k,l]),float(d1[k,l]),float(d2[k,l])],logs=[float(l1[k,l]),float(l2[k,l])],labeldiff=float(abs(f0[I[k]]-f0[l])))
print(json.dumps(dict(N=book['spec']['N'],first_t=r[idx]['t'],end_t=r[-1]['t'],end_ratio=r[-1]['Z']/r[0]['Z'],stats=stats),indent=2))
