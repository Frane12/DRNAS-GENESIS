"""Select prospective pairs only up to the first saved record, then freeze IDs."""
import numpy as np,json,sys
from pathlib import Path
folder=Path(sys.argv[1]);book=json.load(open(folder/'run.json'));r=book['rows'];idx=next(i for i,v in enumerate(r) if v['Z']>=2*r[0]['Z']);x0=np.load(folder/r[0]['path'])['x'];x1=np.load(folder/r[idx]['path'])['x'];f0=np.prod(np.cos((x0-x0[0])/2)**8,axis=1)
def ramp(lo,hi):
 y=np.clip((f0-lo)/(hi-lo),0.,1.);return y*y*(3-2*y)
C=ramp(.72,.97);N=ramp(.24,.66)-C;f=C-N
# categories: thresholds plus different initial zone weights. Search all 4097 material points.
conds=['d0>=.2','d0>=.4','d0>=.8','d0>=1.2','C-N weight separation >=.7','C to N','expansion d0>=.4'];best={c:(float('inf'),0,0,0.,0.) for c in conds}
for i in range(0,len(x0),64):
 I=np.arange(i,min(i+64,len(x0)));J=np.arange(len(x0));d0=np.linalg.norm(x0[I,None]-x0[None,:],axis=-1);d1=np.linalg.norm(x1[I,None]-x1[None,:],axis=-1);mask=(I[:,None]<J[None,:]);ratio=np.divide(d1,d0,out=np.full_like(d0,np.inf),where=d0>0)
 masks=[d0>=.2,d0>=.4,d0>=.8,d0>=1.2,(abs(f[I,None]-f[None,:])>=.7)&(d0>=.2),(((C[I,None]>.5)&(N[None,:]>.5))|((N[I,None]>.5)&(C[None,:]>.5)))&(d0>=.2),d0>=.4]
 for c,m in zip(conds,masks):
  score=ratio if not c.startswith('expansion') else -ratio
  val=np.where(mask&m,score,np.inf);k,l=np.unravel_index(np.argmin(val),val.shape)
  if val[k,l]<best[c][0]:best[c]=(float(val[k,l]),int(I[k]),int(l),float(d0[k,l]),float(d1[k,l]))
# deduplicate, keep categories plus fixed control pair with comparable initial separation selected by IDs.
out={};
for c,(_,i,j,a,b) in best.items():
 if not a:continue
 k=(i,j);out.setdefault(k,dict(ids=[i,j],categories=[],initial_distance=a,selection_distance=b,initial_label_diff=float(abs(f[i]-f[j])),C=[float(C[i]),float(C[j])],N=[float(N[i]),float(N[j])]))['categories'].append(c)
# deterministic first and farthest initial pair (no future selection) as control
j=int(np.argmax(np.linalg.norm(x0-x0[0],axis=1)));k=(0,j);out.setdefault(k,dict(ids=[0,j],categories=['marker & farthest initial label'],initial_distance=float(np.linalg.norm(x0[0]-x0[j])),selection_distance=float(np.linalg.norm(x1[0]-x1[j])),initial_label_diff=float(abs(f[0]-f[j])),C=[float(C[0]),float(C[j])],N=[float(N[0]),float(N[j])]))
res=dict(selection_N=book['spec']['N'],selection_time=r[idx]['t'],selection_ratio=r[idx]['Z']/r[0]['Z'],pairs=list(out.values()));Path(sys.argv[2]).write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
