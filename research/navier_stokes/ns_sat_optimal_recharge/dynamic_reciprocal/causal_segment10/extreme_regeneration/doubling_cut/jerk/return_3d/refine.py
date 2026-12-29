import os,sys,json,time,numpy as np
from audit import Lane,diag
tag,label,base=sys.argv[1:4];shape=tuple(map(int,sys.argv[4:7]));shift=tuple(map(float,sys.argv[7:10]))
lane=Lane(tag);old=json.load(open(base+'.json'));cache={(r['panel'],round(r['t'],10)):r for r in old};rows=[]
tt=time.time()
for no,(lo,hi,rec,M) in enumerate(lane.pieces):
 ts=np.unique(np.r_[lo,lane.ts[(lane.ts>lo+1e-10)&(lane.ts<hi-1e-10)],hi])
 for t in ts:
  key=(no,round(float(t),10))
  if key in cache:r=cache[key]
  else:r=diag(lane,float(t),rec,M,shape,shift);r.update(panel=no,record=rec)
  rows.append(r)
 json.dump(rows,open(label+'.json','w'))
 print(label,no,len(rows),round(time.time()-tt,1),flush=True)
