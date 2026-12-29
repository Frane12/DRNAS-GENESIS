import os,sys,json,time,numpy as np
from replay import grid,initial,rhs,jet,inner,NU,T
n=int(sys.argv[1]);dt=float(sys.argv[2]);k,k2,cut=grid(n);a=initial(n,k,k2,cut);steps=round(T/dt);tag=f'N{n}_dt{dt}';samples=[];tt=time.time()
for i in range(steps+1):
 t=i*dt
 if abs(t*10-round(t*10))<1e-10:
  r,d=jet(a,k,k2,cut);r['t']=t;samples.append(r);np.savez_compressed(f'{tag}_t{round(t*10)}.npz',ah=a/n**3);print(tag,t,r['Y'],round(time.time()-tt,1),flush=True)
 if i==steps:break
 v=rhs(a,k,k2,cut);b=rhs(a+dt*v/2,k,k2,cut);c=rhs(a+dt*b/2,k,k2,cut);d=rhs(a+dt*c,k,k2,cut);a+=dt*(v+2*b+2*c+d)/6
np.savez_compressed(tag+'_end.npz',ah=a/n**3)
json.dump(dict(n=n,dt=dt,samples=samples),open(tag+'_fast.json','w'),indent=2)
