import numpy as np,glob,json
from run import grid
def load(tag,t):
 cfg=json.load(open(tag+'/config.json'));k,k2,cut=grid(tuple(cfg['shape']));idx=np.array([np.broadcast_to(z,cfg['shape'])[cut] for z in k]).astype(int).T
 f=min(glob.glob(tag+'/state*.npz'),key=lambda f:abs(float(f.split('_')[-1].split('.')[0])*cfg['dt']-t))
 x=np.load(f)
 assert abs(float(x['t'])-t)<1e-10
 return {tuple(i):a for i,a in zip(idx,x['ah'].T)}
def rel(a,b,s):
 keys=set(a)|set(b);n=sum((1+sum(i*i for i in k))**s*np.sum(abs(a.get(k,0)-b.get(k,0))**2) for k in keys);d=sum((1+sum(i*i for i in k))**s*np.sum(abs(i)**2) for k,i in b.items());return np.sqrt(n/d)
out=[]
for t in [0,.88,2.8,6.56,11.68,12.8]:
 a=load('half',t);p=load('pilot',t);s=load('spatial',t)
 out.append(dict(t=t,dt2_L2=rel(p,a,0),dt2_H2=rel(p,a,2),space_L2=rel(a,s,0),space_H2=rel(a,s,2)))
 print(out[-1],flush=True)
json.dump(out,open('dynamics_controls.json','w'),indent=2)
