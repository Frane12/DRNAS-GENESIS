import numpy as np,json
from adaptive3 import initial,run,grid
p=[1,2,0] # proper cyclic rotation: both physical coordinates and vector components
u,K,T,nu,dt=initial('shear')
a,b=run(u,K,T,nu,dt=dt)
ur=np.transpose(u[p],(0,2,3,1));Kr=tuple(K[i] for i in p)
c,d=run(ur,Kr,T,nu,dt=dt)
expected=tuple(a['K'][i] for i in p); assert tuple(c['K'])==expected
b_r=np.transpose(b[p],(0,2,3,1));rel=float(np.linalg.norm(d-b_r)/np.linalg.norm(b_r))
assert rel<1e-11
# zero control
z,zz=run(np.zeros((3,5,5,5),complex),(2,2,2),.1,.01,dt=.05)
assert z['status']=='PASS' and z['final_E']==0 and not z['rejects']
out=dict(status='PASS',base_K=a['K'],rotated_K=c['K'],expected=expected,relative_field_error=rel,zero_E=z['final_E'])
json.dump(out,open('permutation_check.json','w'),indent=2);print(out)
