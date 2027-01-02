import numpy as np,json
from scipy.integrate import simpson
d=json.load(open('dense_rate48.json'));r=d['rows'];t=np.array([v['t'] for v in r]);D=np.array([v['donor'] for v in r]);rw=np.array([v['rate_w'] for v in r]);rs=np.array([v['rate_S'] for v in r]);ex=np.array([v['exact_increment'] for v in r[1:]])
data=[]
for lo,hi in [(.275,.35),(.4,.475)]:
 i=np.argmin(abs(t-lo));k=np.argmin(abs(t-hi))
 if abs(t[i]-lo)>1e-10 or abs(t[k]-hi)>1e-10 or k<=i:continue
 I=slice(i,k+1);T=t[I];R1=simpson(rw[I],x=T,axis=0);R2=simpson(rs[I],x=T,axis=0);delta=D[k,0]-D[i,0];exact=ex[i:k].sum(axis=0);trap=np.trapezoid(rw[I]+rs[I],x=T,axis=0)
 row=dict(interval=[T[0],T[-1]],nodes=len(T),delta=delta.tolist(),receiver_rate=R1.tolist(),strain_rate=R2.tolist(),residual=(delta-R1-R2).tolist(),trap_residual=(delta-trap).tolist(),exact_w=exact[:,0].tolist(),exact_S=exact[:,1].tolist(),exact_residual=(delta-exact.sum(axis=1)).tolist())
 data.append(row)
 print(lo,hi,len(T), 'max exact error',np.max(abs(delta-exact.sum(axis=1))))
 for key in ['delta','receiver_rate','strain_rate','residual','trap_residual','exact_w','exact_S']:
  print(key,np.trace(np.array(row[key])[:,1],axis1=-2,axis2=-1).round(6))
json.dump(data,open('dense_rate_summary.json','w'),indent=2)
