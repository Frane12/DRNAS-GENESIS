import numpy as np,json
from replay import grid
def rel(a,b):
 A=np.load(a+'_end.npz')['ah'];B=np.load(b+'_end.npz')['ah'];n=A.shape[-1];m=B.shape[-1];k,k2,cut=grid(n);K,K2,_=grid(m)
 ix=tuple(np.broadcast_to(q,(n,n,n))[cut].astype(int)%m for q in k)
 aa=np.zeros_like(B);aa[(slice(None),*ix)]=A[:,cut]
 return float(np.sqrt(np.sum((1+K2)**2*np.sum(abs(aa-B)**2,axis=0))/np.sum((1+K2)**2*np.sum(abs(B)**2,axis=0))))
pairs=[('N24_dt0.005','N32_dt0.005'),('N32_dt0.005','N48_dt0.005'),('N48_dt0.005','N48_dt0.0025'),('N48_dt0.005','N64_dt0.005'),('N64_dt0.005','N80_dt0.005'),('N80_dt0.005','N96_dt0.005'),('N80_dt0.005','N80_dt0.0025')]
out=[]
for x,y in pairs:
 try:r=rel(x,y)
 except FileNotFoundError:continue
 out.append(dict(first=x,second=y,relative_H2=r));print(out[-1])
json.dump(out,open('controls.json','w'),indent=2)
