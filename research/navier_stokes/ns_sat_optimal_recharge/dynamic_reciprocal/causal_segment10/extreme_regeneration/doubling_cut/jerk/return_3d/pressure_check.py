import sys,json,numpy as np
from run import grid,fft,inv,proj
from audit import Lane,surf
out=[]
for tag in ['half','spatial']:
 lane=Lane(tag);shape=(48,256,24);shift=(.37,.19,.53);k,k2,_=grid(shape);N=np.prod(shape);kn=np.array([np.broadcast_to(z,lane.shape)[lane.cut].astype(int) for z in lane.k]); idx=tuple(kn[i]%shape[i] for i in range(3));phase=np.exp(2j*np.pi*sum(kn[i]*shift[i]/shape[i] for i in range(3)))
 def pad(z):
  d=np.zeros((3,*shape),complex);d[(slice(None),*idx)]=z[:,lane.cut]*N/lane.N*phase;return d
 for t in [0,.88,2.8,6.56,11.68,12.8]:
  a=lane.state(t);v,j=surf(a,lane.k,lane.k2,lane.cut);uh,vh,jh=map(pad,(a,v,j));u,vv,jj=map(inv,(uh,vh,jh))
  du=np.array([inv(1j*ki*uh) for ki in k]);dv=np.array([inv(1j*ki*vh) for ki in k])
  Gt=np.einsum('i...,ij...->j...',vv,du)+np.einsum('i...,ij...->j...',u,dv)
  src=2*np.einsum('ij...,ji...->...',du,dv);pt=fft(src)/np.where(k2==0,1,k2);pt[0,0,0]=0
  gradpt=np.array([inv(1j*ki*pt) for ki in k]);Gth=fft(Gt);gradpt2=inv(proj(Gth,k,k2)-Gth)
  def rms(x):return np.sqrt(np.mean(np.sum(x*x,axis=0)))
  out.append(dict(tag=tag,t=t,pt_rms=float(rms(gradpt)),relative_poisson_error=float(rms(gradpt-gradpt2)/max(rms(gradpt),1e-300)),relative_projected_force_leak=float(rms(Gt+jj+inv(.001*k2*vh)+gradpt)/rms(Gt))))
  print(out[-1],flush=True)
json.dump(out,open('pressure_controls.json','w'),indent=2)
