import numpy as np, json
from scipy.fft import fftn,ifftn

def run(n,nu,dt,T=4,preload=False):
 f=np.fft.fftfreq(n,1/n); k=np.array(np.meshgrid(f,f,f,indexing='ij')); q=(k*k).sum(0); r=np.sqrt(q); keep=(3*abs(k).max(0)<n)&(q>0); den=np.where(q>0,q,1); axes=(-3,-2,-1)
 fft=lambda x:fftn(x,axes=axes,norm='forward',workers=2)
 inv=lambda x:ifftn(x,axes=axes,norm='forward',workers=2).real
 def proj(x):return (x-k*(k*x).sum(0)/den)*keep
 def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 cuts=np.array([1,2,4,8]); masks=np.array([r>=c for c in cuts]); bands=masks[:-1]&~masks[1:]
 x,y,z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij'); v=np.array([np.sin(y),np.zeros_like(x),3*np.sin(x)])+.2*np.array([np.sin(y+z),np.cos(x+z),np.sin(x+y)])
 if preload: v+=.65*np.array([np.sin(5*y+3*z),np.cos(5*x+3*z),np.sin(5*x+3*y)])
 u=proj(fft(v)); steps=round(T/dt); dt=T/steps
 def energies(u):return .5*np.array([np.sum(abs(u[:,m])**2) for m in masks])
 def rhs(u):
  N=proj(fft(cross(inv(u),inv(1j*cross(k,u))))); E=np.sum(abs(u)**2,axis=0); W=np.sum((u.conj()*N).real,axis=0)
  J=np.array([W[m].sum() for m in masks]); D=np.array([(q*E)[m].sum() for m in masks]); direct=np.array([W[m].sum() for m in bands]); defect=np.max(abs(direct-(J[:-1]-J[1:])))
  return N-nu*q*u,np.array([J,D,np.maximum(J,0),np.maximum(-J,0),energies(u)]),defect
 F0=energies(u); Q=np.zeros((5,len(cuts))); peak=F0.copy(); defect=0.; records=[]
 for i in range(steps):
  a,A,da=rhs(u); b,B,db=rhs(u+dt*a/2); c,C,dc=rhs(u+dt*b/2); d,D,dd=rhs(u+dt*c); u=proj(u+dt*(a+2*b+2*c+d)/6); Q+=dt*(A+2*B+2*C+D)/6; defect=max(defect,da,db,dc,dd); F=energies(u); peak=np.maximum(peak,F)
  if i%10==0 or i==steps-1: records.append(dict(t=(i+1)*dt,F=F.tolist(),J_integral=Q[0].tolist(),visc_integral=(nu*Q[1]).tolist()))
 residual=F-F0-Q[0]+nu*Q[1]; shell=lambda v: v[:-1]-v[1:]
 return dict(n=n,nu=nu,dt=dt,T=T,preload=preload,occupancy=Q[4].tolist(),joint_tail_utilization=float(2*nu*np.dot(cuts**2,Q[4])/(4/3*F0[0])),joint_shell_utilization=float(2*nu*np.dot(cuts**2,np.r_[shell(Q[4]),Q[4][-1]])/F0[0]),cuts=cuts.tolist(),F0=F0.tolist(),Ffinal=F.tolist(),peak=peak.tolist(),net=Q[0].tolist(),positive=Q[2].tolist(),negative=Q[3].tolist(),diss=(nu*Q[1]).tolist(),shell_residual=shell(residual).tolist(),max_tail_time_balance_error=float(max(abs(residual))),max_shell_algebra_error=float(defect),records=records)
if __name__=='__main__':
 out=[]
 for n,nu,dt,preload in [(24,.01,.05,False),(24,.01,.05,True),(32,.01,.05,True),(32,.01,.025,True)]:
  a=run(n,nu,dt,preload=preload); out.append(a); print({k:v for k,v in a.items() if k!='records'},flush=True); json.dump(out,open('/mnt/data/DRNAS_BLOCK_CLOSURE04_results.json','w'),indent=2)
