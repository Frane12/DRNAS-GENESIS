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
 F0=energies(u); Q=np.zeros((5,len(cuts))); peak=F0.copy(); defect=0.; records=[dict(t=0,F=F0.tolist(),Q=Q.tolist())]
 for i in range(steps):
  a,A,da=rhs(u); b,B,db=rhs(u+dt*a/2); c,C,dc=rhs(u+dt*b/2); d,D,dd=rhs(u+dt*c); u=proj(u+dt*(a+2*b+2*c+d)/6); Q+=dt*(A+2*B+2*C+D)/6; defect=max(defect,da,db,dc,dd); F=energies(u); peak=np.maximum(peak,F)
  records.append(dict(t=(i+1)*dt,F=F.tolist(),Q=Q.tolist()))
 residual=F-F0-Q[0]+nu*Q[1]; shell=lambda v: v[:-1]-v[1:]
 return dict(n=n,nu=nu,dt=dt,T=T,preload=preload,occupancy=Q[4].tolist(),joint_tail_utilization=float(2*nu*np.dot(cuts**2,Q[4])/(4/3*F0[0])),joint_shell_utilization=float(2*nu*np.dot(cuts**2,np.r_[shell(Q[4]),Q[4][-1]])/F0[0]),cuts=cuts.tolist(),F0=F0.tolist(),Ffinal=F.tolist(),peak=peak.tolist(),net=Q[0].tolist(),positive=Q[2].tolist(),negative=Q[3].tolist(),diss=(nu*Q[1]).tolist(),shell_residual=shell(residual).tolist(),max_tail_time_balance_error=float(max(abs(residual))),max_shell_algebra_error=float(defect),records=records)

def cycles(a):
 t=np.array([r['t'] for r in a['records']]); F=np.array([r['F'] for r in a['records']]); Q=np.array([r['Q'] for r in a['records']]); e=F[:,:-1]-F[:,1:]; out=[]; nu=a['nu']
 for j,K in [(1,2),(2,4)]:
  y=e[:,j]; p=np.argmax(y); peak=y[p]; theta=peak/2
  if y[0]>=theta or y[-1]>=theta: out.append(dict(K=K,peak=float(peak),peak_t=float(t[p]),initial=float(y[0]),final=float(y[-1]),censored=True)); continue
  s=np.flatnonzero(y[:p]<theta)[-1]; end=p+np.flatnonzero(y[p:]<theta)[0]
  f1=(theta-y[s])/(y[s+1]-y[s]); f2=(theta-y[end-1])/(y[end]-y[end-1]); ts=t[s]+f1*(t[s+1]-t[s]); te=t[end-1]+f2*(t[end]-t[end-1]); dq=(Q[end-1]+f2*(Q[end]-Q[end-1]))-(Q[s]+f1*(Q[s+1]-Q[s])); I=dq[2,j]+dq[3,j+1]; O=dq[3,j]+dq[2,j+1]; diss=nu*(dq[1,j]-dq[1,j+1]); occ=dq[4,j]-dq[4,j+1]
  out.append(dict(K=K,peak=float(peak),peak_t=float(t[p]),threshold=float(theta),start=float(ts),end=float(te),lifetime=float(te-ts),dimensionless_lifetime=float(nu*K*K*(te-ts)),effective_lifetime=float(occ/peak),incoming=float(I),outgoing=float(O),forward=float(dq[2,j+1]),backward=float(dq[3,j]),diss=float(diss),balance_defect=float(I-O-diss),lifetime_upper=float(diss/(2*nu*K*K*theta)),censored=False))
 return out
if __name__=='__main__':
 out=[]
 for n,dt in [(24,.04),(32,.04)]:
  a=run(n,.05,dt,T=12,preload=False); a['cycles']=cycles(a);out.append(a);print(n,dt,a['cycles'],a['max_tail_time_balance_error'],flush=True);json.dump(out,open('/mnt/data/DRNAS_BLOCK_CLOSURE06_results.json','w'),indent=2)
