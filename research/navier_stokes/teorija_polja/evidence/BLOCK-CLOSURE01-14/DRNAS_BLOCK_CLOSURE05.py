import numpy as np,json
from scipy.fft import fftn,ifftn

def run(n,dt,pre=False,nu=.01,T=2):
 f=np.fft.fftfreq(n,1/n); k=np.array(np.meshgrid(f,f,f,indexing='ij')); q=(k*k).sum(0); r=np.sqrt(q); keep=(3*abs(k).max(0)<n)&(q>0); den=np.where(q>0,q,1); axes=(-3,-2,-1)
 fft=lambda x:fftn(x,axes=axes,norm='forward',workers=2)
 inv=lambda x:ifftn(x,axes=axes,norm='forward',workers=2).real
 def proj(x):return (x-k*(k*x).sum(0)/den)*keep
 def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 def nonlinear(u):return proj(fft(cross(inv(u),inv(1j*cross(k,u)))))
 cuts=[2,4,8]; masks=[r>=c for c in cuts]; x,y,z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij'); v=np.array([np.sin(y),np.zeros_like(x),3*np.sin(x)])+.2*np.array([np.sin(y+z),np.cos(x+z),np.sin(x+y)])
 if pre:v+=.65*np.array([np.sin(5*y+3*z),np.cos(5*x+3*z),np.sin(5*x+3*y)])
 u=proj(fft(v)); E0=.5*np.sum(abs(u)**2); steps=round(T/dt); dt=T/steps
 def rhs(u):
  N=nonlinear(u); E=np.sum(abs(u)**2,axis=0); W=np.sum((u.conj()*N).real,axis=0); J=np.array([W[m].sum() for m in masks]); D=np.array([(q*E)[m].sum() for m in masks]);return N-nu*q*u,np.array([J,nu*D,np.maximum(J,0),np.maximum(-J,0)])
 def diag(u,t,Q):
  N=nonlinear(u); F=[]; G=[]; L=[]; err=[]
  for m in masks:
   a=u*(~m); h=u*m; ba=nonlinear(a)*m; hp=inv(h); F.append(.5*np.sum(abs(h)**2)); G.append(np.linalg.norm(ba)); L.append(np.sum(r*np.sqrt(np.sum(abs(a)**2,axis=0)))); geo=-sum(np.mean(np.sum(hp*inv(1j*k[j]*a),axis=0)*hp[j]) for j in range(3)); err.append(abs(np.vdot(h,N).real-np.vdot(h,ba).real-geo))
  return dict(t=t,E=float(.5*np.sum(abs(u)**2)),F=F,G=G,L=L,defect=max(err),Q=Q.tolist())
 Q=np.zeros((4,len(cuts))); rec=[diag(u,0,Q)]
 for i in range(steps):
  a,A=rhs(u); b,B=rhs(u+dt*a/2); c,C=rhs(u+dt*b/2); d,D=rhs(u+dt*c); u=proj(u+dt*(a+2*b+2*c+d)/6); Q+=dt*(A+2*B+2*C+D)/6; rec.append(diag(u,(i+1)*dt,Q))
 F=np.array([a['F'] for a in rec]); X=np.sqrt(2*F); G=np.array([a['G'] for a in rec]); L=np.array([a['L'] for a in rec]); Qs=np.array([a['Q'] for a in rec]); events=[]
 for j,K in enumerate(cuts[:-1]):
  for low,high in [(0.001,.01),(.01,.1),(.1,.5)]:
   for e in range(1,len(F)):
    if F[e,j]>=high and F[e-1,j]<high:
     p=np.flatnonzero(F[:e,j]<=low)
     if not len(p):continue
     s=int(p[-1]); sl=slice(s,e+1); dX=X[e,j]-X[s,j]; rate=G[sl,j]+np.maximum(L[sl,j]-nu*K*K,0)*X[sl,j]; bound=dX/max(rate)
     dq=Qs[e]-Qs[s]; de=F[e,j]-F[e,j+1]-F[s,j]+F[s,j+1]; diss=dq[1,j]-dq[1,j+1]; req=de+diss+dq[3,j]+dq[2,j+1]-dq[3,j+1]
     events.append(dict(K=K,low=low,high=high,start=s*dt,end=e*dt,duration=(e-s)*dt,clock_sample_lower=float(bound),shell_change=float(de),incoming_positive=float(dq[2,j]),outgoing_positive=float(dq[2,j+1]),return_from_above=float(dq[3,j+1]),back_to_below=float(dq[3,j]),shell_diss=float(diss),shell_balance_error=float(dq[2,j]-req)))
 residual=F-F[0]-Qs[:,0]+Qs[:,1]
 return dict(n=n,nu=nu,dt=dt,T=T,preload=pre,E0=float(E0),Efinal=rec[-1]['E'],cuts=cuts,max_algebra_defect=float(max(a['defect'] for a in rec)),max_time_balance_defect=float(np.max(abs(residual))),events=events,records=rec)
if __name__=='__main__':
 out=[]
 for n,dt,pre in [(24,.05,False),(24,.025,False),(32,.05,True),(32,.025,True)]:
  a=run(n,dt,pre);out.append(a);print({k:v for k,v in a.items() if k!='records'},flush=True);json.dump(out,open('/mnt/data/DRNAS_BLOCK_CLOSURE05_results.json','w'),indent=2)
