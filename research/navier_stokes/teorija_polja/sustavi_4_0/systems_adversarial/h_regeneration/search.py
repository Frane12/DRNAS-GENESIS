import numpy as np
import sys
l=np.arange(-180,181); ks=np.array([1.,4,5,6,8,10,12])
nu=np.array([.00004,.00006,.00008,.0001,.00014,.00017,.0002,.00023,.00026,.00029,.00032,.00035,.0004,.00045,.0005,.00055,.0006])[:,None,None]
D=nu*(ks[None,:,None]**2+l**2)
def R(a,t):
 p=np.zeros_like(a); p[:,:,:-1]+=a[:,:,1:];p[:,:,1:]-=a[:,:,:-1]
 return .5*np.exp(-nu*t)*ks[None,:,None]*p-D*a
a=np.zeros_like(D); a[:,:,180]=1/ks; a[:,1:,179]=a[:,1:,181]=.8/ks[1:]; a[:,1:,178]=a[:,1:,182]=.45/ks[1:]; a[:,1:,:] /= np.sqrt(np.sum((ks[None,1:,None]**2+l**2)*a[:,1:,:]**2,axis=-1,keepdims=True))
arr=[];dt=.05
for j in range(501):
 t=j*dt; f=R(a,t)
 arr.append(np.sum((ks[None,:,None]**2+l**2)*a*a,axis=-1))
 b=R(a+dt/2*f,t+dt/2);c=R(a+dt/2*b,t+dt/2)
 a+=dt/6*(f+2*b+2*c+R(a+dt*c,t+dt))
x=np.array(arr)
out=[]
for k in range(1,len(ks)):
 for i,v in enumerate(nu.ravel()):
  for r in [.35,.5,.65,.8,1,1.3,1.6,2.,2.5,3.,4.,5.,6.,8.,12.]:
   beta=float(sys.argv[1]) if len(sys.argv)>1 else 1.5
   z=(np.exp(-2*v*np.arange(len(x))*dt)+beta**2*(x[:,i,0]+r*x[:,i,k]))/(1+beta**2*(1+r))
   p=np.flatnonzero(np.diff(np.sign(np.diff(z)))<0)+1
   if len(p)<1:continue
   j=p[0];b=len(z)-1; peak=z[j];dip=z[j:np.argmax(z>=16)].min() if z.max()>=16 and np.argmax(z>=16)>j else 0
   if 4.15<peak<15.90 and z[j:].max()>16.1 and dip<.992*peak:out.append((ks[k],v,r,round(float(z.max()),2),round(float(peak),3),round(float(1-dip/peak),3),j*dt,np.argmax(z>=16)*dt))
print(sorted(out,key=lambda a:-a[5] if beta==1.5 else a[7])[:20])
