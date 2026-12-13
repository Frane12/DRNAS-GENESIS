import json,numpy as np
from scipy.fft import fftn,ifftn
from pathlib import Path
ROOT=Path(__file__).parent

def run(n,nu,preload):
 f=np.fft.fftfreq(n,1/n); k=np.array(np.meshgrid(f,f,f,indexing='ij')); q=(k*k).sum(0); r=np.sqrt(q); keep=(3*abs(k).max(0)<n)&(q>0); den=np.where(q>0,q,1); axes=(-3,-2,-1)
 fft=lambda x:fftn(x,axes=axes,norm='forward',workers=2)
 inv=lambda x:ifftn(x,axes=axes,norm='forward',workers=2).real
 def proj(x):return (x-k*(k*x).sum(0)/den)*keep
 def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 def nonlinear(u):return proj(fft(cross(inv(u),inv(1j*cross(k,u)))))
 def rhs(u):return nonlinear(u)-nu*q*u
 def norm(a):return float(np.sqrt(np.sum(abs(a)**2)))
 def inner(a,b):return float(np.vdot(a,b).real)
 x,y,z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij'); v=np.array([np.sin(y),np.zeros_like(x),3*np.sin(x)])+.2*np.array([np.sin(y+z),np.cos(x+z),np.sin(x+y)])
 if preload:v+=.65*np.array([np.sin(5*y+3*z),np.cos(5*x+3*z),np.sin(5*x+3*y)])
 u=proj(fft(v)); dt=.04; steps=50; records=[]
 for i in range(steps+1):
  if i%5==0:
   N=nonlinear(u); row={'t':i*dt,'E':norm(u)**2/2,'bands':[]}
   for K in [2,4,8]:
    a=u*(r<K/2); c=u*((r>=K/2)&(r<K)); l=a+c; h=u*(r>=K); X=norm(h); C=norm(c)
    source=nonlinear(l)*(r>=K); G=norm(source); J=inner(h,N); feed=inner(h,source)
    hr=inv(h); grad=np.array([inv(1j*k[j]*l) for j in range(3)])
    deform=-float(np.mean(np.sum(hr*np.sum(hr[:,None]*grad,axis=0),axis=0)))
    A=float(np.sum(np.sqrt(np.sum(abs(a)**2,axis=0)))); L=float(np.sum(r*np.sqrt(np.sum(abs(l)**2,axis=0))))
    Gcap=A*norm(r*c)+C*L; S=L/np.sqrt(2); D=norm(r*h)**2; sig=deform/X**2 if X>1e-14 else None
    row['bands'].append(dict(K=K,X=X,C=C,G=G,Gcap=Gcap,L=S,J=J,feed=feed,deform=deform,D=D,sigma=sig,defect=abs(J-feed-deform),rhs_energy=J-nu*D,cap_energy=X*Gcap+S*X**2-nu*D))
   records.append(row)
  if i==steps:break
  A=rhs(u);B=rhs(u+dt*A/2);C=rhs(u+dt*B/2);D=rhs(u+dt*C);u=proj(u+dt*(A+2*B+2*C+D)/6)
 return dict(n=n,nu=nu,dt=dt,T=steps*dt,preload=preload,records=records)
if __name__=='__main__':
 out=[]
 for case in [(24,.05,False),(24,.02,True),(32,.02,True)]:
  a=run(*case);out.append(a); (ROOT/'DRNAS_BLOCK_CLOSURE10_results.json').write_text(json.dumps(out,indent=2)); print(case,'done',flush=True)
