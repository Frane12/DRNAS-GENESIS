import json,numpy as np
from scipy.fft import fftn,ifftn
from pathlib import Path

def run(n,kind,dt=.01,T=.2,nu=.02):
 f=np.fft.fftfreq(n,1/n); k=np.array(np.meshgrid(f,f,f,indexing='ij')); q=(k*k).sum(0); r=np.sqrt(q); keep=(3*abs(k).max(0)<n)&(q>0); den=np.where(q>0,q,1); axes=(-3,-2,-1)
 fft=lambda x:fftn(x,axes=axes,norm='forward',workers=2)
 inv=lambda x:ifftn(x,axes=axes,norm='forward',workers=2).real
 def proj(x):return (x-k*(k*x).sum(0)/den)*keep
 def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 def nonlinear(u):return proj(fft(cross(inv(u),inv(1j*cross(k,u)))))
 def rhs(u):return nonlinear(u)-nu*q*u
 def norm(a):return float(np.sqrt(np.sum(abs(a)**2)))
 def inner(a,b):return float(np.vdot(a,b).real)
 def adv(v,w):
  vr=inv(v); return -fft(sum(vr[j]*inv(1j*k[j]*w) for j in range(3)))
 x,y,z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij')
 if kind=='mixed':
  v=np.array([np.sin(y),np.zeros_like(x),3*np.sin(x)])+.2*np.array([np.sin(y+z),np.cos(x+z),np.sin(x+y)])+.65*np.array([np.sin(5*y+3*z),np.cos(5*x+3*z),np.sin(5*x+3*y)])
 else:
  v=np.array([2*np.sin(y)-np.cos(y)*np.cos(4*z),np.cos(4*z),np.zeros_like(x)])
  if kind=='perturbed': v+=.03*np.array([np.sin(y+z),np.cos(x+z),np.sin(x+y)])
 u=proj(fft(v)); steps=round(T/dt); out=[]
 for i in range(steps+1):
  if i%max(1,round(.05/dt))==0 or i==steps:
   N=nonlinear(u); row={'t':i*dt,'E':norm(u)**2/2,'bands':[]}
   for K in (2,4,8):
    a=u*(r<K/2); c=u*((r>=K/2)&(r<K)); l=a+c; h=u*(r>=K); X=norm(h)
    terms=[adv(a,c),adv(c,a),adv(c,c)]; raw=sum(map(norm,terms)); hi=[t*(r>=K)*keep for t in terms]; high=sum(map(norm,hi)); pro=[proj(t) for t in hi]; projected=sum(map(norm,pro)); source=sum(pro); G=norm(source); feed=inner(h,source); J=inner(h,N); deform=inner(h,adv(h,l)); D=norm(r*h)**2
    ratio=lambda a,b: a/b if b>1e-12 else None
    row['bands'].append(dict(K=K,X=X,G=G,raw=raw,high=high,projected=projected,high_ratio=ratio(high,raw),projection_ratio=ratio(projected,high),cancellation_ratio=ratio(G,projected),alignment=ratio(feed,X*G),lambda_ratio=ratio(nu*D-deform,nu*K*K*X*X),J=J,feed=feed,deform=deform,D=D,defect=abs(J-feed-deform),source_defect=norm(source-nonlinear(l)*(r>=K))))
   out.append(row)
  if i==steps:break
  A=rhs(u);B=rhs(u+dt*A/2);C=rhs(u+dt*B/2);D=rhs(u+dt*C);u=proj(u+dt*(A+2*B+2*C+D)/6)
 return dict(n=n,nu=nu,kind=kind,dt=dt,T=T,records=out)
if __name__=='__main__':
 cases=[(24,'mixed',.01),(24,'exact',.01),(32,'perturbed',.01),(32,'perturbed',.005)]
 out=[]
 for case in cases:
  out.append(run(*case)); Path(__file__).with_name('DRNAS_BLOCK_CLOSURE11_results.json').write_text(json.dumps(out,indent=2)); print(case,'done',flush=True)
