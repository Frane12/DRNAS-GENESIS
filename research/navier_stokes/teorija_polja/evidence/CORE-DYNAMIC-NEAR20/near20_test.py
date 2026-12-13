import numpy as np
from scipy import fft
import json,sys
n=int(sys.argv[1]) if len(sys.argv)>1 else 24
k=np.array(np.meshgrid(fft.fftfreq(n,1/n),fft.fftfreq(n,1/n),fft.rfftfreq(n,1/n),indexing='ij')); k2=np.sum(k*k,axis=0); rad=np.sqrt(k2); inv=np.divide(1,k2,out=np.zeros_like(k2),where=k2!=0); mask=np.max(abs(k),axis=0)<n/3
wt=np.ones(n//2+1);wt[1:-1]=2
F=lambda x:fft.rfftn(x,axes=(-3,-2,-1),workers=1)/n**3
I=lambda x:fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),workers=1)*n**3
ip=lambda a,b:float(np.sum((a.conj()*b).real*wt))
cross=lambda a,b:np.cross(a,b,axisa=0,axisb=0,axisc=0)
def proj(a):return (a-k*np.sum(k*a,axis=0)*inv)*mask
def N(a):return proj(F(cross(I(a),I(1j*cross(k,a)))))
x,y,z=np.meshgrid(*([np.arange(n)*2*np.pi/n]*3),indexing='ij'); zeros=np.zeros_like(x)
v=np.array([1.2*np.sin(3*y),zeros,1.6*np.cos(3*x+2*y)]);rng=np.random.default_rng(17)
for p in [(1,0,1),(2,1,1),(1,3,2),(4,1,2),(2,2,3),(1,1,0)]:
 p=np.array(p); a=rng.normal(size=3); a-=p*np.dot(p,a)/np.dot(p,p); a/=np.linalg.norm(a);v+=.03*a[:,None,None,None]*np.cos(p[0]*x+p[1]*y+p[2]*z+rng.uniform(0,2*np.pi))
v[2]-=.7*np.cos(3*x+5*y);u=proj(F(v)); W=np.clip((k2-16)/48,0,1); V=rad>=2; hi=u*(W>0);lo=u-hi;w=W-V/16;u=lo+np.sqrt(-ip(lo,w*lo)/ip(hi,w*hi))*hi;u/=np.sqrt(ip(u,u)/2)
Ks=[2,4,8] if n<40 else [2,4,8,16]
def diag(f,nu):
 nf=N(f); E=ip(f,f)/2; G=ip(f,k2*f); phys=I(f); s=np.sum(phys**2,axis=0); L3=np.mean(s**1.5)**(1/3); result=[]
 for K in Ks:
  V=rad>=K/2; W=np.clip((k2-K*K)/(3*K*K),0,1); B=ip(f,V*f)/2; H=ip(f,W*f)/2
  if B<1e-24:continue
  q=H/B; g=(W-q*V)*f; m=1-W-q*(1-V); J=ip(g,nf-nu*k2*f); A=ip(g,nf); D=nu*ip(g,k2*f); comp=-ip(m*f,nf)
  grad=np.stack([I(1j*k[j]*m*f) for j in range(3)],axis=0)
  gl3=np.mean(np.sum(grad**2,axis=(0,1))**1.5)**(1/3)
  stress=-np.mean(np.einsum('jixyz,jxyz,ixyz->xyz',grad,phys,phys)); bound=gl3*L3**2
  count=np.sum((rad<2*K)*wt); bern=count**(1/6)*np.sqrt(G)*L3**2
  result.append([K,E,B,H,q,J,A,D,comp,stress,bound,bern,G,L3,count])
 return result
out=[]
for name,alpha,sign,nu in [('weak',.1,1,.005),('base',1,1,.005),('strong',2,1,.005),('reverse',1,-1,.005),('viscous',1,1,.04)]:
 f=sign*alpha*u; dt=.01; T=.30; rows=[]
 def rhs(a):return N(a)-nu*k2*a
 for j in range(round(T/dt)+1):
  rows.append(diag(f,nu))
  if j==round(T/dt):break
  a=rhs(f);b=rhs(f+dt*a/2);c=rhs(f+dt*b/2);d=rhs(f+dt*c);f=proj(f+dt*(a+2*b+2*c+d)/6)
 for K in Ks:
  ar=np.array([r for rr in rows for r in rr if r[0]==K]);
  if len(ar)<2:continue
  integ=lambda y:float(np.trapz(y,dx=dt))
  Jpos=integ(np.maximum(ar[:,5],0)); Apos=integ(np.maximum(ar[:,6],0)); bound=integ(ar[:,10]); bern=integ(ar[:,11]); cost=nu*integ(ar[:,12]);
  out.append(dict(case=name,n=n,K=K,nu=nu,samples=len(ar),E0=ar[0,1],ET=ar[-1,1],q0=ar[0,4],qT=ar[-1,4],Jpos=Jpos,Apos=Apos,holder=bound,bernstein=bern,energy_loss=cost,energy_error=abs(ar[0,1]-ar[-1,1]-cost),max_comp_error=float(np.max(abs(ar[:,6]-ar[:,8]))),max_stress_error=float(np.max(abs(ar[:,6]-ar[:,9]))),min_holder_gap=float(np.min(ar[:,10]-abs(ar[:,6]))),min_bern_gap=float(np.min(ar[:,11]-ar[:,10])),min_D=float(np.min(ar[:,7])),max_critical_ratio=float(np.max(abs(ar[:,6])/(np.sqrt(K)*np.sqrt(2*ar[:,1])*ar[:,12])))))
 print(name,'done',flush=True)
open(f'/mnt/data/near20_n{n}.json','w').write(json.dumps(out,indent=2));print(json.dumps(out),flush=True)
