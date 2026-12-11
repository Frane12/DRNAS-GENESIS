import numpy as np,sys,json
from scipy.fft import fftn,ifftn
from scipy.special import spherical_jn
from pathlib import Path
N=int(sys.argv[1]);dt=float(sys.argv[2]);case=sys.argv[3];nu=.03;T=.5
k=np.array(np.meshgrid(*([np.fft.fftfreq(N,1/N)]*3),indexing='ij'));k2=np.sum(k*k,axis=0);ik2=np.divide(1.,k2,out=np.zeros_like(k2),where=k2!=0);mask=np.all(abs(k)<N/3,axis=0)
def fft(x):return fftn(x,axes=(-3,-2,-1),workers=2)
def ifft(x):return ifftn(x,axes=(-3,-2,-1),workers=2).real
rng=np.random.default_rng(413);U=np.zeros((3,N,N,N),complex)
for i in range(-3,4):
 for j in range(-3,4):
  for l in range(-3,4):
   kk=np.array([i,j,l]);norm=np.linalg.norm(kk)
   if norm==0 or norm>3.1 or tuple(kk)<(0,0,0):continue
   v=rng.normal(size=3)+1j*rng.normal(size=3);v-=kk*np.dot(kk,v)/norm**2;v*=np.exp(-.4*norm**2);U[:,i%N,j%N,l%N]=v;U[:,-i%N,-j%N,-l%N]=v.conj()
if case=='tg':
 x,y,z=np.meshgrid(*(np.arange(N)*2*np.pi/N,)*3,indexing='ij');base=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),0*x]);U*=.25/np.sqrt(np.sum(abs(U)**2));U+=fft(base)/N**3
U*=N**3/np.sqrt(np.sum(abs(U)**2));U*=mask

def rhs(U,full=False):
 u=ifft(U);A=ifft(1j*U[:,None]*k[None,:]);advh=fft(np.einsum('ijxyz,jxyz->ixyz',A,u))*mask;long=k*(np.sum(k*advh,axis=0)*ik2);d=-advh+long-nu*k2*U
 return (d,u,A) if full else d
R=np.array([.15,.3,.6,1.2]);ij=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)];mult=np.array([(int(i==j)/3-k[i]*k[j]*ik2) for i,j in ij]);mult[:,0,0,0]=0
weights=np.array([1,1,1,2,2,2])[:,None,None,None]
def norm(a):return float(np.sqrt(np.mean(np.sum(weights*a*a,axis=0))))
def dot(a,b):return float(np.mean(np.sum(weights*a*b,axis=0)))
def tp(A,B):return np.einsum('ijxyz,jixyz->xyz',A,B)
def calc(U,t):
 d,u,A=rhs(U,True);gh=fft(tp(A,A))*mask;gh[0,0,0]=0;g=ifft(gh);dg=ifft(1j*k*gh);At=ifft(1j*d[:,None]*k[None,:]);gt=fft(2*tp(A,At))*mask;gt[0,0,0]=0
 H=ifft(-k[:,None]*k[None,:]*ik2*gh);A2=np.einsum('ijxyz,jkxyz->ikxyz',A,A);lapA=ifft(-k2*1j*U[:,None]*k[None,:]);src=[-2*tp(A,A2),-2*tp(A,H),2*nu*tp(A,lapA)];sh=[fft(s)*mask for s in src];adv=fft(np.sum(u*dg,axis=0))*mask
 res=gt+adv-sum(sh);res[0,0,0]=0
 result={'t':t,'E':float(.5*np.sum(abs(U)**2)/N**6),'div':float(np.sqrt(np.sum(abs(np.sum(k*U,axis=0))**2))/N**3),'g_source_rel_res':float(np.linalg.norm(res)/np.linalg.norm(gt+adv)),'R':[]};hf=ifft(mult*gh);hg=ifft(np.array([-k[i]*k[j]+int(i==j)*k2/3 for i,j in ij])*gh)
 for r in R:
  z=r*np.sqrt(k2);f=1-np.divide(3*spherical_jn(1,z),z,out=np.ones_like(z),where=z!=0);h=ifft(mult*f*gh);parts=[ifft(mult*f*s) for s in sh];advection=sum(u[j]*ifft(1j*k[j]*mult*f*gh) for j in range(3));transport=advection-ifft(mult*f*adv);material=ifft(mult*f*gt)+advection;resid=material-sum(parts)-transport
  result['R'].append({'r':float(r),'h_rms':norm(h),'full_rms':norm(hf),'fraction':norm(h)/norm(hf),'asym_rel':norm(h-r*r/10*hg)/norm(h),'growth_terms':[dot(h,p) for p in parts+[transport]],'growth_actual':dot(h,material),'res_rel':norm(resid)/norm(material)})
 return result
out=Path(__file__).parent;hist=[];steps=round(T/dt)
for j in range(steps+1):
 if j in (0,steps//2,steps):hist.append(calc(U,j*dt));print(case,N,j*dt,hist[-1]['E'],flush=True)
 if j==steps:break
 a=rhs(U);b=rhs(U+dt*a/2);c=rhs(U+dt*b/2);d=rhs(U+dt*c);U+=dt*(a+2*b+2*c+d)/6
(out/f'{case}_{N}_{dt}.json').write_text(json.dumps(hist,indent=2))
