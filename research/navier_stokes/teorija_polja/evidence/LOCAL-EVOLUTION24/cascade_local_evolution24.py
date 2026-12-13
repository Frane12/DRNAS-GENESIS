import numpy as np,json
from scipy.fft import fftn,ifftn
from pathlib import Path

def run(n,amp,nu,steps,T=.06):
 def grid(N):
  k=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(N)*N)]*3,indexing='ij')); q=np.sum(k*k,axis=0);return k,q,np.divide(1.,q,out=np.zeros_like(q),where=q>0)
 k,q,iv=grid(n);mask=np.max(abs(k),axis=0)<n/3
 fft=lambda x:fftn(x,axes=(-3,-2,-1),norm='forward');ift=lambda x:ifftn(x,axes=(-3,-2,-1),norm='forward').real
 proj=lambda a:(a-k*np.sum(k*a,axis=0)*iv)*mask
 def rhs(a):
  u=ift(a);return -proj(fft(sum(u[i]*ift(1j*k[i]*a) for i in range(3))))-nu*q*a
 a=np.zeros((3,n,n,n),complex);rng=np.random.default_rng(42)
 for i in range(-4,5):
  for j in range(-4,5):
   for l in range(-4,5):
    z=np.array([i,j,l]);s=z@z
    if 0<s<=16 and (i,j,l)>(0,0,0):
     v=rng.normal(size=3)+1j*rng.normal(size=3);v-=z*(z@v)/s;a[(slice(None),)+tuple(z%n)]=v;a[(slice(None),)+tuple(-z%n)]=v.conj()
 a=proj(a*amp/np.sqrt(np.sum(abs(a)**2)))
 N=2*n;k2,q2,iv2=grid(N);ix=np.arange(-n//2,n//2)
 def pad(v):
  w=np.zeros(v.shape[:-3]+(N,N,N),complex);w[...,ix[:,None,None]%N,ix[None,:,None]%N,ix[None,None,:]%N]=v[...,ix[:,None,None]%n,ix[None,:,None]%n,ix[None,None,:]%n];return w
 X=np.array(np.meshgrid(*[np.fft.fftfreq(N)*2*np.pi]*3,indexing='ij'));rr=np.sum(X*X,axis=0);phase=np.exp(1j*np.einsum('i,ixyz->xyz',np.array([1.2,2.1,3.]),k2));dv=(2*np.pi/N)**3
 windows=[]
 for r in [.65,1.3,2.6]:
  s=np.maximum(1-rr/r**2,0);windows.append((r,s**5,-10*X*s**4/r**2,-30*s**4/r**2+80*rr*s**3/r**4))
 dt=T/steps;out=[]
 for it in range(steps+1):
  f=rhs(a)
  if it%max(1,steps//8)==0:
   ap=pad(a)*phase;fp=pad(f)*phase;u=ift(ap);ut=ift(fp);grad=lambda v:np.array([ift(1j*k2[j]*v) for j in range(3)]).swapaxes(0,1);A=grad(ap);At=grad(fp)
   adv=np.einsum('jxyz,ijxyz->ixyz',u,A);ph=1j*np.sum(k2*fft(adv),axis=0)*iv2;p=ift(ph);pg=ift(1j*k2*ph);H=np.array([ift(-k2[j]*k2*ph) for j in range(3)]);res=ut+adv+pg-nu*ift(-q2*ap)
   ah=.5*np.sum(A*A,axis=(0,1));stretch=-np.sum(A*np.einsum('ikxyz,kjxyz->ijxyz',A,A),axis=(0,1));pressure=-np.sum(A*H,axis=(0,1));grad2=np.zeros_like(q2)
   for j in range(3):grad2+=np.sum(grad(1j*k2[j]*ap)**2,axis=(0,1))
   resA=np.sum(A*grad(fft(res)),axis=(0,1))
   for r,phi,gp,lp in windows:
    I=lambda x:float(dv*np.sum(x));b=np.sum(phi*u,axis=(1,2,3))/phi.sum();w=u-b[:,None,None,None];e=.5*np.sum(w*w,axis=0);E=I(phi*e);G=I(phi*ah);ug=np.sum(u*gp,axis=0)
    ee=[I(e*ug),I(p*np.sum(w*gp,axis=0)),nu*I(e*lp),-2*nu*G,I(phi*np.sum(w*res,axis=0))];ed=I(phi*np.sum(w*ut,axis=0))
    gg=[I(ah*ug),I(phi*stretch),I(phi*pressure),nu*I(ah*lp),-nu*I(phi*grad2),I(phi*resA)];gd=I(phi*np.sum(A*At,axis=(0,1)))
    out.append(dict(t=it*dt,r=r,E=E,G=G,A=E/(nu**2*r),energy_terms=ee,gradient_terms=gg,Edot=ed,Gdot=gd,Edef=ed-sum(ee),Gdef=gd-sum(gg),pressure_boundary=I(np.einsum('ixyz,ijxyz,jxyz->xyz',gp,A,pg))))
  if it<steps:
   g=rhs(a+dt*f/2);h=rhs(a+dt*g/2);j=rhs(a+dt*h);a=proj(a+dt*(f+2*g+2*h+j)/6)
 summaries=[]
 for r,_,_,_ in windows:
  rows=[x for x in out if x['r']==r];t=[x['t'] for x in rows];inte=lambda key:np.trapezoid([x[key] for x in rows],t,axis=0);summaries.append(dict(r=r,A0=rows[0]['A'],A1=rows[-1]['A'],d_partial=2*inte('G')/(nu*r),E0=rows[0]['E'],E1=rows[-1]['E'],G0=rows[0]['G'],G1=rows[-1]['G'],energy_terms=inte('energy_terms').tolist(),gradient_terms=inte('gradient_terms').tolist(),Edef=max(abs(x['Edef']) for x in rows),Gdef=max(abs(x['Gdef']) for x in rows),pressure_def=max(abs(x['gradient_terms'][2]-x['pressure_boundary']) for x in rows),Eint_def=rows[-1]['E']-rows[0]['E']-inte('Edot'),Gint_def=rows[-1]['G']-rows[0]['G']-inte('Gdot')))
 return dict(n=n,amp=amp,nu=nu,steps=steps,T=T,summary=summaries,samples=out)
if __name__=='__main__':
 out=[]
 for args in [(24,6,.4,16),(32,6,.4,16),(32,6,.4,32),(24,12,.2,32)]:
  r=run(*args);out.append(r);print(json.dumps({k:v for k,v in r.items() if k!='samples'}),flush=True);Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
