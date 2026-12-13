import json,numpy as np
from scipy.fft import fftn,ifftn
from pathlib import Path

def run(n,kind,dt=.025,T=4,nu=.02):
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
    row['bands'].append(dict(K=K,X=X,G=G,raw=raw,high=high,projected=projected,high_ratio=ratio(high,raw),projection_ratio=ratio(projected,high),cancellation_ratio=ratio(G,projected),alignment=ratio(feed,X*G),lambda_ratio=ratio(nu*D-deform,nu*K*K*X*X),J=J,feed=feed,deform=deform,D=D,Dl=norm(r*l)**2,defect=abs(J-feed-deform),source_defect=norm(source-nonlinear(l)*(r>=K))))
   out.append(row)
  if i==steps:break
  A=rhs(u);B=rhs(u+dt*A/2);C=rhs(u+dt*B/2);D=rhs(u+dt*C);u=proj(u+dt*(A+2*B+2*C+D)/6)
 return dict(n=n,nu=nu,kind=kind,dt=dt,T=T,records=out)
def summary(c):
 t=np.array([r['t'] for r in c['records']]); nu=c['nu']; E=np.array([r['E'] for r in c['records']]); out=[]
 for b,K in enumerate((2,4,8)):
  rows=[r['bands'][b] for r in c['records']]; arr=lambda k:np.array([r[k] if r[k] is not None else np.nan for r in rows]); X=arr('X'); F=X**2/2; lam=arr('lambda_ratio')*nu*K*K; sig=arr('deform')/X**2; Dl=arr('Dl'); J=arr('J'); DD=arr('D'); cum=lambda x:np.r_[0,np.cumsum((x[1:]+x[:-1])*np.diff(t)/2)]; first=int(np.argmax(np.isfinite(lam))); assert np.isfinite(lam[first:]).all(); tt=t[first:]; clock=np.r_[0,np.cumsum(((.5*nu*K*K-lam[first:])[1:]+(.5*nu*K*K-lam[first:])[:-1])*np.diff(tt)/2)]; gap=clock-np.minimum.accumulate(clock); end=int(np.argmax(gap)); start=int(np.argmin(clock[:end+1]));
  f=np.fft.fftfreq(c['n'],1/c['n']); ks=np.array(np.meshgrid(f,f,f,indexing='ij')).reshape(3,-1).T; rr=np.linalg.norm(ks,axis=1); m=(rr>0)&(rr<K)&(3*abs(ks).max(1)<c['n']); ns=ks[m]/rr[m,None]; A=float(np.sum(ns[:,0]**4)); B=float(np.sum(ns[:,0]**2*ns[:,1]**2)); C2=max(0,len(ns)/3-min(A,(A+6*B)/3));
  V=nu*cum(Dl); bound=C2*(V[first+end]-V[first+start])/(2*nu**2*K*K); i=int(F.argmax()); left=i; right=i
  while left>0 and F[left-1]>=F[i]/2:left-=1
  while right<len(F)-1 and F[right+1]>=F[i]/2:right+=1
  sl=slice(left,right+1); integ=lambda x:float(np.trapz(x[sl],t[sl])); out.append(dict(K=K,peak_t=float(t[i]),peak_F=float(F[i]),left=float(t[left]),right=float(t[right]),closed=bool(left>0 and right<len(F)-1),gamma=integ(lam),geometry=integ(sig),min_lambda_ratio=float(np.nanmin(lam/(nu*K*K))),clock_debt=float(gap[end]),debt_window=[float(tt[start]),float(tt[end])],clock_bound=float(bound),max_strain_ratio=float(np.nanmax(abs(sig)/np.sqrt(C2*Dl))),cycle_residual=abs(float(F[right]-F[left])-integ(J-nu*DD)),max_defect=max(r['defect'] for r in rows)))
 return dict(n=c['n'],dt=c['dt'],nu=nu,kind=c['kind'],energy_loss=float(E[0]-E[-1]),bands=out)
if __name__=='__main__':
 out=[]
 for args in [(24,'perturbed',.025),(32,'perturbed',.025),(24,'perturbed',.0125),(24,'mixed',.025)]:
  c=run(*args); out.append(c); print(json.dumps(summary(c)),flush=True); Path(__file__).with_name('DRNAS_BLOCK_CLOSURE12_results.json').write_text(json.dumps({'summary':[summary(x) for x in out],'raw':out},indent=2))
