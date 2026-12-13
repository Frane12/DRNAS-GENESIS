import json, numpy as np
from pathlib import Path
from scipy.fft import fftn,ifftn

def run(n,dt,kind,T=1.,nu=.02):
 f=np.fft.fftfreq(n,1/n); k=np.array(np.meshgrid(f,f,f,indexing='ij')); q=(k*k).sum(0); r=np.sqrt(q); keep=(3*abs(k).max(0)<n)&(q>0); den=np.where(q>0,q,1)
 fft=lambda x:fftn(x,axes=(-3,-2,-1),norm='forward',workers=2)
 inv=lambda x:ifftn(x,axes=(-3,-2,-1),norm='forward',workers=2).real
 def proj(x):return (x-k*(k*x).sum(0)/den)*keep
 def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 def N(u):return proj(fft(cross(inv(u),inv(1j*cross(k,u)))))
 def rhs(u):return N(u)-nu*q*u
 def sq(x):return float(np.sum(abs(x)**2))
 def inn(a,b):return float(np.sum((a.conj()*b).real))
 def C2(mask):
  ns=k[:,mask].T/r[mask,None]; A=np.sum(ns[:,0]**4); B=np.sum(ns[:,0]**2*ns[:,1]**2); return float(max(0,len(ns)/3-min(A,(A+6*B)/3)))
 x,y,z=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij'); v=np.array([2*np.sin(y)-np.cos(y)*np.cos(4*z),np.cos(4*z),np.zeros_like(x)])+.03*np.array([np.sin(y+z),np.cos(x+z),np.sin(x+y)])
 if kind=='mixed':v+=.45*np.array([np.sin(5*y+3*z),np.cos(5*x+3*z),np.sin(5*x+3*y)])
 u=proj(fft(v)); out=[]; cuts=(2,4,8); C={K:[C2(keep&(r<K/2)),C2(keep&(r>=K/2)&(r<K))] for K in cuts}; steps=round(T/dt)
 for i in range(steps+1):
  if i%2==0 or i==steps:
   non=N(u); row=dict(t=i*dt,E=sq(u)/2,D=sq(r*u),bands=[])
   for K in cuts:
    a=u*(r<K/2); c=u*((r>=K/2)&(r<K)); h=u*(r>=K); hr=inv(h); X2=sq(h); J=inn(h,non); D=sq(r*h); geom=[]; ds=[]
    for w in (a,c):
     geom.append(-sum(float(np.mean(hr[j]*np.sum(hr*inv(1j*k[j]*w),axis=0))) for j in range(3))); ds.append(sq(r*w))
    source=inn(h,N(a+c)); row['bands'].append(dict(K=K,F=X2/2,J=J,D=D,geom=geom,ds=ds,source=source,defect=abs(J-source-sum(geom))))
   out.append(row)
  if i==steps:break
  A=rhs(u);B=rhs(u+dt*A/2);G=rhs(u+dt*B/2);D=rhs(u+dt*G);u=proj(u+dt*(A+2*B+2*G+D)/6)
 res=[]; t=np.array([a['t'] for a in out]); E=np.array([a['E'] for a in out]);
 for b,K in enumerate(cuts):
  rows=[a['bands'][b] for a in out]; F=np.array([a['F'] for a in rows]); geom=np.array([a['geom'] for a in rows]); ds=np.array([a['ds'] for a in rows]); J=np.array([a['J'] for a in rows]); D=np.array([a['D'] for a in rows]); start=int(np.flatnonzero(F>1e-14)[0]); sl=slice(start,None); tt=t[sl]; tau=tt[-1]-tt[0]; integ=lambda x:np.trapz(x[sl],tt,axis=0); sig=np.divide(geom,2*F[:,None],out=np.zeros_like(geom),where=F[:,None]>1e-14); V=nu*integ(ds); c2=np.array(C[K]); split=np.sqrt(c2*tau*V/nu).sum(); lump=np.sqrt(c2.sum()*tau*V.sum()/nu); caps=np.sqrt(ds*c2); ratio=np.divide(abs(sig),caps,out=np.zeros_like(sig),where=caps>1e-12); visc=nu*integ(np.divide(D,2*F,out=np.zeros_like(F),where=F>1e-14));
  res.append(dict(K=K,window=[float(tt[0]),float(tt[-1])],signed_geom=integ(sig).tolist(),V=V.tolist(),split_bound=float(split),lump_bound=float(lump),gamma=float(visc-integ(sig).sum()),max_point_ratio=float(ratio.max()),max_defect=max(a['defect'] for a in rows),flux=float(integ(J)),forward_flux=float(integ(np.array([a['bands'][b+1]['J'] for a in out]))) if b<2 else None,residual=abs(float(F[-1]-F[start])-float(integ(J-nu*D)))))
 return dict(n=n,dt=dt,nu=nu,kind=kind,summary=res,energy_loss=float(E[0]-E[-1]),energy_residual=abs(float(E[0]-E[-1])-nu*np.trapz([a['D'] for a in out],t)),records=out)
if __name__=='__main__':
 out=[]
 for args in [(24,.025,'perturbed'),(32,.025,'perturbed'),(24,.025,'mixed')]:
  a=run(*args);out.append(a);print(json.dumps({k:v for k,v in a.items() if k!='records'}),flush=True);Path(__file__).with_name('DRNAS_BLOCK_CLOSURE13_results.json').write_text(json.dumps(out,indent=2))
