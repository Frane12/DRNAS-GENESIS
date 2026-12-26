"""Diagnostic continuum reconstruction of FP32 staggered MAC fields.
Exactly align velocity Fourier phases, retain K=floor(N/3)-1, Leray-project
onto continuous divergence-free fields, pad >4K. Original MAC results in native.json.
No new physical simulation. Local sharp masks are spatial quadrature, not interval certificates."""
import json,sys,zipfile,hashlib
from pathlib import Path
import numpy as np
from scipy import fft
def mean(x):return float(np.mean(x))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
def setup(n,pad=None):
 K=n//3-1;h=2*np.pi/n;k=fft.fftfreq(n)*n; x=fft.rfftfreq(n)*n
 ks=[x[None,None,:],k[None,:,None],k[:,None,None]]; k2=sum(q*q for q in ks)
 mask=(abs(ks[0])<=K)&(abs(ks[1])<=K)&(abs(ks[2])<=K)
 weight=np.where((x==0)|(x==n/2),1.,2.)/n**6
 # even fast pad >4K for exact polynomial degree-four quadrature
 N=fft.next_fast_len(4*K+2) if pad is None else pad
 while N%2:N=fft.next_fast_len(N+1)
 assert N>4*K
 pk=fft.fftfreq(N)*N;px=fft.rfftfreq(N)*N
 pks=[px[None,None,:],pk[None,:,None],pk[:,None,None]];p2=sum(q*q for q in pks)
 return K,h,ks,k2,mask,weight,N,pks,p2
def reconstruct(raw,s):
 K,h,ks,k2,mask,w,N,pks,p2=s;n=raw.shape[-1]
 hh=np.stack([fft.rfftn(raw[i].astype(float),workers=2) for i in range(3)])
 e=.5*np.sum(abs(hh)**2,axis=0)*w
 lam=sum(4*np.sin(q*h/2)**2/h**2 for q in ks)
 lost=[float(np.sum(e[~mask]*lam[~mask]**j)/np.sum(e*lam**j)) for j in (0,1,2)]
 hh*=mask
 for i in range(3):hh[i]*=np.exp(-.5j*h*ks[i])
 kdot=sum(ks[i]*hh[i] for i in range(3))
 norm=float(np.sum(np.sum(abs(hh)**2,axis=0)*w))
 q=np.divide(kdot,k2,out=kdot,where=k2!=0);q[0,0,0]=0
 removed=float(np.sum(k2*abs(q)**2*w)/norm)
 for i in range(3):hh[i]-=ks[i]*q
 return hh,lost,removed
def read(z,fn,n):return np.frombuffer(z.read(fn),dtype='<f4').reshape(4,n,n,n)
def cell_center(raw,nu):
 n=raw.shape[-1]; h=2*np.pi/n
 u=[.5*(raw[i].astype(float)+np.roll(raw[i].astype(float),1,2-i)) for i in range(3)]
 def d(a,i):return (np.roll(a,-1,2-i)-np.roll(a,1,2-i))/(2*h)
 om=[d(u[(i+2)%3],(i+1)%3)-d(u[(i+1)%3],(i+2)%3) for i in range(3)]
 E=mean(dot(u,u))/2;r2=dot(om,om);Z=mean(r2)/2;L=cross(u,om);chi=dot(L,L)-Z*r2
 mask=chi>0
 return dict(E_center=E,Z_center=Z,S_B_center=mean(np.maximum(chi,0))/Z**2,B_volume_center=mean(mask),E_B_center=mean(np.where(mask,dot(u,u)/2,0)))
def audit(hh,prev,s,nu,t):
 K,h,ks,k2,mask,w0,N,pks,p2=s;n=hh.shape[1]
 def inv(a):return fft.irfftn(a,s=(N,N,N),workers=2)
 def real(q):
  p=np.zeros((N,N,N//2+1),complex)
  for a,A in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(N-K,N))]:
   for b,B in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(N-K,N))]:
    p[A,B,:K+1]=q[a,b,:K+1]*(N/n)**3
  return inv(p)
 def curl(i):return 1j*(ks[(i+1)%3]*hh[(i+2)%3]-ks[(i+2)%3]*hh[(i+1)%3])
 u=[real(hh[i]) for i in range(3)]
 om=[real(curl(i)) for i in range(3)]
 c=[real(k2*hh[i]) for i in range(3)]
 e=dot(u,u)/2;r2=dot(om,om);E=mean(e);Z=mean(r2)/2;D=nu*mean(dot(c,c))
 L=cross(u,om);l2=dot(L,L);P=mean(dot(L,c));H=P-D;mu=Z/E
 ww=[c[i]-mu*u[i] for i in range(3)]
 hden=dot(L,ww)-nu*dot(ww,ww)
 q=np.divide(l2,Z*r2,out=np.zeros_like(r2),where=r2>0);Bmask=q>1.
 chi=l2-Z*r2;stock=mean(np.maximum(chi,0))/Z**2
 HB=mean(np.where(Bmask,hden,0));d0=2*nu*Z**2/E
 assert abs(mean(hden)-d0-H)<1e-8*(1+abs(H))
 signed=dict(H_B=HB,C_B=HB-d0,JB_rate=max(HB,0)**2/Z**3,
             S_B=stock,S_B_half=mean(np.maximum(l2-.5*Z*r2,0))/Z**2,S_B_double=mean(np.maximum(l2-2*Z*r2,0))/Z**2,
             volume_B=mean(Bmask),E_B=mean(np.where(Bmask,e,0)))
 prior=None
 if prev is not None:
  old,st=prev; zlag=t-st
  ah=old*np.exp(-nu*zlag*k2)
  aa=[real(ah[i]) for i in range(3)]
  LA=cross(aa,om);LB=[L[i]-LA[i] for i in range(3)]
  hist=mean(np.where(Bmask,dot(LA,LA)-Z*r2,0))/Z**2
  impulse=mean(np.where(Bmask,dot(LB,LB),0))/Z**2
  crossstock=mean(np.where(Bmask,2*dot(LA,LB),0))/Z**2
  ph=mean(np.where(Bmask,dot(LA,ww),0));pr=mean(np.where(Bmask,dot(LB,ww),0));vis=-nu*mean(np.where(Bmask,dot(ww,ww),0))
  assert abs(hist+impulse+crossstock-stock)<1e-10
  assert abs(ph+pr+vis-HB)<1e-8
  prior=dict(start=st,lag=zlag,historical_stock=hist,recent_stock=impulse,interference_stock=crossstock,H_historical=ph,H_recent=pr,H_viscous=vis)
  del ah,aa,LA,LB
 del ww,hden
 # True continuum pressure from full nonlinear reconstruction, not stored discrete p.
 kl=np.zeros_like(p2,dtype=complex)
 for j in range(3):kl+=pks[j]*fft.rfftn(L[j],workers=2)
 kl=np.divide(kl,p2,out=kl,where=p2!=0);kl[0,0,0]=0
 del L,l2
 stretch=[np.zeros_like(e) for j in range(3)];diss=np.zeros_like(e);gp=[]
 for j in range(3):
  ge=np.zeros_like(e)
  for i in range(3):
   v=real(1j*ks[j]*hh[i]);diss+=nu*v*v;stretch[i]+=om[j]*v;ge+=u[i]*v
  gp.append(inv(pks[j]*kl)-ge)
 del kl
 pwork=-dot(u,gp);heat=-nu*dot(u,c);diff=heat+diss
 assert abs(mean(pwork))<1e-8*(1+abs(P))
 assert abs(mean(diff))<1e-8*(1+abs(D))
 assert abs(mean(diss)-2*nu*Z)<1e-8*(1+Z)
 alpha=np.divide(dot(u,om),r2,out=np.zeros_like(r2),where=r2>0)
 q_p=np.zeros_like(q);q_geo=np.zeros_like(q);q_vis=np.zeros_like(q);om_dot=np.zeros_like(q)
 for i in range(3):
  vp=u[i]-alpha*om[i];heatoma=real(-nu*k2*curl(i))
  q_p+=-2*vp*gp[i]/Z;q_geo+=-2*alpha*vp*stretch[i]/Z
  q_vis+=2*(-nu*vp*c[i]-alpha*vp*heatoma)/Z
  om_dot+=om[i]*(stretch[i]+heatoma)
  del vp,heatoma
 q_norm=-q*H/Z;qdot=q_p+q_geo+q_vis+q_norm
 chidot=Z*r2*qdot+(q-1)*(H*r2+2*Z*om_dot)
 SBprime=mean(np.where(Bmask,chidot,0))/Z**2-2*H*stock/Z
 local=[]
 for eps in (.1,.05):
  x=np.clip((q-1)/eps,0,1);W=x*x*(3-2*x);Wp=np.where((x>0)&(x<1),6*x*(1-x)/eps,0)
  dp=mean(W*pwork);dv=mean(W*diff);dd=mean(W*diss);gate=mean(e*Wp*qdot)
  local.append(dict(eps=eps,pressure_work=dp,viscous_diffusion=dv,dissipation=dd,gate=gate,E_Bprime=dp+dv-dd+gate))
 return dict(pad=N,K=K,E=E,Z=Z,P=P,D=D,H=H,d0=d0,SBprime=SBprime,**signed,mean_e_B=signed['E_B']/signed['volume_B'] if signed['volume_B'] else 0,diss_B=mean(np.where(Bmask,diss,0)),diss_total=2*nu*Z,local=local,prior=prior)
assets=json.load(open('native.json'))
# strongest 160 then matched asymmetric, Taylor-Green, 12 vortices
assets.sort(key=lambda x: (0 if int(x['params']['N'])==160 else 1 if x['params']['scene']=='5' else 2 if x['params']['scene']=='4' else 3,int(x['params']['N'])))
for x in assets:
 p=Path(x['asset']['name']);n=int(x['params']['N']);nu=float(x['params']['nu'])
 out=p.stem+'-reconstruction.json'
 if Path(out).exists():continue
 s=setup(n); prev=None; rows=[]
 with zipfile.ZipFile(p) as z:
  for f in x['field_results']:
   raw=read(z,f['field'],n); center=cell_center(raw,nu);hh,lost,removed=reconstruct(raw,s);del raw
   v=audit(hh,prev,s,nu,f['t']);prev=(hh,f['t'])
   row=dict(k=f['k'],t=f['t'],field=f['field'],native_flag=f['flag'],discarded_E_Z_D_MAC_fractions=lost,realignment_projection_E_fraction=removed,center=center,**v)
   rows.append(row)
   print(n,nu,round(f['t'],5),'S',round(v['S_B'],6),'Sdot',round(v['SBprime'],6),'H_B',round(v['H_B'],6),'E_B',round(v['E_B'],6),'D_B',round(v['diss_B'],6),'lostD',round(lost[2],6),flush=True)
 Path(out).write_text(json.dumps(dict(asset=x['asset'],params=x['params'],rows=rows),indent=2))
