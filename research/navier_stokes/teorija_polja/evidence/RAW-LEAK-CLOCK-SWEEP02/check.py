import numpy as np,json
from scipy.fft import rfftn,irfftn,fftfreq,rfftfreq
from scipy.optimize import brentq
from pathlib import Path

def run(n,dt,nu,sign,T=.24):
 k=np.array(np.broadcast_arrays(np.rint(fftfreq(n,1/n))[:,None,None],np.rint(fftfreq(n,1/n))[None,:,None],np.rint(rfftfreq(n,1/n))[None,None,:]));r2=np.sum(k*k,axis=0);r=np.sqrt(r2);safe=np.where(r2>0,r2,1);mask=np.all(3*np.abs(k)<n,axis=0)&(r2>0);edge=np.max(np.abs(k),axis=0)>=n/4
 wt=np.ones(n//2+1);wt[1:-1]=2
 def fft(a):return rfftn(a,axes=(-3,-2,-1),norm='forward',workers=1)
 def phys(a):return irfftn(a,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=1)
 def cross(a,b):return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))
 def proj(a):return (a-k*np.sum(k*a,axis=0)/safe)*mask
 def nl(a):return proj(fft(cross(phys(a),phys(1j*cross(k,a)))))
 def rhs(a):return nl(a)-nu*r2*a
 def inn(a,b,w=1):return float(np.sum(np.real(np.conj(a)*b)*w*wt))
 a=np.array([1.,-.7,.4])[:,None,None,None];b=np.array([.3,1.,-.5])[:,None,None,None];phase=np.exp(-1j*(.45*k[0]+.3*k[1]-.2*k[2]));u=proj(1j*cross(k,(a*np.exp(-r2/8)+b*np.exp(-r2/6)*phase)*(r2<=16)));u*=sign/np.sqrt(.5*inn(u,u));h=.2*.5*inn(u,u,r)
 s=2.;V=np.clip((r2/s**2-1)/3,0,1)-np.clip((4*r2/s**2-1)/3,0,1)/16;Lraw=(15/16-V)*(r>=s/4);R=(r2-19*s*s/16)*V;lam=19*nu*s*s/8;rows=[]
 def diag(t,u):
  N=nl(u);du=N-nu*r2*u;dens=.5*np.sum(abs(u)**2,axis=0)*wt;E=dens.sum();C=(r*dens).sum();Z=(r2*dens).sum();B=(r2*r*dens).sum();pal=(r2*r2*dens).sum();K=brentq(lambda K:np.sum(r*dens*r2/(r2+K*K))-h,1e-8,1e5);w=r2/(r2+K*K);L=np.sum(2*w*(1-w)*r*dens);BH=np.sum(r2*r*w*dens);PH=inn(u,N,r*w);gamma=2*nu*Z/E;source=PH/L;absorb=2*nu*BH/L;F=source-absorb-gamma
  b0=u*(r>=s/4);c=b0*(r<18*s/5);high=b0-c;buf=b0*((r>=8*s/5)&(r<18*s/5));Nb=nl(b0);Nc=nl(c);g=Nb-Nc;f=du-g;J=inn(u,N,V);Ja=J-inn(b0,Nb,V);Jc=inn(c,Nc,V);JH=inn(b0,Nb,V)-Jc;d=nu*inn(high+buf,high+buf,R);D=d-JH;Rlow=inn(u*(r<8*s/5),u*(r<8*s/5),R);Zraw=.5*inn(u,u,V);Araw=.5*inn(u,u,Lraw);I=inn(u,f,Lraw);Fraw=Ja+Jc-nu*Rlow-D;z=Zraw/E;ad=Araw/E;zd=Fraw/E-(lam-gamma)*z;add=(I-JH)/E+gamma*ad
  rows.append(dict(t=t,E=E,C=C,K=K,Q=K*E,F=F,source=source,absorb=absorb,gamma=gamma,theta=2*(C-h)/(K*E),tailB=np.sum(r2*r*dens*edge)/B,tailQ=np.sum(r2*r2*dens*edge)/pal,nonlinear_energy=inn(u,N),Bsplit=B-BH-K*K*h,D=D,z=z,a=ad,zd=zd,ad=add,raw_err=inn(u,du,V)+lam*Zraw-Fraw,donor_err=inn(u,du,Lraw)-(I-JH),transfer_err=JH+inn(u,g,Lraw)))
 diag(0,u);steps=round(T/dt)
 for i in range(steps):
  p=rhs(u);q=rhs(u+dt*p/2);rr=rhs(u+dt*q/2);ss=rhs(u+dt*rr);u=proj(u+dt*(p+2*q+2*rr+ss)/6)
  if (i+1)%round(.01/dt)==0:diag((i+1)*dt,u)
 t=[x['t'] for x in rows];integ=lambda key:float(np.trapezoid([x[key] for x in rows],t));first,last=rows[0],rows[-1];mn=lambda key:min(x[key] for x in rows);mx=lambda key:max(x[key] for x in rows);err=lambda key:max(abs(x[key]) for x in rows)
 out=dict(n=n,dt=dt,nu=nu,sign=sign,T=T,h=h,Eend=last['E'],Cend=last['C'],K0=first['K'],Kend=last['K'],Qratio=last['Q']/first['Q'],maxQratio=mx('Q')/first['Q'],minF=mn('F'),maxF=mx('F'),Fend=last['F'],source_int=integ('source'),absorb_int=integ('absorb'),leak_int=integ('gamma'),logQ=np.log(last['Q']/first['Q']),clock_err=integ('F')-np.log(last['Q']/first['Q']),energy_err=integ('gamma')+np.log(last['E']/first['E']),zerr=integ('zd')-(last['z']-first['z']),aerr=integ('ad')-(last['a']-first['a']),minD=mn('D'),maxTailB=mx('tailB'),maxTailQ=mx('tailQ'),maxTheta=mx('theta'),maxRawErr=err('raw_err'),maxDonorErr=err('donor_err'),maxTransferErr=err('transfer_err'),maxNLenergy=err('nonlinear_energy'),maxBsplit=err('Bsplit'))
 print(json.dumps(out),flush=True);return dict(summary=out,rows=rows)
if __name__=='__main__':
 results=[]
 for args in [(24,.005,.001,1),(32,.005,.001,1),(32,.0025,.001,1),(48,.005,.001,1),(32,.005,.02,1),(32,.005,.001,-1),(32,.005,.08,1,.6),(48,.005,.02,1,.6)]:
  results.append(run(*args));Path('drnas_clock_results.json').write_text(json.dumps(results,indent=2))
