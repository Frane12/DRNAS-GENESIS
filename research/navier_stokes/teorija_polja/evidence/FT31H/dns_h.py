import json,sys,time,os
from pathlib import Path
import numpy as np
import scipy.fft as fft
ROOT=Path(__file__).parent
C=json.loads((ROOT/'candidate.json').read_text());A=C['A'];nu=C['nu']

def run(n,dt,H,pert,output):
 start=time.time();dx=2*np.pi/n;x=np.arange(n)*dx;X,Y,Z=np.meshgrid(x,x,x,indexing='ij',sparse=True)
 f=fft.fftfreq(n,1/n);fz=fft.rfftfreq(n,1/n);K=np.array(np.meshgrid(f,f,fz,indexing='ij'));k2=np.sum(K*K,axis=0);ik2=np.divide(1.,k2,out=np.zeros_like(k2),where=k2>0);mask=np.max(np.abs(K),axis=0)<n/3
 weights=np.ones(len(fz));weights[1:-1]=2
 def F(a):return fft.rfftn(a,axes=(-3,-2,-1),workers=3)
 def inv(a):return fft.irfftn(a,s=(n,n,n),axes=(-3,-2,-1),workers=3)
 def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 def curl(a):return 1j*cross(K,a)
 def proj(a):return (a-K*np.sum(K*a,axis=0)*ik2)*mask
 def ip(a,b):return float(np.sum((a.conj()*b).real*weights)/n**6)
 V=proj(F(np.stack(np.broadcast_arrays(A*np.sin(Y)+0*Z,0*X+0*Y+0*Z,sum(c['b']*np.cos(c['k']*X+c['a']*np.sin(Y)) for c in C['components'])))))
 if pert:
  W=proj(F(np.stack(np.broadcast_arrays(np.sin(Z)+0*X+0*Y,np.sin(X)+0*Y+0*Z,np.sin(Y)+0*X+0*Z))))
  V=proj(V+pert*np.sqrt(ip(V,V)/ip(W,W))*W)
 def nl(v):return proj(F(cross(inv(v),inv(curl(v)))))
 def rhs(v):return nl(v)-nu*k2*v
 def diag(v,t):
  w=curl(v);U=ip(v,v);G=ip(w,w);P=ip(k2*v,k2*v);Kc=G/U;xx=k2*v-Kc*v;D=ip(xx,xx);N=nl(v);N2=ip(N,N);I=ip(xx,N);Hc=ip(v,w);y=w-Hc/U*v;ZZ=ip(y,y);Cxy=ip(xx,y);DH=ip(xx-Cxy/ZZ*y,xx-Cxy/ZZ*y) if ZZ>1e-25 else D;eta=DH/D if D>1e-25 else 0;c=I/np.sqrt(D*N2) if D*N2>1e-25 else 0
  Q=max(0.,max(c,0.)**2*N2/G/(2*nu)-2*nu*Kc);Qgeom=max(0.,eta*N2/G/(2*nu)-2*nu*Kc);e=np.sum(abs(v)**2,axis=0)*weights
  Gdot=2*(I-nu*P);Gbands=[float(np.sum(k2*e*(np.abs(K[0])==k))/n**6) for k in [0,1,3,4,7]]
  kh2=K[0]**2+K[1]**2
  Gh=float(np.sum(kh2*e)/n**6);Gz=float(np.sum(K[2]**2*e)/n**6);Gwh=float(np.sum(kh2*abs(v[2])**2*weights)/n**6)
  ux=inv(1j*K[0]*v[0]);vy=inv(1j*K[1]*v[1]);sxy=.5*(inv(1j*K[1]*v[0])+inv(1j*K[0]*v[1]));tr=.5*(ux+vy);dif=.5*(ux-vy)
  ch=float(np.maximum(0.,np.sqrt(dif*dif+sxy*sxy)-tr).max());Uy=np.real(fft.ifft(1j*f*v[0,0,:,0]))/n**2;Uysup=float(np.max(abs(Uy)));sxy-=.5*Uy[None,:,None];cres=float(np.maximum(0.,np.sqrt(dif*dif+sxy*sxy)-tr).max())
  B=float(np.sqrt(np.sum(inv(1j*K[2]*v)**2,axis=0)).max());bound=2*(ch*Gh+B*(np.sqrt(Gwh*Gh)+np.sqrt(Gz*G))-nu*P)
  splitbound=2*((Uysup/2+cres)*Gh+B*(np.sqrt(Gwh*Gh)+np.sqrt(Gz*G))-nu*P)
  return dict(Gh=Gh,Gz=Gz,Gwh=Gwh,ch=ch,B=B,Uy_sup=Uysup,cres=cres,Gdot_bound=bound,Gdot_splitbound=splitbound,tailG_fixed20=float(np.sum(k2*e*(k2>20**2))/np.sum(k2*e)),t=t,E=U/2,G=G,P=P,K=Kc,D=D,I=I,N2=N2,eta=eta,c=c,Q=Q,Qgeom=Qgeom,Gdot=Gdot,Gbands=Gbands,orth_u=abs(ip(v,N)),orth_w=abs(ip(w,N)),I_defect=abs(I-ip(k2*v,N)),tailG=float(np.sum(k2*e*(k2>(n/4)**2))/np.sum(k2*e)),div=float(np.max(np.abs(np.sum(K*v,axis=0)))/n**3),cfl=dt/dx*float(np.max(np.sqrt(np.sum(inv(v)**2,axis=0)))))
 steps=round(H/dt);dt=H/steps;stride=max(1,round(.1/dt));rows=[diag(V,0)]; prefix=Path(output); stream=open(prefix.with_suffix(".trace.jsonl"),"w",buffering=1);stream.write(json.dumps(rows[0])+"\n")
 for i in range(steps):
  aa=rhs(V);bb=rhs(V+dt/2*aa);cc=rhs(V+dt/2*bb);dd=rhs(V+dt*cc);V=proj(V+dt/6*(aa+2*bb+2*cc+dd))
  if (i+1)%stride==0 or i+1==steps:
   rows.append(diag(V,(i+1)*dt));stream.write(json.dumps(rows[-1])+"\n")
  if (i+1)%round(2/dt)==0 or i+1==steps:
   target=prefix.with_suffix('.checkpoint.npz');temp=prefix.with_suffix('.tmp.npz');np.savez(temp,V=V,n=n,dt=dt,t=(i+1)*dt,nu=nu,pert=pert);os.replace(temp,target)
  if (i+1)%40==0:print(f'progress n={n} dt={dt} pert={pert}: {i+1}/{steps} t={(i+1)*dt:.4f} G={rows[-1]["G"]:.7f} Gdot={rows[-1]["Gdot"]:.7f} tail={rows[-1]["tailG"]:.6f} elapsed={time.time()-start:.2f}',flush=True)
 stream.close()
 result=dict(n=n,nu=nu,dt=dt,H=H,pert=pert,rows=rows,elapsed=time.time()-start)
 with open(output,'a') as f:f.write(json.dumps(result)+'\n')
 print(f'COMPLETE n={n} dt={dt} pert={pert} elapsed={time.time()-start:.2f}',flush=True)
if __name__=='__main__':
 for s in sys.argv[2:]:
  n,dt,H,p=map(float,s.split(','));run(int(n),dt,H,p,sys.argv[1])
