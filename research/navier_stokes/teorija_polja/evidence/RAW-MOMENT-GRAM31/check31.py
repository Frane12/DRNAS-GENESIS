"""Moment Gram and energy-paid DQ balance; normalized periodic Galerkin only."""
import json, sys, itertools
from pathlib import Path
from fractions import Fraction as F
from random import Random
import numpy as np
from parent27 import NS, NU
from check30 import initial, helic, curl
L=1.5; T=.05
CASES=[(24,.005,k) for k in ('plus_shell','plus_band','mixed_shell','plus_wide','generic','two_signed')]+[(32,.005,k) for k in ('plus_band','mixed_shell','generic','two_signed')]+[(32,.0025,k) for k in ('generic','two_signed')]
def ip(a,b): return float(np.sum((a.conj()*b).real))
def exact():
 rng=Random(41631); total=2000; two=0; rank=0
 for j in range(total):
  xs=[F(rng.randint(-12,12),rng.randint(1,5)) for _ in range(5)] if j%4 else [F(-2),F(3),F(-2),F(3),F(3)]
  ws=[F(rng.randint(1,12),rng.randint(1,5)) for _ in xs]; m,h,D,M3,J=[sum(w*x**p for w,x in zip(ws,xs)) for p in range(5)]; lam=h/m; Q=D-h*h/m; Y=m*Q
  assert Y==sum(ws[i]*ws[k]*(xs[i]-xs[k])**2 for i,k in itertools.combinations(range(5),2))
  det=m*D*J+2*h*D*M3-m*M3*M3-h*h*J-D**3
  triple=sum(ws[i]*ws[k]*ws[l]*((xs[i]-xs[k])*(xs[i]-xs[l])*(xs[k]-xs[l]))**2 for i,k,l in itertools.combinations(range(5),3)); assert det==triple>=0
  if Q:
   beta=(M3-lam*D)/Q; U=J-D*D/m-beta*beta*Q; R=J-2*lam*M3+lam*lam*D
   assert U>=0 and det==m*Q*U; assert R==U+Q*Q/m+(beta-lam)**2*Q
   assert Q*J+D*R==(D+Q)*(U+D*Q/m)+Q*Q*beta*beta+D*Q*(beta-lam)**2
   if len(set(xs))==2: assert U==0; two+=1
   a,b,nu=F(rng.randint(0,100),10),F(rng.randint(-100,100),10),F(rng.randint(1,100),10)
   assert b*b/(4*nu)-(a*b-nu*a*a)==nu*(a-b/(2*nu))**2>=0
  else: rank+=1; assert det==0
 return dict(fixtures=total,two_value=two,rank_one=rank)
def initial31(m,kind):
 if kind!='two_signed':return initial(m,kind)
 src=NS(16);rng=np.random.default_rng(41631);p=src.proj(src.fft(rng.normal(size=src.k.shape)));pp,pm=helic(src,p);v=pp*(src.s==5)+pm*(src.s==9);v*=np.sqrt(2/ip(v,v));u=np.zeros_like(m.k,dtype=complex)
 for i,j,k in np.argwhere((src.s==5)|(src.s==9)):
  kk=src.k[:,i,j,k].astype(int)%m.n;u[:,kk[0],kk[1],kk[2]]=v[:,i,j,k]
 return u
def run(n,dt,kind):
 m=NS(n);u=initial31(m,kind);steps=round(T/dt);dt=T/steps;hi=m.r>L;ledger=np.zeros(8);rows=[];defs=dict(product=0.,determinant=0.,P_projection=0.,J_split=0.,R_split=0.,coupled_viscous=0.,square_violation=0.,product_integral=0.,det_integral=0.,energy_paid=0.,edge=0.); counts=0; deg=0
 def stage(u):
  nonlocal counts,deg
  N=m.N(u);v=u*hi;Nh=m.N(v)*hi;Fh=N*hi-Nh;om=curl(m,v);Av=m.s*v;mass=ip(v,v);hel=ip(v,om);D=ip(om,om);lam=hel/mass;z=om-lam*v;Q=ip(z,z);Cz=curl(m,z);J=ip(Av,Av);R=ip(Cz,Cz);X=D*Q;Y=mass*Q;P=ip(Av,Nh);I0=ip(v,Fh);ID=ip(Av,Fh);IQ=ip(Cz-lam*z,Fh);rhs=N*hi-NU*Av
  Dd=2*ip(Av,rhs);Qd=2*ip(z,curl(m,rhs)-lam*rhs);md=2*ip(v,rhs);Xd=Q*Dd+D*Qd;Yd=mass*Qd+Q*md
  xrhs=2*((D+Q)*P+Q*ID+D*IQ-NU*(Q*J+D*R));source=mass*P+mass*IQ+Q*I0;yrhs=2*(source-NU*(mass*R+X));N2=ip(Nh,Nh)
  for key,val in [('product',abs(Xd-xrhs)),('determinant',abs(Yd-yrhs))]:defs[key]=max(defs[key],val)
  assert abs(Xd-xrhs)<2e-10 and abs(Yd-yrhs)<2e-10
  beta=0.;V=0.;rem=0.
  if Q>1e-22*max(D,1.):
   beta=ip(Av,z)/Q;y=Av-(D/mass)*v-beta*z;V=ip(y,y);rem=(beta-lam)**2*Q
   err=[abs(P-ip(y,Nh)),abs(J-(V+D*D/mass+beta*beta*Q)),abs(R-(V+Q*Q/mass+rem)),abs(Q*J+D*R-((D+Q)*(V+X/mass)+Q*Q*beta*beta+D*rem))]
   for key,val in zip(['P_projection','J_split','R_split','coupled_viscous'],err):defs[key]=max(defs[key],val)
   assert max(err)<2e-9
   slack=N2/(4*NU)-(P-NU*V);defs['square_violation']=max(defs['square_violation'],-slack);assert slack>=-2e-10;counts+=1
  else:deg+=1
  cap=mass*N2/(4*NU)+mass*IQ+Q*I0-NU*Q*Q
  assert source-NU*mass*R<=cap+2e-10
  ee=np.sum(abs(u)**2,axis=0);edge=float(np.sum(ee*m.s**2*(np.max(abs(m.k),axis=0)>=int(n/3)-1))/np.sum(ee*m.s**2));defs['edge']=max(defs['edge'],edge)
  values=dict(mass=mass,D=D,Q=Q,X=X,Y=Y,P=P,N2=N2,V=V,J=J,R=R,I0=I0,ID=ID,IQ=IQ,source=source,cap=cap,beta=beta,lambda_opt=lam)
  return N-NU*m.s*u,values,np.array([xrhs,yrhs,X,source,mass*R,cap,Q*Q,mass*N2/(4*NU)])
 for j in range(steps+1):
  a=stage(u);v=a[1]
  if j==0:X0=v['X'];Y0=v['Y']
  defs['product_integral']=max(defs['product_integral'],abs(v['X']-X0-ledger[0]));defs['det_integral']=max(defs['det_integral'],abs(v['Y']-Y0-ledger[1]));defs['energy_paid']=max(defs['energy_paid'],abs(NU*ledger[2]-((Y0-v['Y'])/2+ledger[3]-NU*ledger[4])))
  rows.append(dict(t=j*dt,**v,integrals=ledger.tolist()))
  if j==steps:break
  b=stage(u+dt*a[0]/2);c=stage(u+dt*b[0]/2);d=stage(u+dt*c[0]);ledger+=dt*(a[2]+2*b[2]+2*c[2]+d[2])/6;u=m.proj(u+dt*(a[0]+2*b[0]+2*c[0]+d[0])/6)
 assert NU*ledger[2]<=(Y0-v['Y'])/2+ledger[5]+2e-8
 return dict(n=n,dt=dt,kind=kind,nondegenerate=counts,degenerate=deg,defects=defs,rows=rows)
if __name__=='__main__':
 out=Path(__file__).parent
 if len(sys.argv)==1: print(exact(),flush=True)
 ids=range(len(CASES)) if len(sys.argv)==1 else [int(i) for i in sys.argv[1:]]
 for i in ids:
  d=run(*CASES[i]);(out/f'part{i}.json').write_text(json.dumps(d,indent=2));print({k:v for k,v in d.items() if k!='rows'},flush=True)
