#!/usr/bin/env python3
"""Frozen initial-only actual finite Fourier NS tangent screen. Numerical spatial quadrature, not interval certificate."""
import numpy as np, json,sys,math
NU=1/5000; EPS=1/16; ETA=DELTA=1/100; ZETA=1/10000
CANDIDATES=(12,16,24,40); GRIDS=(32,64,96)
def run(N,C):
 x=2*np.pi*np.arange(N)/N
 xx,yy,zz=np.meshgrid(x,x,x,indexing='ij')
 sig=C*NU
 Uraw=1+(ZETA**2+DELTA**2)/2+ETA**2/4+sig**2*(1+ETA**2)/4
 u=np.array([np.sin(yy)+ZETA*np.sin(zz),DELTA*np.sin(xx),
   np.sin(xx)-ETA*np.sin(2*xx)*np.cos(yy)-sig*np.sin(yy)*(np.cos(xx)-2*ETA*np.cos(2*xx)*np.cos(yy))])/math.sqrt(Uraw)
 del xx,yy,zz
 k1=np.fft.fftfreq(N)*N
 ks=[k1[:,None,None],k1[None,:,None],k1[None,None,:]]
 k2=sum(k*k for k in ks); nz=k2>0
 def D(f,j):return np.fft.ifftn(1j*ks[j]*np.fft.fftn(f)).real
 def lap(f):return np.fft.ifftn(-k2*np.fft.fftn(f)).real
 def grad(v):return np.array([[D(v[i],j) for j in range(3)] for i in range(3)])
 def curl(A):return np.array([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
 def dot(a,b):return np.einsum('i...,i...->...',a,b)
 def mean(a):return float(np.mean(a))
 A=grad(u); w=curl(A); S=(A+A.swapaxes(0,1))/2
 q=np.einsum('ij...,j...->i...',S,w)
 p_hat=np.fft.fftn(np.einsum('ij...,ji...->...',A,A)); p_hat[nz]/=k2[nz];p_hat[~nz]=0
 Hp=np.array([[np.fft.ifftn(-ks[i]*ks[j]*p_hat).real for j in range(3)] for i in range(3)])
 gp=np.array([np.fft.ifftn(1j*ks[i]*p_hat).real for i in range(3)])
 ut=-np.einsum('j...,ij...->i...',u,A)-gp+NU*np.array([lap(ui) for ui in u])
 At=grad(ut); wt=curl(At); St=(At+At.swapaxes(0,1))/2
 gw=grad(w); gwt=grad(wt)
 U=mean(dot(u,u)); Z=mean(dot(w,w)); Pal=mean(np.einsum('ij...,ij...->...',gw,gw))
 P=mean(dot(w,q)); Y=P-NU*Pal; Ut=-2*NU*Z; Zt=2*Y
 Pt=mean(2*dot(wt,q)+np.einsum('i...,ij...,j...->...',w,St,w))
 Alt=2*mean(np.einsum('ij...,ij...->...',gw,gwt));Yt=Pt-NU*Alt
 c=Z/U;m=Pal/Z;k=Y/Z;p=P/Z
 ct=c*(Zt/Z-Ut/U); mt=(Alt-m*Zt)/Z; pt=(Pt-p*Zt)/Z
 chi=U*Y/(NU*Z**2); chit=U/(NU*Z**2)*(Yt+Y*(Ut/U-2*Zt/Z))
 rho=dot(w,w)/Z; rhot=(2*dot(w,wt)-rho*Zt)/Z
 grho=2*np.einsum('i...,ij...->j...',w,gw)/Z
 grhot=2*(np.einsum('i...,ij...->j...',wt,gw)+np.einsum('i...,ij...->j...',w,gwt))/Z-(Zt/Z)*grho
 b=np.log1p(rho/EPS); bt=rhot/(rho+EPS); B=mean(rho*b); Bt=mean(rhot*b+rho*bt)
 j=dot(w,q)/Z
 jt=(2*dot(wt,q)+np.einsum('i...,ij...,j...->...',w,St,w))/Z-j*Zt/Z
 Cp=mean(b*(j-p*rho)); Cpt=mean(bt*(j-p*rho)+b*(jt-pt*rho-p*rhot))
 d=np.einsum('ij...,ij...->...',gw,gw)/Z
 dt=2*np.einsum('ij...,ij...->...',gw,gwt)/Z-d*Zt/Z
 Db=mean(b*d); Dbt=mean(bt*d+b*dt)
 I=mean(dot(grho,grho)/(rho+EPS))
 It=mean(2*dot(grho,grhot)/(rho+EPS)-dot(grho,grho)*rhot/(rho+EPS)**2)
 K=Cp+NU*(m*B+Db+I/2); Kt=Cpt+NU*(mt*B+m*Bt+Dbt+It/2)
 X=K/(NU*c*B); Xt=(Kt-K*(ct/c+Bt/B))/(NU*c*B)
 Pi0=-mean(np.einsum('i...,ij...,j...->...',w,Hp,w))/Z
 Pib=-mean(b*np.einsum('i...,ij...,j...->...',w,Hp,w))/Z
 z=Pib/(2*NU**2*c**2*B); phat=Pi0/(2*NU**2*c**2);y=z-phat
 ds=2*NU*c
 xi=max(0,1-1/chi) if chi>1 else 0
 xis=chit/(chi**2*ds) if chi>1 else 0
 Xs=Xt/ds;chis=chit/ds;Bs=Bt/(B*ds)
 Ibs=xi*(chis+chi)
 if z>=0: return dict(N=N,C=C,sigma=sig,U=U,chi=chi,X=X,z=z,Pi0=Pi0,fail='z>=0 not candidate')
 Splus=xi*(X+5)**2/10
 Splus_s=xis*(X+5)**2/10+xi*(X+5)*Xs/5
 Daug=xi*(1+X/5)*(-z)+xi*(1+(1+chi+Bs)/5)*X**2
 net=Ibs+Splus_s;Raug=net+Daug
 return dict(N=N,C=C,sigma=sig,U=U,Z=Z,A=Pal,P=P,Y=Y,chi=chi,X=X,z=z,y=y,Pi0=Pi0,Cp=Cp,B=B,K=K,
  Yt=Yt,Xt=Xt,chit=chit,Bt=Bt,Kt=Kt,chi_s=chis,X_s=Xs,xi=xi,Splus=Splus,Splus_s=Splus_s,
  I_b_s=Ibs,D_aug=Daug,R_aug=Raug,net=net,UZ_log_t=(Ut/U+Zt/Z),div_error=float(np.max(np.abs(A[0,0]+A[1,1]+A[2,2]))),
  energy_defect=mean(2*dot(u,ut))-Ut,enstrophy_defect=mean(2*dot(w,wt))-Zt,
  pass_candidate=bool(chi>1 and X>0 and z<0 and net>0 and Raug>0 and (Ut/U+Zt/Z)>0))
rows=[]
for N in GRIDS:
 for C in CANDIDATES:
  r=run(N,C);rows.append(r);print('CORE_FIXED_INITIAL',json.dumps(r,sort_keys=True),flush=True)
json.dump(dict(nu=NU,epsilon=EPS,target_U=1,eta=ETA,delta=DELTA,zeta=ZETA,precommitted_C=CANDIDATES,grids=GRIDS,rows=rows,
 scope='Numerical instantaneous full NS tangent at original finite Fourier state, no time evolution, no retune, not continuum interval certification.'),open(sys.argv[1],'w'),indent=2)
