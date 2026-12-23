"""Equivalent B-stock diagnostic using scalar derivative streaming."""
import numpy as np
from fourier import Grid,avg,dot

def diagnostics(g,h,M,prev,t):
 K=g.K; n=g.n; m=4*K+2; nu=g.nu
 bg=Grid(m,nu,K)
 leak=np.linalg.norm(h[:,~g.mask])/np.linalg.norm(h)
 assert leak<2e-13
 qh=np.zeros((3,m,m,m//2+1),complex)
 for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
  for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
   qh[:,X,Y,:K+1]=h[:,x,y,:K+1]*(m/n)**3
 wh=bg.curl(qh); w=bg.inv(wh); B=np.zeros_like(w); Dpv=div=0.
 q=np.zeros(w.shape[1:]); divfield=np.zeros_like(q)
 for j,k in enumerate(bg.k):
  V=bg.inv(1j*k*qh)
  B+=V*w[j];divfield+=V[j];q+=V[j]**2
  for i in range(j):
   q+=2*V[i]*bg.inv(1j*bg.k[i]*qh[j])
  del V
  U=bg.inv(1j*k*wh);Dpv+=avg(dot(U,U));del U
 div=np.sqrt(avg(divfield**2));del divfield
 Z=.5*avg(dot(w,w));P=avg(dot(w,B));D=nu*Dpv;H=P-D
 bn=np.sqrt(dot(B,B));W=avg(bn**3); mrecord=max(Z,M); Hrec=max(H,0) if Z>=M*(1-2e-13) else 0
 cB=W**(-2/3)*mrecord**(-1.5); Bstock=W**(1/3)*mrecord**(-1.5)
 wt=B*bn
 ph=bg.f(q)*bg.inv2; del q
 pressure=0.
 for j,kj in enumerate(bg.k):
  for i,ki in enumerate(bg.k):
   pressure-=avg(wt[i]*w[j]*bg.inv(-ki*kj*ph))
 del ph
 bh=bg.f(B)
 mixed=heat=long=0.
 for j,k in enumerate(bg.k):
  dwj=bg.inv(1j*k*wh);dBj=bg.inv(1j*k*bh)
  dotj=dot(B,dBj);heat+=avg(bn*dot(dBj,dBj));long+=avg(np.divide(dotj*dotj,bn,out=np.zeros_like(bn),where=bn>0))
  del dBj,dotj
  for i,ki in enumerate(bg.k):
   dd=bg.inv(-k*ki*qh)
   mixed-=2*nu*avg(dot(wt,dd)*dwj[i]);del dd
  del dwj
 del bh, B, bn
 heating=-nu*heat;longitudinal=-nu*long
 norm=-1.5*Bstock*Hrec/mrecord; raw=pressure+mixed+heating+longitudinal
 v=bg.inv(qh); E=.5*avg(dot(v,v)); e4=avg(dot(v,v)**2); max_vel=float(np.sqrt(np.max(dot(v,v))))
 full=bg.project(bg.f(np.cross(v,w,axisa=0,axisb=0,axisc=0)))-nu*bg.k2*qh
 del v,wh
 def tangent(ht):
  w_t=bg.inv(bg.curl(ht)); result=0.
  for j,k in enumerate(bg.k):
   vj=bg.inv(1j*k*qh);result+=avg(dot(wt,vj)*w_t[j]);del vj
   tj=bg.inv(1j*k*ht);result+=avg(dot(wt,tj)*w[j]);del tj
  return result
 ft=tangent(full); pt=tangent(full*bg.mask)
 kz=g.k[2]; mulz=np.where((kz==0)|(kz==n/2),1,2)
 e=g.k2*np.sum(abs(h)**2,axis=0)*mulz;p=g.k2*e; hi=np.sqrt(g.k2)>.8*K
 return dict(t=t,E=E,Veff_fraction=4*E**2/e4,Z=Z,M=mrecord,P=P,D=D,H=H,R=P/D,W=W,Bstock=Bstock,
  pressure=cB*pressure,mixed_C=cB*mixed,vector_heat=cB*heating,longitudinal_heat=cB*longitudinal,
  record_normalizer=norm,full_stock_rate=cB*raw+norm,full_eulerian_rate=cB*ft+norm,
  projected_rate=cB*pt+norm,signed_projection_defect=cB*(pt-ft),quadrature_defect=cB*(raw-ft),
  raw_pressure=3*pressure,raw_mixed=3*mixed,raw_vector_heat=3*heating,raw_longitudinal=3*longitudinal,
  raw_Wdot_euler=3*ft,raw_Wdot_projected=3*pt,H_record=Hrec,
  tail_Z=float(e[hi].sum()/e.sum()),tail_D=float(p[hi].sum()/p.sum()),
  max_vel=max_vel,divergence=float(div),leak=float(leak),padded=m)
