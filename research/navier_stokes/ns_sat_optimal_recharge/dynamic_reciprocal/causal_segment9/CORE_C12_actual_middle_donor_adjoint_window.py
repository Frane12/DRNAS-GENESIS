#!/usr/bin/env python3
"""Actual late fixed-window discrete Galerkin adjoint. No interpolated u, no reset of passive history.
RK4 stages are recomputed from true accepted own checkpoint and its endpoint verified.
Discrete J identity exact in arithmetic; weighted-energy diagnostics converge numerically, not R3 proof.
"""
import argparse,json,math,hashlib,gc
from pathlib import Path
import numpy as np
from CORE_adverse_pressure_actual_3D_stress import mesh,ft,project
from P4_first100_center_orientation_pair_variation import real,curl,cross,mean
from CORE_four_mode_passive_pressure_full_IBP import adv,pad,grad,trprod,invcurl
from CORE_C12_actual_PS_pressure_normalization_bilinear import low
NU=.0002
def inner(a,b):return float(np.real(np.vdot(a,b)))
def norm(a):return inner(a,a)
def cut(x,N):
 L=x.shape[-1];k=np.fft.fftfreq(N,1/N).astype(int);return x[:,k[:,None,None]%L,k[None,:,None]%L,k[None,None,:]%L].copy()
def force(v,o,ks,qq,mask,N,K,L,Mz,Mp,U0,prod0):
 # Full dealiased current R=u⊗u, signed middle pressure Hessian, actual moving donor products.
 vh=pad(v,N,K,L);oh=pad(o,N,K,L);kp,q=mesh(L);w_hat=curl(vh,kp);w=real(w_hat);u=real(vh);G=grad(vh,kp)
 Z=norm(w_hat);U=norm(vh);A=float(np.sum(q*q*np.sum(abs(vh)**2,axis=0)));P=mean(np.einsum('i...,ij...,j...->...',w,G,w))
 Zp=2*(P-NU*A);chi=U*(P-NU*A)/(NU*Z*Z);xi=max(0.,1-1/chi) if chi>1 else 0.
 Mz=max(Mz,Z);Mp=max(Mp,U*Z);Lb=math.log(Mp/prod0);wrec=1/(1+Lb);beta=wrec*xi*U/(2*NU**2*Z**2)
 Kout=(Z*Z/Mz)**.2;Rout=(1+A)**3;D0=U**(-.6)
 Ma=max(0.,(U0-U)/(2*math.sqrt(2)*NU));Dlo=(U*Ma)**(-1/3) if Ma>0 else 1e100
 Dhi=max(Dlo,D0,wrec*U*math.sqrt(A)*Z**1.5)
 Bmask=low(q,Dhi)[0]*(1-low(q,Dlo)[0])*(1-low(q,D0)[0]);pm=low(q,Rout)[0]-low(q,Kout)[0]
 assert np.min(pm)>-1e-14 and np.min(Bmask)>=0
 ph0=ft(trprod(G,G));ph=np.divide(ph0,q,out=np.zeros_like(ph0),where=q>0)
 H=np.array([[real(-kp[i]*kp[j]*pm*ph) for j in range(3)] for i in range(3)])
 g=-2*np.einsum('ij...,i...,jl...->l...',H,u,G)
 fhat=beta*invcurl(ft(g)*Bmask,kp,q);native=cut(fhat,N);native[:,~mask]=0.
 rhat=w_hat-oh;vm=real(invcurl(rhat*Bmask,kp,q));cm=mean(np.sum(g*vm,axis=0));Jdirect=beta*cm
 Jdual=inner(native,curl(v,ks)-o);assert abs(Jdirect-Jdual)<1e-8*max(1.,abs(Jdirect),abs(Jdual))
 # Mean-free force exact by curl. Fourier force completion on sampled record, not continuum.
 Mzprime=Zp if Z>=Mz-1e-13*max(1.,Mz) and Zp>0 else 0.
 lam=Mzprime/Mz;den=NU*qq+lam;Dlam=float(np.sum(np.divide(np.sum(abs(native)**2,axis=0),den,out=np.zeros_like(qq),where=den>0)))
 return native,dict(U=U,Z=Z,A=A,P=P,Zprime=Zp,Mz=Mz,Mzprime=Mzprime,Mprod=Mp,Lb=Lb,beta=beta,xi=xi,Kout=Kout,Rout=Rout,D0=D0,Dlo=Dlo,Dhi=Dhi,Jdirect=Jdirect,Jdual=Jdual,force2=norm(native),Dlam=Dlam,lambda_record=lam,donor_v2=mean(np.sum(vm*vm,axis=0)))
def main():
 a=argparse.ArgumentParser();a.add_argument('actual');a.add_argument('out');a.add_argument('--start',type=float,default=.725);a.add_argument('--end',type=float,default=.75);a=a.parse_args();root=Path(a.actual);r=json.load(open(root/'report.json'));N=r['N'];dt=r['dt'];K=(N-1)//3;L=2*N;assert L>6*K and r['nu']==NU
 ks,qq=mesh(N);mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(k)<=K for k in ks)))
 assert 0<=a.start<a.end<=r['T']+1e-13
 def read(t):
  row=min(r['rows'],key=lambda x:abs(x['t']-t));assert abs(row['t']-t)<1e-13
  f=root/'fields'/row['field_file']
  with open(f,'rb') as fd:assert hashlib.file_digest(fd,'sha256').hexdigest()==row['field_sha']
  with np.load(f) as d:return d['uh'],d['omega_o'],row['field_sha']
 v,o,sha0=read(a.start);vend,oend,sha1=read(a.end);r0=curl(v,ks)-o;U0=r['rows'][0]['norms']['U'];P0=U0*r['rows'][0]['norms']['Z']
 Mz=max(x['norms']['Z'] for x in r['rows'] if x['t']<=a.start+1e-13);Mp=max(x['norms']['U']*x['norms']['Z'] for x in r['rows'] if x['t']<=a.start+1e-13)
 def rhs(v,o):
  u=real(v);n=project(ft(cross(u,real(curl(v,ks)))),ks,qq);p=-adv(u,o,ks);n[:,~mask]=0.;p[:,~mask]=0.;return n-NU*qq*v,p-NU*qq*o
 def Astar(v,z):
  a=adv(real(v),z,ks)-NU*qq*z;a[:,~mask]=0.;return a
 # Same native RK4 stages as prior passive actual solver. Tape only small fixed window.
 n=round((a.end-a.start)/dt);assert abs(n*dt-(a.end-a.start))<1e-13 and n<=100
 tape=[];wts=[1/6,1/3,1/3,1/6];J=0.;Jn=0.;stage_time=[0.,.5,.5,1.];pos=neg=0.
 for j in range(n):
  st=(v,o);ss=[st];kk=[rhs(*st)]
  for frac in [dt/2,dt/2,dt]:
   ss.append(tuple(x+frac*y for x,y in zip(st,kk[-1])));kk.append(rhs(*ss[-1]))
  row=[]
  for i,((vv,oo),ww) in enumerate(zip(ss,wts)):
   f,d=force(vv,oo,ks,qq,mask,N,K,L,Mz,Mp,U0,P0);d['t']=a.start+(j+stage_time[i])*dt
   Mz=max(Mz,d['Z']);Mp=max(Mp,d['U']*d['Z']);row.append((vv.copy(),f,d))
   J+=dt*ww*d['Jdirect'];Jn+=dt*ww*d['Jdual'];pos+=dt*ww*max(0.,d['Jdirect']);neg+=dt*ww*min(0.,d['Jdirect'])
  tape.append(row)
  v,o=[x+dt*(a0+2*b+2*c+d)/6 for x,a0,b,c,d in zip(st,*kk)];v=project(v,ks,qq);v[:,~mask]=0.;o[:,~mask]=0.
  if j%10==0:print('ADJOINT_REPLAY_STEP',j,n,flush=True)
 def h2(x):return math.sqrt(float(np.sum((1+qq)**2*np.sum(abs(x)**2,axis=0))))
 er=max(h2(v-vend)/max(1.,h2(vend)),h2(o-oend)/max(1.,h2(oend)));assert er<1e-10,er
 # Exact reverse differentiation of the same four-stage linear recurrence for omega_r.
 # Lambda is endpoint adjoint; mu_i/(dt b_i) is stage cotangent, not asserted exact continuum value.
 lam=np.zeros_like(v);stretch=0.;ibp=0.;metrics={W:dict(gradient=0.,drift=0.,forcing=0.,Dlam=0.) for W in ['Z','M']};jas=[];stage_rel=0.;sample=[]
 for j in range(n-1,-1,-1):
  mu=[dt*b*lam.copy() for b in wts];prev=lam.copy()
  for i in range(3,-1,-1):
   vv,f,d=tape[j][i];z=mu[i]/(dt*wts[i]);adj=Astar(vv,mu[i])+dt*wts[i]*f;prev+=adj
   if i>0:mu[i-1]+=(dt if i==3 else dt/2)*adj
   uu=real(vv);wh=curl(vv,ks);wo=real(wh);G=grad(vv,ks)
   qhat=ft(np.einsum('ij...,j...->i...',G,wo));qhat[:,~mask]=0.
   # Original projected curl nonlinear plus advection equals projected stretching.
   Nhat=project(ft(cross(uu,wo)),ks,qq);Nhat[:,~mask]=0.;alt=curl(Nhat,ks)+adv(uu,wh,ks);alt[:,~mask]=0.
   ee=math.sqrt(norm(qhat-alt))/max(1.,math.sqrt(norm(qhat)));stage_rel=max(stage_rel,ee)
   stretch+=inner(qhat,mu[i]);gz=grad(z,ks)
   Jib=-mean(np.einsum('i...,j...,ij...->...',uu,wo,gz));ibp+=dt*wts[i]*Jib
   z2=norm(z);grad2=float(np.sum(qq*np.sum(abs(z)**2,axis=0)));forc=inner(f,z)
   for W,value,drift in [('Z',d['Z']**2,d['Z']*d['Zprime']),('M',d['Mz']**2,d['Mz']*d['Mzprime'])]:
    m=metrics[W];m['gradient']+=dt*wts[i]*value*grad2;m['drift']+=dt*wts[i]*drift*z2;m['forcing']+=dt*wts[i]*value*forc;m['Dlam']+=dt*wts[i]*value*d['Dlam']
   sample.append(dict(t=d['t'],stage=i,source=d,phi2=z2,gradphi2=grad2,qPhi=inner(qhat,z),IBP=Jib,force_phi=forc))
  lam=prev
  tape[j]=None
 boundary=inner(r0,lam);Jrecon=boundary+stretch
 residual=abs(J-Jrecon)/max(1e-15,abs(J),abs(Jrecon));ibpres=abs(stretch-ibp)/max(1e-15,abs(stretch),abs(ibp));assert stage_rel<1e-9 and residual<1e-6 and ibpres<1e-6,(stage_rel,residual,ibpres,J,Jrecon)
 # Actual adjoint weighted-energy numerical residual (true continuous energy is exact, stage quadrature not exact).
 z0=sample[-1]['source']['Z'];mz0=sample[-1]['source']['Mz']
 for W,value in [('Z',z0*z0),('M',mz0*mz0)]:
  m=metrics[W];m['endpoint']=.5*value*norm(lam);m['energy_lhs']=m['endpoint']+NU*m['gradient']+m['drift'];m['energy_residual']=m['energy_lhs']-m['forcing'];m['energy_relative_residual']=abs(m['energy_residual'])/max(1e-15,abs(m['forcing']),abs(m['energy_lhs']))
 result=dict(scope='Same accepted actual native .725→.75 replay, pressure full padded signed source. Finite Galerkin exact discrete adjoint J with inherited boundary. Stage weighted-energy quadrature numerical; sampled record M not continuum and unit diagnostic cutoff constants. No pressure/D3 debit.',N=N,dt=dt,L=L,start=a.start,end=a.end,sha0=sha0,sha1=sha1,replay_error=er,nsteps=n,source_direct=J,source_native=Jn,source_positive=pos,source_negative=neg,boundary=boundary,actual_qPhi=stretch,actual_signed_IBP=ibp,Jreconstructed=Jrecon,dual_relative_error=residual,IBP_relative_error=ibpres,stage_q_relative_error=stage_rel,weighted=metrics,rows=sample[::-1])
 json.dump(result,open(a.out,'w'),sort_keys=True);print('C12_ACTUAL_ADJOINT_WINDOW',json.dumps({k:v for k,v in result.items() if k!='rows'}),flush=True)
if __name__=='__main__':main()
