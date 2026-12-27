#!/usr/bin/env python3
"""Actual passive-origin vorticity history on same native Galerkin u, simultaneous RK4.
Full generated pressure split at sampled states, raw physical units and true unfiltered tangents.
No passive solenoidal assumption, no late reset."""
import argparse,json,math,hashlib,gc
from pathlib import Path
import numpy as np
from scipy import fft
from CORE_adverse_pressure_actual_3D_stress import mesh,ft,project,embed,canonical
from P4_first100_center_orientation_pair_variation import real,curl,cross,mean
EPS=1/16
def adv(u,vhat,ks):
 out=np.zeros_like(u)
 for j in range(3):out+=u[j]*real(1j*ks[j]*vhat)
 return ft(out)
def invcurl(w,ks,q):
 return np.divide(curl(w,ks),q,out=np.zeros_like(w),where=q>0)
def pad(uh,N,K,L):
 f=fft.fftfreq(N,1/N).astype(int);idx=np.flatnonzero(abs(f)<=K);v=np.zeros((3,L,L,L),complex)
 v[:,f[idx,None,None]%L,f[None,idx,None]%L,f[None,None,idx]%L]=uh[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]
 return v
def h2(u,q):return float(np.sqrt(np.sum(q*q*np.sum(abs(u)**2,axis=0))))
def grad(v,ks):
 return np.array([[real(1j*ks[j]*v[i]) for j in range(3)] for i in range(3)])
def trprod(a,b):return np.einsum('ij...,ji...->...',a,b)
def diagnostic(uh,oh,N,K,t,nu,L):
 assert L>6*K
 ks,q=mesh(L);U=pad(uh,N,K,L);O=pad(oh,N,K,L);W=curl(U,ks);R=W-O
 u,w=real(U),real(W);o,wr=real(O),real(R)
 ut=project(ft(cross(u,w)),ks,q)-nu*q*U
 Ot=-adv(u,O,ks)-nu*q*O;Wt=curl(ut,ks);Rt=Wt-Ot
 wt=real(Wt);wd=wt+real(adv(u,W,ks));Dwd=real(-nu*q*W)
 Ao=invcurl(O,ks,q);Ar=invcurl(R,ks,q);At_o=invcurl(Ot,ks,q);At_r=invcurl(Rt,ks,q)
 rec_err=h2(Ao+Ar-U,q)/max(h2(U,q),1e-300);assert rec_err<1e-12
 G0,G1,G0t,G1t=grad(Ao,ks),grad(Ar,ks),grad(At_o,ks),grad(At_r,ks)
 G=G0+G1;qw=np.einsum('ij...,j...->i...',.5*(G+np.swapaxes(G,0,1)),w)
 assert np.linalg.norm(wd-qw-Dwd)/max(1.,np.linalg.norm(wd))<1e-9
 Z=mean(np.sum(w*w,axis=0));Zt=2*mean(np.sum(w*wt,axis=0));U0=mean(np.sum(u*u,axis=0));c=Z/U0;Ut=-2*nu*Z;ct=c*(Zt/Z-Ut/U0)
 rho=np.sum(w*w,axis=0)/Z;rr=rho+EPS;b=np.log1p(rho/EPS);B=mean(rho*b);C0=mean(rho-EPS*b);Be=mean(rr*b-rho);F=b-C0
 rhot=2*np.sum(w*wt,axis=0)/Z-rho*Zt/Z;rhoD=2*np.sum(w*wd,axis=0)/Z-rho*Zt/Z;bt=rhot/rr;bD=rhoD/rr
 C0t=mean((1-EPS/rr)*rhot);Bet=mean(b*rhot);Ft=bt-C0t;FD=bD-C0t
 ds2=float(np.sum(abs(sum(ks[j]*O[j] for j in range(3)))**2))
 norms=dict(U=U0,Z=Z,Zt=Zt,A=h2(U,q)**2,c=c,C0=C0,Be=Be,Bet=Bet,omega_o2=mean(np.sum(o*o,axis=0)),omega_r2=mean(np.sum(wr*wr,axis=0)),omega_or=2*mean(np.sum(o*wr,axis=0)),div_omega_o_L2=math.sqrt(ds2),velocity_o_H2=h2(Ao,q),velocity_r_H2=h2(Ar,q),velocity_split_relative_H2=rec_err,omega_mean_o=float(np.linalg.norm(O[:,0,0,0])))
 # pressure sources: full signed oo, or, rr; independent total Fourier field check
 channels={'oo':(trprod(G0,G0),2*trprod(G0,G0t)),'or':(2*trprod(G0,G1),2*(trprod(G0t,G1)+trprod(G0,G1t))),'rr':(trprod(G1,G1),2*trprod(G1,G1t)),'total':(trprod(G,G),2*trprod(G,G0t+G1t))}
 # Fixed receiving-frequency split, not high-input classification. Fixed Kcut=1 and rho>1; no moving-boundary derivative.
 Kcut=1.;a_density=1.;low=np.zeros_like(q);low[q<=.25*Kcut*Kcut]=1.
 mid=(q>.25*Kcut*Kcut)&(q<Kcut*Kcut);z=(q[mid]/(Kcut*Kcut)-.25)/.75
 low[mid]=np.exp(-1/(1-z))/(np.exp(-1/z)+np.exp(-1/(1-z)))
 channels['rr_low_output']=channels['rr'];channels['rr_high_output']=channels['rr']
 rows={}
 for name,(f,ftt) in channels.items():
  ph=ft(f);pt=ft(ftt);assert abs(ph[0,0,0])<1e-10*max(1.,np.linalg.norm(ph));assert abs(pt[0,0,0])<1e-10*max(1.,np.linalg.norm(pt))
  ph=np.divide(ph,q,out=np.zeros_like(ph),where=q>0);pt=np.divide(pt,q,out=np.zeros_like(pt),where=q>0)
  if name=='rr_low_output':ph*=low;pt*=low
  elif name=='rr_high_output':ph*=1-low;pt*=1-low
  v=np.zeros_like(rho);vt=np.zeros_like(rho);vp=np.zeros_like(rho);vj=np.zeros_like(rho);vs=np.zeros_like(rho);j=np.zeros_like(u);trH2=0.;trDtH2=0.
  for i in range(3):
   j[i]-=real(1j*ks[i]*pt)
   for k in range(3):
    hh=-ks[i]*ks[k]*ph;ht=-ks[i]*ks[k]*pt;hp=real(hh);hpt=real(ht);dh=hpt.copy()
    for a in range(3):dh+=u[a]*real(1j*ks[a]*hh)
    v-=w[i]*hp*w[k]/Z
    vt-=(2*wt[i]*hp*w[k]+w[i]*hpt*w[k])/Z
    vp-=2*qw[i]*hp*w[k]/Z;vs-=2*Dwd[i]*hp*w[k]/Z;vj-=w[i]*dh*w[k]/Z
    j[i]-=hp*u[k]
    trH2+=mean(hp*hp);trDtH2+=mean(dh*dh)
  vt-=v*Zt/Z
  raw=mean(F*v)/Be
  det=dict(stretch=mean(F*vp)/Be,vorticity_viscosity=mean(F*vs)/Be,Hessian_material_jerk=mean(F*vj)/Be,material_weight=mean(FD*v)/Be,normalization_Z=-raw*Zt/Z,normalization_Be=-raw*Bet/Be)
  rawt=mean(Ft*v+F*vt)/Be-raw*Bet/Be
  err=sum(det.values())-rawt;assert abs(err)<5e-8*max(1.,abs(rawt)),(name,err,rawt,det)
  rows[name]=dict(high_density_source_raw=mean((rho>a_density)*F*v)/Be,low_density_source_raw=mean((rho<=a_density)*F*v)/Be,source_mean=mean(v),source_centered=mean((b-B)*v),z_e_raw=raw,z_e_raw_prime=rawt,material_parts=det,identity_error=err,pressure_Hessian_L2=math.sqrt(trH2),material_Hessian_jerk_L2=math.sqrt(trDtH2),acceleration_jerk_L2=math.sqrt(mean(np.sum(j*j,axis=0))),normalized_z_e=(raw/(2*nu*nu*c*c) if nu else None),normalized_z_e_prime=((rawt-2*raw*ct/c)/(2*nu*nu*c*c) if nu else None))
 for k in ('source_mean','source_centered','z_e_raw','z_e_raw_prime'):
  err=sum(rows[n][k] for n in ('oo','or','rr'))-rows['total'][k];assert abs(err)<5e-8*max(1.,abs(rows['total'][k])),(k,err)
 for k in ('source_mean','source_centered','z_e_raw','z_e_raw_prime'):
  err=rows['rr_low_output'][k]+rows['rr_high_output'][k]-rows['rr'][k];assert abs(err)<5e-8*max(1.,abs(rows['rr'][k])),(k,err)
 norms.update(high_output_fixed_K=Kcut,high_density_threshold_ratio=a_density,low_output_condition=(Kcut**3<=a_density*c),high_density_mass=mean(rho*(rho>a_density)),high_density_volume=mean(rho>a_density))
 # exact energy split uses nonorthogonal signed cross term; not a new energy budget
 assert abs(norms['omega_o2']+norms['omega_r2']+norms['omega_or']-Z)<1e-9*max(1.,Z)
 return dict(t=t,grid=L,nu=nu,norms=norms,pressure=rows)
def main():
 a=argparse.ArgumentParser();a.add_argument('--seed',required=True);a.add_argument('--N',type=int,required=True);a.add_argument('--dt',type=float,required=True);a.add_argument('--nu',type=float,required=True);a.add_argument('--T',type=float,default=.15);a.add_argument('--sample-step',type=float,default=.05);a.add_argument('--out',required=True);a=a.parse_args()
 seed=json.load(open(a.seed));assert canonical(seed['modes'])==seed['field_sha'];N=a.N;K=(N-1)//3;ks,q=mesh(N);mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(k)<=K for k in ks)));uv=embed(seed['modes'],N);ov=curl(uv,ks)
 def rhs(v,o):
  u=real(v);n=project(ft(cross(u,real(curl(v,ks)))),ks,q);p=-adv(u,o,ks);n[:,~mask]=0.;p[:,~mask]=0.;return n-a.nu*q*v,p-a.nu*q*o
 out=Path(a.out);out.mkdir(exist_ok=True,parents=True);fields=out/'fields';fields.mkdir(exist_ok=True);n=round(a.T/a.dt);stride=round(a.sample_step/a.dt);assert n%stride==0 and abs(n*a.dt-a.T)<1e-12
 rows=[]
 for i in range(n+1):
  t=i*a.dt
  if i%stride==0:
   d=diagnostic(uv,ov,N,K,t,a.nu,max(96,((6*K+1+15)//16)*16));path=fields/f'state_{i:06d}.npz';np.savez_compressed(path,uh=uv,omega_o=ov,t=t,N=N,dt=a.dt)
   with open(path,'rb') as f:d['field_sha']=hashlib.file_digest(f,'sha256').hexdigest()
   d['field_file']=path.name;rows.append(d);print('PASSIVE_ORIGIN_ACTUAL',json.dumps(d),flush=True)
   json.dump(dict(seed=seed['field_sha'],N=N,dt=a.dt,nu=a.nu,T=t,rows=rows),open(out/'report.json','w'),sort_keys=True)
  cfl=a.dt*float(np.max(np.sqrt(np.sum(real(uv)**2,axis=0))))*N/(2*np.pi);assert cfl<.2
  if i==n:break
  st=(uv,ov);k1=rhs(*st);k2=rhs(*(v+a.dt*k/2 for v,k in zip(st,k1)));k3=rhs(*(v+a.dt*k/2 for v,k in zip(st,k2)));k4=rhs(*(v+a.dt*k for v,k in zip(st,k3)))
  uv,ov=[v+a.dt*(x+2*y+2*z+w)/6 for v,x,y,z,w in zip(st,k1,k2,k3,k4)];uv=project(uv,ks,q);uv[:,~mask]=0.;ov[:,~mask]=0.;assert np.isfinite(ov).all()
if __name__=='__main__':main()
