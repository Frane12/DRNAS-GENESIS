#!/usr/bin/env python3
"""Separate physical 3D Euler control (nu=0), same frozen moderate initial field.
RK4 is just numerical integrator. No viscosity-denominator diagnostic or claim of regularity."""
import argparse,json,math,hashlib,os,gc
from pathlib import Path
import numpy as np
from scipy import fft
from CORE_adverse_pressure_actual_3D_stress import mesh,ft,project,embed,canonical
from P4_first100_center_orientation_pair_variation import real,curl,cross,mean
import P4_first100_center_pressure_oscillator as P
EPS=1/16
def physical(uh,N,K,t,nu,jet=True):
 Nd=((6*K+1+15)//16)*16;ks,q=mesh(Nd);kh=fft.fftfreq(N,1/N).astype(int);idx=np.flatnonzero(abs(kh)<=K)
 Uhat=np.zeros((3,Nd,Nd,Nd),complex)
 Uhat[:,kh[idx,None,None]%Nd,kh[None,idx,None]%Nd,kh[None,None,idx]%Nd]=uh[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]
 u=real(Uhat);wh=curl(Uhat,ks);w=real(wh);raw=ft(cross(u,w));mask=q>4*(3*K*K)+1e-9;assert np.linalg.norm(raw[:,mask])<1e-9*max(1.,np.linalg.norm(raw));raw[:,mask]=0.
 Nfull=project(raw,ks,q);ut=Nfull-nu*q*Uhat;wt=curl(ut,ks);wtp=real(wt);utp=real(ut);U=mean(np.sum(u*u,axis=0));Up=2*mean(np.sum(u*utp,axis=0))
 Z=mean(np.sum(w*w,axis=0));Zp=2*mean(np.sum(w*wtp,axis=0));A=float(np.sum(q*q*np.sum(abs(Uhat)**2,axis=0)))
 G=np.array([[real(1j*ks[j]*Uhat[i]) for j in range(3)] for i in range(3)]);Gt=np.array([[real(1j*ks[j]*ut[i]) for j in range(3)] for i in range(3)])
 S=.5*(G+G.swapaxes(0,1));St=.5*(Gt+Gt.swapaxes(0,1))
 Qv=np.einsum('ij...,j...->i...',S,w);Qt=np.einsum('ij...,j...->i...',St,w)+np.einsum('ij...,j...->i...',S,wtp)
 pfield=np.sum(w*Qv,axis=0);pfieldt=np.sum(wtp*Qv+w*Qt,axis=0)
 stretch=mean(pfield);stretch_t=mean(pfieldt);assert abs(Zp-2*(stretch-nu*A))<1e-9
 dw=np.array([[real(1j*ks[j]*wh[i]) for i in range(3)] for j in range(3)])
 dwt=np.array([[real(1j*ks[j]*wt[i]) for i in range(3)] for j in range(3)])
 At=2*mean(np.sum(dw*dwt,axis=(0,1)));k=(stretch-nu*A)/Z;kt=(stretch_t-nu*At)/Z-k*Zp/Z;rho=np.sum(w*w,axis=0)/Z;r=rho+EPS;b=np.log1p(rho/EPS);B=mean(rho*b);W=b-B
 rhot=2*np.sum(w*wtp,axis=0)/Z-rho*Zp/Z;bt=rhot/r;Bp=mean((b+rho/r)*rhot)
 j=pfield/Z;jt=pfieldt/Z-j*Zp/Z;h=j-k*rho;ht=jt-kt*rho-k*rhot;bh=mean(b*h);bht=mean(bt*h+b*ht)
 df=np.sum(dw*dw,axis=(0,1))/Z;dft=2*np.sum(dw*dwt,axis=(0,1))/Z-df*Zp/Z
 Db=mean(b*df);Dbt=mean(bt*df+b*dft)
 gr=2*np.einsum('i...,ji...->j...',w,dw)/Z;grt=2*(np.einsum('i...,ji...->j...',wtp,dw)+np.einsum('i...,ji...->j...',w,dwt))/Z-gr*Zp/Z
 I=mean(np.sum(gr*gr,axis=0)/r);It=mean(2*np.sum(gr*grt,axis=0)/r-np.sum(gr*gr,axis=0)*rhot/(r*r));Cp=bh-nu*A*B/Z;Cpt=bht-nu*(At*B/Z+A*Bp/Z-A*B*Zp/(Z*Z));Kphys=bh+nu*(Db+I/2);Kt=bht+nu*(Dbt+It/2)
 tr=np.einsum('ij...,ji...->...',G,G);ph=ft(tr);ph[mask]=0.;ph=np.divide(ph,q,out=np.zeros_like(ph),where=q>0)
 Hp=np.array([[real(-ks[i]*ks[j]*ph) for j in range(3)] for i in range(3)]);zp=-np.einsum('i...,ij...,j...->...',w,Hp,w)/Z
 p0=mean(zp);pw=mean(W*zp);pb=mean(b*zp)
 terms=dict(q2=mean(W*np.sum(Qv*Qv,axis=0)/Z),pressure=pw,mean_drift=-4*k*Kphys,positive_covariance=2*mean(h*h/r))
 Kt_material=sum(terms.values()) if nu==0 else None
 g=h-nu*df;I0=mean(np.sum(gr*gr,axis=0)/(r*r));B_t_physical=2*Kphys-2*nu*I-4*nu*Db+2*mean(g*rho/r)-nu*EPS*I0
 native=(abs(ks[0])<=K)&(abs(ks[1])<=K)&(abs(ks[2])<=K)
 H2=q*q*np.sum(abs(Nfull)**2,axis=0);omitted=float(np.sqrt(np.sum(H2[~native])/max(np.sum(H2),1e-300)))
 d=dict(t=t,U=U,Uprime=Up,Z=Z,Zprime=Zp,A=A,P=stretch,Pprime=stretch_t,k=k,B=B,Bprime=Bp,Bprime_material=B_t_physical,Bprime_error=Bp-B_t_physical,K=Kphys,Kprime=Kt,Kprime_material=Kt_material,Kprime_error=(Kt-Kt_material if nu==0 else None),Kprime_terms=(terms if nu==0 else None),Cp=Cp,Cpprime=Cpt,A_prime=At,Db=Db,Dbprime=Dbt,I=I,Iprime=It,physical_viscous_stock=Kphys-Cp,physical_viscous_stock_prime=Kt-Cpt,B_prod=U*Z,p0=p0,pw=pw,pb=pb,vorticity_q2=mean(np.sum(Qv*Qv,axis=0)),native_omitted_N_H2_relative=omitted,diag_grid=Nd)
 del u,w,wh,raw,Nfull,wt,wtp,utp,G,Gt,S,St,Qv,Qt,pfield,pfieldt,rho,r,b,W,rhot,bt,j,jt,h,ht,tr,ph,Hp,zp,H2
 gc.collect()
 if jet:
  PP=([Uhat,0*Uhat,0*Uhat,0*Uhat,0*Uhat],ks,q,np.stack(np.broadcast_arrays(*ks)),[],[],K,3*K*K);P.NU=nu;P.EPS=EPS
  q=P.pressure(PP,Nd,0.,d);d['pressure_jerk']=q
 return d
def main():
 a=argparse.ArgumentParser();a.add_argument('--nu',type=float,required=True);a.add_argument('--seed',required=True);a.add_argument('--N',type=int,required=True);a.add_argument('--dt',type=float,required=True);a.add_argument('--T',type=float,required=True);a.add_argument('--out',required=True);a.add_argument('--prior');a.add_argument('--sample-step',type=float,default=.01);a=a.parse_args()
 seed=json.load(open(a.seed));assert canonical(seed['modes'])==seed['field_sha'];N=a.N;dt=a.dt;T=a.T;nu=a.nu;assert nu>=0;K=(N-1)//3;ks,q=mesh(N);mask=(abs(ks[0])<=K)&(abs(ks[1])<=K)&(abs(ks[2])<=K);out=Path(a.out);out.mkdir(parents=True,exist_ok=True);fields=out/'fields';fields.mkdir(exist_ok=True)
 def rhs(v):
  n=project(ft(cross(real(v),real(curl(v,ks)))),ks,q);n[:,~mask]=0.;return n-nu*q*v
 rows=[];dense=[];T0=0.;base=0
 if a.prior:
  old=json.load(open(a.prior));assert old['N']==N and old['dt']==dt and old['field_sha']==seed['field_sha'] and old['nu']==nu;T0=old['T'];base=round(T0/dt);rows=old['rows'];dense=old['dense'];f=fields/rows[-1]['field_file']
  with open(f,'rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==rows[-1]['field_sha']
  with np.load(f) as z:uh=z['uh'];assert abs(float(z['t'])-T0)<1e-13
  print('EULER_OWN_ANCHOR_VERIFIED',N,dt,T0,rows[-1]['field_sha'],flush=True)
 else:uh=embed(seed['modes'],N)
 n=round((T-T0)/dt);stride=round(a.sample_step/dt);assert n%stride==0 and abs(n*dt-(T-T0))<1e-12
 for i in range(n+1):
  t=T0+i*dt;k1=rhs(uh);mm=np.sum(abs(uh)**2,axis=0);U=float(np.sum(mm));Z=float(np.sum(q*mm));AA=float(np.sum(q*q*mm));stretch=float(np.real(np.sum(q*np.conj(uh)*k1)))+nu*AA
  cfl=dt*float(np.max(np.sqrt(np.sum(real(uh)**2,axis=0))))*N/(2*np.pi);tail=float(np.sum((q*q*mm)[(abs(ks[0])>=K-1)|(abs(ks[1])>=K-1)|(abs(ks[2])>=K-1)])/max(AA,1e-300))
  if i>0 or not a.prior:dense.append(dict(t=t,U=U,Z=Z,A=AA,P=stretch,H2_edge=tail,cfl=cfl))
  if i%stride==0 and (i>0 or not a.prior):
   r=physical(uh,N,K,t,nu);assert max(abs(r['U']-U),abs(r['Z']-Z),abs(r['A']-AA),abs(r['P']-stretch))<1e-7*max(AA,1.)
   path=fields/f'state_{base+i:06d}.npz';np.savez_compressed(path,uh=uh,t=t,N=N,dt=dt)
   with open(path,'rb') as f:r['field_sha']=hashlib.file_digest(f,'sha256').hexdigest()
   r['field_file']=path.name;rows.append(r);print('VISCOSITY_LADDER_ACTUAL_SAMPLE',N,dt,t,r['U'],r['P'],r['K'],r['Kprime'],r['pw'],r['Kprime_error'],flush=True)
  if i==n:break
  k2=rhs(uh+dt*k1/2);k3=rhs(uh+dt*k2/2);k4=rhs(uh+dt*k3)
  uh=project(uh+dt*(k1+2*k2+2*k3+k4)/6,ks,q);uh[:,~mask]=0.;assert cfl<.2 and np.isfinite(uh).all()
 tt=np.array([r['t'] for r in rows]);dtt=np.diff(tt)
 def summ(v):
  v=np.array(v);tr=lambda x:dtt*(x[:-1]+x[1:])/2
  return dict(initial=float(v[0]),last=float(v[-1]),minimum=float(np.min(v)),maximum=float(np.max(v)),signed=float(np.sum(tr(v))),positive=float(np.sum(tr(np.maximum(v,0.)))),negative=float(np.sum(tr(np.minimum(v,0.)))))
 integ={k:summ([r[k] for r in rows]) for k in ('U','Uprime','Z','Zprime','A','A_prime','P','Pprime','B','Bprime','Bprime_error','K','Kprime','Cp','Cpprime','physical_viscous_stock','physical_viscous_stock_prime','B_prod','Db','Dbprime','I','Iprime','p0','pw','pb','native_omitted_N_H2_relative')}
 for k in (rows[0]['Kprime_terms'] if nu==0 else []):integ['Kprime.'+k]=summ([r['Kprime_terms'][k] for r in rows])
 for k in ('p0_t','pw_t','p0_t_error','pw_t_error'):integ['pressure_jerk.'+k]=summ([r['pressure_jerk'][k] for r in rows])
 integ['K_endpoint_error']=rows[-1]['K']-rows[0]['K']-integ['Kprime']['signed'];integ['B_endpoint_error']=rows[-1]['B']-rows[0]['B']-integ['Bprime']['signed']
 r=dict(scope='Actual periodic finite Galerkin physical NS/Euler at declared fixed ν, identical frozen initial field and RK4; all K, pressure, B, moments are physical units without any 1/ν or NS activation/energy-clock diagnostic. Full NS/Euler pressure tangent on padded grids, native omitted modes measured. No continuum Euler/NS regularity claim.',field_sha=seed['field_sha'],nu=nu,N=N,K=K,dt=dt,T=T,T0=T0,rows=rows,dense=dense,integrals=integ,gates=dict(U_relative_max=max(abs(x['U']-dense[0]['U'])/dense[0]['U'] for x in dense), energy_balance_residual=float(dense[-1]['U']-dense[0]['U']+2*nu*np.trapezoid([q['Z'] for q in dense],[q['t'] for q in dense])), periodic_small_Z_gate_sampled=(next((q['t'] for q in dense if q['Z']<=nu*nu/52),None) if nu>0 else None),max_H2_edge=max(x['H2_edge'] for x in dense),max_cfl=max(x['cfl'] for x in dense)))
 json.dump(r,open(out/'report.json','w'),sort_keys=True)
 print('VISCOSITY_LADDER_ACTUAL_FINAL',json.dumps({k:v for k,v in r.items() if k not in ('dense','rows')}),flush=True)
if __name__=='__main__':main()
