#!/usr/bin/env python3
"""Actual 3D periodic NS stress test inspired by CORE shear/covariance family.
Frozen finite-mode initial field, no outcome tuning. Distinct from proven R3 family."""
import argparse,json,math,hashlib,os
import numpy as np
from scipy import fft
import P4_first100_center_dimensionless_alpha_bridge as A
import P4_first100_center_pressure_oscillator as P
from P4_first100_center_orientation_pair_variation import real,curl,cross,mean
EPS=1/16;CHI0=1000.;K0=6
def mesh(N):
 k=fft.fftfreq(N,1/N);ks=np.meshgrid(k,k,k,indexing='ij',sparse=True);q=sum(x*x for x in ks);return ks,q
def ft(a):return fft.fftn(a,axes=(-3,-2,-1),norm='forward',workers=1)
def project(a,ks,q):
 d=sum(ks[i]*a[i] for i in range(3));d=np.divide(d,q,out=np.zeros_like(d),where=q>0)
 b=np.stack([a[i]-ks[i]*d for i in range(3)]);b[:,0,0,0]=0.;return b
def simple(uh,ks,q):
 u=real(uh);wh=curl(uh,ks);w=real(wh);S=np.array([[.5*real(1j*(ks[j]*uh[i]+ks[i]*uh[j])) for j in range(3)] for i in range(3)])
 U=mean(np.sum(u*u,axis=0));Z=mean(np.sum(w*w,axis=0));AA=float(np.sum(q*q*np.sum(abs(uh)**2,axis=0)))
 j=np.einsum('i...,ij...,j...->...',w,S,w)/Z;P0=mean(j)*Z
 rho=np.sum(w*w,axis=0)/Z;b=np.log1p(rho/EPS);B=mean(rho*b);Cp=mean((b-B)*j)
 G=np.array([[real(1j*ks[j]*uh[i]) for j in range(3)] for i in range(3)])
 ph=ft(np.einsum('ij...,ji...->...',G,G));ph=np.divide(ph,q,out=np.zeros_like(ph),where=q>0);Hp=np.array([[real(-ks[i]*ks[j]*ph) for j in range(3)] for i in range(3)])
 zp=-np.einsum('i...,ij...,j...->...',w,Hp,w)/Z
 return dict(U=U,Z=Z,A=AA,P=P0,Cp=Cp,p0=mean(zp),pw=mean((b-B)*zp),pb=mean(b*zp),B=B)
def canonical(rows):return hashlib.sha256(json.dumps(rows,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def initial(outpath):
 N=48;ks,q=mesh(N);a=2*np.pi*np.arange(N)/N;x,y,z=np.meshgrid(a,a,a,indexing='ij',sparse=True);shape=(N,N,N)
 X0=np.cos(x)**2;Y0=np.cos(y)**2;rho0=X0+Y0;r=rho0+EPS;b0=np.log1p(rho0/EPS);B0=mean(rho0*b0);H0=b0-B0+2*Y0/r
 f=-np.cos(x)*np.sin(y);Hbar=mean(f*f*H0)/mean(f*f);var=mean(f*f*(H0-Hbar)**2)/mean(f*f)
 e=.2*var/(abs(Hbar)+1);w1=f*(Hbar-H0+e)
 bump=np.exp(4*(np.cos(x-np.pi/4)+np.cos(y)-2))-np.exp(4*(np.cos(x+np.pi/4)+np.cos(y)-2))
 mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(k)<=K0 for k in ks)))
 candidates=[]
 # Fixed preflight grid, no time evolution or outcome tuning.
 for eta in (.05,.1,.2):
  for gamma in (.03,.06,.12):
   for delta in (.0003,.001,.003,.01):
    u=np.stack([np.broadcast_to(np.sin(y)+1e-5*np.sin(y+z),shape),np.broadcast_to(delta*np.sin(x)+1e-5*np.sin(x+z),shape),np.broadcast_to(np.sin(x)+eta*bump+gamma*w1+1e-5*np.sin(x+y),shape)])
    uh=project(ft(u),ks,q);uh[:,~mask]=0.
    m=simple(uh,ks,q);nu=m['P']/(m['A']+CHI0*m['Z']**2/m['U']) if m['P']>0 else 0
    m.update(eta=eta,gamma=gamma,delta=delta,nu=nu)
    good=m['P']>1e-5 and m['Cp']<-1e-4 and m['p0']>1e-8 and m['pb']>1e-8 and nu>0
    # Prefer strong actual negative covariance and smallest pressure/its square storage.
    score=(-m['Cp'])**2/(m['pb']+1e-30) if good else -1
    candidates.append((score,m,uh.copy()))
 for v in candidates:
  print('CORE_STRESS_INITIAL_CANDIDATE',json.dumps(dict(score=v[0],**v[1])),flush=True)
 good=[x for x in candidates if x[0]>0];assert good, 'no initially admissible seed; no evolution claims'
 score,m,uh=max(good,key=lambda x:x[0]);rows=[]
 for i,j,k in np.argwhere(np.any(abs(uh)>0,axis=0)):
  kk=[int(fft.fftfreq(N,1/N)[m]) for m in (i,j,k)];rows.append([kk,[[float(v.real),float(v.imag)] for v in uh[:,i,j,k]]])
 rows.sort(key=lambda x:x[0]);sha=canonical(rows)
 out=dict(scope='Initial-only deterministic frozen moderate periodic 3D finite-mode field; true 3D perturbation 1e-5. Derived from CORE shear/covariance smooth seed but not its exact R3 localization. No dynamic outcomes used for selection.',field_sha=sha,modes=rows,chosen=m,score=score,epsilon=EPS,chi0_target=CHI0,K0=K0,Hbar=Hbar,e=e)
 json.dump(out,open(outpath,'w'),sort_keys=True)
 print('CORE_STRESS_SEED_FROZEN',json.dumps({k:v for k,v in out.items() if k!='modes'}),flush=True)
def embed(rows,N):
 uh=np.zeros((3,N,N,N),complex)
 for k,v in rows:uh[:,k[0]%N,k[1]%N,k[2]%N]=[complex(*x) for x in v]
 return uh
def diag(uh,N,K,t,nu):
 Nd=((6*K+1+15)//16)*16;ks,q=mesh(Nd);kh=fft.fftfreq(N,1/N).astype(int);idx=np.flatnonzero(abs(kh)<=K)
 U=np.zeros((3,Nd,Nd,Nd),complex)
 U[:,kh[idx,None,None]%Nd,kh[None,idx,None]%Nd,kh[None,None,idx]%Nd]=uh[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]
 # Exact finite support of full Galerkin state; all generated nonlinear modes kept in diagnostic grid.
 d=([U,0*U,0*U,0*U,0*U],ks,q,np.stack(np.broadcast_arrays(*ks)),[],[],K,3*K*K)
 A.NU=P.NU=nu;A.EPS=P.EPS=EPS
 r=A.sample(d,Nd,0.);pp=P.pressure(d,Nd,0.,r);r.update(P.reduce(r,pp));r['t']=t
 # Native Galerkin omitted nonlinear derivative, not silently equated to full PDE tangent.
 raw=ft(cross(real(U),real(curl(U,ks))));ns=project(raw,ks,q)
 mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(k)<=K for k in ks)))
 total=float(np.sum(q*q*np.sum(abs(ns)**2,axis=0)));omitted=float(np.sum((q*q*np.sum(abs(ns)**2,axis=0))[~mask]))
 r['native_omitted_N_H2_relative']=math.sqrt(omitted/max(total,1e-300));r['diagnostic_grid']=Nd
 # Actual shifted augmented ledger including activation, all signed reaction coefficients.
 k=.2;xi=r['xi'];X=r['X'];chi=r['chi'];z=r['z'];Lstar=r['L_star'];B_s=r['Bprime']/r['sprime']/r['B'];Jz=r['J0']+r['JW']-Lstar*r['y']+r['p_hat']*r['Estar']
 F=X+k*r['H']+1/(2*k);S=xi*F
 D_z=xi*(k*(2+3*chi)-1)*max(z,0);D_minus=xi*(1+k*X)*max(-z,0);D_X=xi*(1+k*(1+chi+B_s))*X*X
 net=r['augmented']+r['xi_s']/(2*k)
 rhs=sum(r['transformed_Rb'].values())-xi*z-xi*(1+chi+Lstar)*X+k*xi*(Jz if z>0 else 0)+k*xi*X*(r['RX']-r['p_hat'])+r['xi_s']*F
 G=chi-1-math.log(chi) if chi>1 else 0.
 r.update(Splus=S,G=G,F=F,D_z=D_z,D_minus=D_minus,D_X=D_X,R_aug=rhs,net_shifted=net,shifted_identity_residual=rhs-net-D_z-D_minus-D_X,J_z=Jz,Cp=r['bh']-nu*r['A']*r['B']/r['Z'] if 'A' in r else r['K']-nu*(r['Db']+r['I']/2)-nu*float(np.sum(q*q*np.sum(abs(U)**2,axis=0)))*r['B']/r['Z'])
 return r
def evolve(seed,N,dt,T,sample_step,out,fielddir,prior=None):
 x=json.load(open(seed));assert canonical(x['modes'])==x['field_sha'];nu=x['chosen']['nu'];K=(N-1)//3;assert K>=K0
 ks,q=mesh(N);mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(k)<=K for k in ks)));uh=embed(x['modes'],N)
 def rhs(v):
  w=curl(v,ks);n=project(ft(cross(real(v),real(w))),ks,q);n[:,~mask]=0.
  return n-nu*q*v
 rows=[];dense=[];M=0;U0=None;T0=0.;step0=0;prior_record=None;os.makedirs(fielddir,exist_ok=True)
 if prior is not None:
  old=json.load(open(prior));assert old['field_sha']==x['field_sha'] and old['N']==N and old['dt']==dt and old['nu']==nu
  T0=old['T'];step0=round(T0/dt);assert T>T0 and len(old['dense'])==step0+1
  rows=old['rows'];dense=old['dense'];U0=dense[0]['U'];C0=dense[0]['product'];M=dense[-1]['record'];prior_record=old['record']
  terminal=os.path.join(fielddir,rows[-1]['field_file']);assert abs(rows[-1]['t']-T0)<1e-12
  with open(terminal,'rb') as hh:assert hashlib.file_digest(hh,'sha256').hexdigest()==rows[-1]['field_sha']
  with np.load(terminal) as src:uh=src['uh'];assert abs(float(src['t'])-T0)<1e-12
  print('CORE_STRESS_OWN_ANCHOR_VERIFIED',N,dt,T0,rows[-1]['field_sha'],flush=True)
 nstep=round((T-T0)/dt);stride=round(sample_step/dt);assert abs(nstep*dt-(T-T0))<1e-12 and abs(stride*dt-sample_step)<1e-12 and nstep%stride==0
 # Every native accepted time, not only diagnostic endpoints. No reset.
 for i in range(nstep+1):
  t=T0+i*dt;mom=np.sum(abs(uh)**2,axis=0);U=float(np.sum(mom));Z=float(np.sum(q*mom));AA=float(np.sum(q*q*mom))
  k1=rhs(uh);Zp=float(2*np.real(np.sum(q*np.conj(uh)*k1)));Y=Zp/2;chi=U*Y/(nu*Z*Z)
  if i==0 and prior is None:U0=U;C0=U*Z
  C=U*Z;M=max(M,C);L=math.log(M/C0);s=math.log(U0/U)
  cfl=dt*float(np.max(np.sqrt(np.sum(real(uh)**2,axis=0))))*N/(2*np.pi)
  tail=float(np.sum((q*q*mom)[np.logical_or.reduce(np.broadcast_arrays(*(abs(k)>=max(1,K-1) for k in ks)))]))/max(AA,1e-300)
  if prior is None or i>0:dense.append(dict(t=t,U=U,Z=Z,A=AA,Y=Y,chi=chi,product=C,record=M,L=L,s=s,cfl=cfl,H2_edge_fraction=tail))
  if i%stride==0 and (prior is None or i>0):
   d=diag(uh,N,K,t,nu);d['native']=dense[-1]
   path=os.path.join(fielddir,f'state_{step0+i:05d}.npz');np.savez_compressed(path,uh=uh,t=t,N=N,K=K,nu=nu)
   with open(path,'rb') as hh:d['field_sha']=hashlib.file_digest(hh,'sha256').hexdigest()
   d['field_file']=os.path.basename(path);rows.append(d)
   print('CORE_STRESS_ACTUAL_SAMPLE',N,i,t,d['chi'],d['X'],d['z'],d['Splus'],d['net_shifted'],d['native_omitted_N_H2_relative'],flush=True)
  if i==nstep:break
  k2=rhs(uh+dt*k1/2);k3=rhs(uh+dt*k2/2);k4=rhs(uh+dt*k3)
  uh=uh+dt*(k1+2*k2+2*k3+k4)/6;uh[:,~mask]=0.
  assert cfl<.2 and np.isfinite(uh).all()
 # Signed numerical quadrature; no continuous record certification.
 times=np.array([r['t'] for r in rows]);dsdt=np.array([r['sprime'] for r in rows]);td=np.diff(times)
 def sumq(key):
  v=np.array([r[key] for r in rows]);f=v*dsdt;tr=lambda a:td*(a[:-1]+a[1:])/2
  return dict(signed=float(np.sum(tr(f))),positive=float(np.sum(tr(np.maximum(f,0.)))),negative=float(np.sum(tr(np.minimum(f,0.)))),initial=float(v[0]),last=float(v[-1]),minimum=float(np.min(v)),maximum=float(np.max(v)))
 keys=['Ibs','Splus','G','X','z','z_s','p_hat','y','H','E','D_z','D_minus','D_X','R_aug','net_shifted','shifted_identity_residual','J_z','z_jerk','z_B_return','z_cross','z_F1','H_activation','H_pressure','H_X','native_omitted_N_H2_relative','p0_t_error','pw_t_error']
 integ={k:sumq(k) for k in keys}
 prodlog=np.log([r['product']/C0 for r in dense]);pos=float(np.sum(np.maximum(np.diff(prodlog),0.)));L=dense[-1]['L'];O=max(0.,pos-L)
 G0=rows[0]['G'];G1=rows[-1]['G'];S0=rows[0]['Splus'];S1=rows[-1]['Splus'];Ib_sampled_telescope=G1-G0+L+O;Arecord=Ib_sampled_telescope+S1-S0-O
 augnet=integ['net_shifted']['signed'];deficit=L-(augnet-O)
 st=np.array([r['Splus'] for r in rows]);imin=int(np.argmin(st));recharge=imin>0 and imin<len(st)-1 and st[imin]<st[0] and st[-1]>st[imin]
 report=dict(scope='Actual periodic full 3D finite Galerkin trajectory RK4 fixed viscosity and identical frozen finite-mode initial field; full instantaneous NS pressure/material tangent on all native modes at padded diagnostic grids. Native omitted full tangent measured, not a continuum certificate. Sampled product record and positive recovery only. No R3 or infinite-history claim.',N=N,K=K,dt=dt,T=T,T0=T0,prior_record=prior_record,nu=nu,field_sha=x['field_sha'],seed=x['chosen'],dense=dense,rows=rows,integrals=integ,record=dict(L=L,O_sampled=O,positive_log_product_variation=pos,I_b_sampled_telescope=Ib_sampled_telescope,I_b_quadrature=integ['Ibs']['signed'],A_rec_sampled_telescope=Arecord,A_rec_net_quadrature=augnet-O,deficit_telescope=L-Arecord,deficit_quadrature=deficit,net_storage_endpoint=Ib_sampled_telescope+S1-S0,net_rhs_quadrature=augnet,net_rhs_minus_reaction=integ['R_aug']['signed']-sum(integ[z]['signed'] for z in ('D_z','D_minus','D_X'))),recharge=dict(observed_sampled_decline_refill=bool(recharge),min_t=rows[imin]['t'],first=float(st[0]),minimum=float(st[imin]),last=float(st[-1])),gates=dict(max_cfl=max(r['cfl'] for r in dense),max_H2_edge=max(r['H2_edge_fraction'] for r in dense),all_sample_chi_active=all(r['chi']>1 for r in dense),all_pressure_positive=all(r['z']>0 for r in rows),energy_monotone_samples=all(b['U']<=a['U']+1e-12 for a,b in zip(dense,dense[1:]))))
 json.dump(report,open(out,'w'),sort_keys=True)
 print('CORE_STRESS_FINAL',json.dumps({k:v for k,v in report.items() if k not in ('dense','rows')}),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['initial','evolve']);p.add_argument('--out',required=True);p.add_argument('--seed');p.add_argument('--prior');p.add_argument('--fields',default='fields');p.add_argument('--N',type=int);p.add_argument('--dt',type=float);p.add_argument('--T',type=float,default=.15);p.add_argument('--sample-step',type=float,default=.005);a=p.parse_args()
 if a.mode=='initial':initial(a.out)
 else:evolve(a.seed,a.N,a.dt,a.T,a.sample_step,a.out,a.fields,a.prior)
