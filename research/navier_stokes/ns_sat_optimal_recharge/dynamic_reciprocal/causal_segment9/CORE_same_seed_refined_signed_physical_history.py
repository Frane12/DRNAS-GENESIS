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
 # Padded full quadratic/cubic supports, sequential contractions avoid 27-component Hessian arrays.
 Nd=max(96,((6*K+1+15)//16)*16);ks,q=mesh(Nd);kh=fft.fftfreq(N,1/N).astype(int);idx=np.flatnonzero(abs(kh)<=K)
 Uhat=np.zeros((3,Nd,Nd,Nd),complex)
 Uhat[:,kh[idx,None,None]%Nd,kh[None,idx,None]%Nd,kh[None,None,idx]%Nd]=uh[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]
 u=real(Uhat);wh=curl(Uhat,ks);w=real(wh);raw=ft(cross(u,w));mask2=q>4*(3*K*K)+1e-9;mask3=q>9*(3*K*K)+1e-9
 assert np.linalg.norm(raw[:,mask2])<1e-9*max(1.,np.linalg.norm(raw));raw[:,mask2]=0.
 Nfull=project(raw,ks,q);del raw
 native=(abs(ks[0])<=K)&(abs(ks[1])<=K)&(abs(ks[2])<=K)
 H2=q*q*np.sum(abs(Nfull)**2,axis=0);omitted=float(np.sqrt(np.sum(H2[~native])/max(np.sum(H2),1e-300)));del H2
 ut=Nfull-nu*q*Uhat;del Nfull
 wt=curl(ut,ks);wtp=real(wt);utp=real(ut);U=mean(np.sum(u*u,axis=0));Up=2*mean(np.sum(u*utp,axis=0));del utp,u
 Z=mean(np.sum(w*w,axis=0));Zp=2*mean(np.sum(w*wtp,axis=0));A=float(np.sum(q*q*np.sum(abs(Uhat)**2,axis=0)))
 assert abs(Up+2*nu*Z)<1e-9*max(1.,abs(Up))
 G=np.empty((3,3,Nd,Nd,Nd));Gt=np.empty_like(G)
 for i in range(3):
  for j in range(3):
   G[i,j]=real(1j*ks[j]*Uhat[i]);Gt[i,j]=real(1j*ks[j]*ut[i])
 del ut
 Qv=np.zeros_like(w);Qt=np.zeros_like(w)
 for i in range(3):
  for j in range(3):
   Qv[i]+=.5*(G[i,j]+G[j,i])*w[j]
   Qt[i]+=.5*((Gt[i,j]+Gt[j,i])*w[j]+(G[i,j]+G[j,i])*wtp[j])
 pfield=np.sum(w*Qv,axis=0);pfieldt=np.sum(wtp*Qv+w*Qt,axis=0);q2=np.sum(Qv*Qv,axis=0);del Qt
 stretch=mean(pfield);stretch_t=mean(pfieldt);assert abs(Zp-2*(stretch-nu*A))<1e-9*max(1.,abs(Zp))
 # True viscous directional derivative of centered covariance, not inferred from actual net.
 wd=real(-nu*q*wh);pfieldd=2*np.sum(wd*Qv,axis=0)
 if nu:
  for i in range(3):
   for j in range(3):pfieldd+=w[i]*w[j]*real(-nu*q*(1j*ks[j]*Uhat[i]))
 vs=Qv-(stretch/Z)*w;vS2=np.sum(vs*vs,axis=0);covariance=np.array([[mean(vs[i]*vs[j])/Z for j in range(3)] for i in range(3)]);cov_eig=np.linalg.eigvalsh(covariance);del vs,Qv
 Z_d=2*mean(np.sum(w*wd,axis=0));P_d=mean(pfieldd)
 # Full signed pressure Hessian and true Eulerian pressure tangent from differentiated Poisson.
 ph=ft(np.einsum('ij...,ji...->...',G,G));ph[mask2]=0.;ph=np.divide(ph,q,out=np.zeros_like(ph),where=q>0)
 pth=ft(2*np.einsum('ij...,ji...->...',G,Gt));assert np.linalg.norm(pth[mask3])<1e-9*max(1.,np.linalg.norm(pth));pth[mask3]=0.;pth=np.divide(pth,q,out=np.zeros_like(pth),where=q>0)
 del G,Gt,Uhat
 zpa=np.zeros_like(pfield);zpat=np.zeros_like(pfield)
 for i in range(3):
  for j in range(3):
   hp=real(-ks[i]*ks[j]*ph);hpt=real(-ks[i]*ks[j]*pth)
   zpa-=w[i]*hp*w[j]/Z;zpat-=(2*wtp[i]*hp*w[j]+w[i]*hpt*w[j])/Z
 del ph,pth,hp,hpt
 zpat-=zpa*Zp/Z
 rho=np.sum(w*w,axis=0)/Z;r=rho+EPS;b=np.log1p(rho/EPS);B=mean(rho*b);W=b-B;C0=mean(rho-EPS*b);Be=mean(r*b-rho);assert Be>0
 density=dict(rho_volume_quantiles={str(k):float(v) for k,v in zip((50,90,99,99.9),np.percentile(rho,(50,90,99,99.9)))},rho_grid_max=float(np.max(rho)),omega_grid_max=math.sqrt(float(np.max(rho))*Z),rho_mass_above={str(k):mean(rho*(rho>=k)) for k in (1,4,16,64)},rho_volume_above={str(k):mean(rho>=k) for k in (1,4,16,64)},scale_c=Z/U,scale_m=A/Z,scope='Actual padded-grid density/max proxies, not certified continuum L-infinity')
 rhot=2*np.sum(w*wtp,axis=0)/Z-rho*Zp/Z;bt=rhot/r;Bp=mean((b+rho/r)*rhot)
 j=pfield/Z;jt=pfieldt/Z-j*Zp/Z;p=stretch/Z;pt=stretch_t/Z-p*Zp/Z
 hp=j-p*rho;hpt=jt-pt*rho-p*rhot;Cp=mean(b*hp);Cpt=mean(bt*hp+b*hpt)
 rhod=2*np.sum(w*wd,axis=0)/Z-rho*Z_d/Z;bd=rhod/r;jd=pfieldd/Z-j*Z_d/Z;pd=P_d/Z-p*Z_d/Z;Cpd=mean(bd*hp+b*(jd-pd*rho-p*rhod))
 del wd,pfieldd,rhod,bd,jd
 p0=mean(zpa);pw=mean(W*zpa);pb=mean(b*zpa);p0t=mean(zpat);pwt=mean((bt-Bp)*zpa+W*zpat)
 parts=dict(q2=mean(W*q2/Z),pressure=pw,mean_drift=-4*p*Cp,positive_covariance=2*mean(hp*hp/r),viscous_directional=Cpd)
 Cperr=Cpt-sum(parts.values());assert abs(Cperr)<5e-8*max(1.,abs(Cpt))
 Beprime=mean(b*rhot);Rg_var=mean(W*vS2/Z);Rg_cov=2*mean(hp*hp/r);Rg=Rg_var+Rg_cov;Rgeom_weight=mean((b-C0)*vS2/Z)/Be;Rgeom_cov=Rg_cov/Be;Rgeom=Rgeom_weight+Rgeom_cov;Vs_over_Z=mean(vS2)/Z;del vS2
 # Signed local geometric expansion/compression, with fixed instantaneous actual pfield sign mask.
 signed_geo=dict(P_positive=mean(np.maximum(pfield,0.)),P_negative=mean(np.minimum(pfield,0.)),pressure_in_positive_stretch=mean(zpa*(pfield>0)),pressure_in_negative_stretch=mean(zpa*(pfield<0)),pfield_zero_mass=mean(pfield==0))
 q2global=mean(q2);g=hp+nu*(A/Z)*rho
 del pfieldt,pfield,zpa,zpat,q2,hp,hpt,j,jt
 # Sequential spatial derivative blocks: D_b, I, true gradients and their full tangent.
 df=np.zeros_like(rho);dft=np.zeros_like(rho);gr=np.empty((3,Nd,Nd,Nd));grt=np.empty_like(gr);At=0.
 for a in range(3):
  dw=real(1j*ks[a]*wh);dwt=real(1j*ks[a]*wt)
  wdd=np.sum(dw*dw,axis=0);wddt=2*np.sum(dw*dwt,axis=0);df+=wdd/Z;dft+=wddt/Z;At+=mean(wddt)
  gr[a]=2*np.sum(w*dw,axis=0)/Z;grt[a]=2*np.sum(wtp*dw+w*dwt,axis=0)/Z-gr[a]*Zp/Z
  del dw,dwt,wdd,wddt
 dft-=df*Zp/Z
 Db=mean(b*df);Dbt=mean(bt*df+b*dft);gr2=np.sum(gr*gr,axis=0);I=mean(gr2/r);It=mean(2*np.sum(gr*grt,axis=0)/r-gr2*rhot/(r*r));I0=mean(gr2/(r*r))
 k=(stretch-nu*A)/Z;g-=nu*df
 Berr=Bp-(2*(Cp+nu*(A/Z*B+Db+I/2))-2*nu*I-4*nu*Db+2*mean(g*rho/r)-nu*EPS*I0)
 stock=nu*(A/Z*B+Db+I/2);stockt=nu*((At/Z-A*Zp/(Z*Z))*B+A*Bp/Z+Dbt+It/2)
 Kphys=Cp+stock;Kt=Cpt+stockt
 # Raw common physical-time geometric recoil, GENESIS archive0fd98653; no 1/nu.
 D=Db+I/2;m=A/Z;de=nu*D/Be;x=Kphys/Be;xp=(Kt-x*Beprime)/Be;p_x=p+x;Qgeom=p_x*p_x+x*x;Qmin=p*p/2;ze=p0+pw/Be;zet=p0t+pwt/Be-pw*Beprime/(Be*Be);factor=2*k+2*x-4*de;Je=zet+factor*ze
 RK_viscous=Cpd+stockt+2*k*Kphys-2*p*Cp;Vp_nu=pd;geom_viscous=RK_viscous/Be+Vp_nu+(2*nu*m+4*de)*x
 geom_net=ze+Rgeom-Qgeom+geom_viscous;geom_error=pt+xp-geom_net;Beerror=Beprime-(2*Kphys-4*nu*D)
 assert abs(geom_error)<5e-8*max(1.,abs(geom_net)) and abs(Beerror)<5e-8*max(1.,abs(Beprime)),dict(t=t,N=N,Nd=Nd,geom_error=geom_error,Beerror=Beerror,geom_direct=pt+xp,geom_net=geom_net,pprime=pt,xprime=xp,Rgeom=Rgeom,Qgeom=Qgeom,ze=ze,geom_viscous=geom_viscous,Cpprime_error=Cperr)
 geo=dict(C0=C0,Be=Be,Beprime=Beprime,Beprime_error=Beerror,p=p,pprime=pt,x=x,xprime=xp,p_plus_x=p_x,Qgeom=Qgeom,Qmin=Qmin,Rgeom=Rgeom,Rgeom_weighted=Rgeom_weight,Rgeom_covariance=Rgeom_cov,Vs_over_Z=Vs_over_Z,Rg=Rg,Rg_weighted=Rg_var,Rg_covariance=Rg_cov,de=de,z_e=ze,z_eprime=zet,J_e=Je,RK_viscous=RK_viscous,Vp_nu=Vp_nu,viscous_mean_return=(2*nu*m+4*de)*x,geom_viscous=geom_viscous,geom_net=geom_net,geom_direct=pt+xp,geom_identity_error=geom_error)
 d=dict(t=t,U=U,Uprime=Up,Z=Z,Zprime=Zp,A=A,A_prime=At,P=stretch,Pprime=stretch_t,k=k,B=B,Bprime=Bp,Bprime_error=Berr,K=Kphys,Kprime=Kt,Kprime_error=Cperr,Kprime_terms=None,Cp=Cp,Cpprime=Cpt,Cpprime_terms=parts,Cpprime_identity_error=Cperr,Db=Db,Dbprime=Dbt,I=I,Iprime=It,physical_viscous_stock=stock,physical_viscous_stock_prime=stockt,B_prod=U*Z,p0=p0,pw=pw,pb=pb,vorticity_q2=q2global,native_omitted_N_H2_relative=omitted,diag_grid=Nd,pressure_jerk={'p0_t':p0t,'pw_t':pwt,'p0_t_error':None,'pw_t_error':None},**signed_geo,**geo,density=density,centered_stretching_covariance=covariance.tolist(),centered_stretching_covariance_eigenvalues=cov_eig.tolist(),centered_stretching_rank1_fraction=(float(cov_eig[-1]/np.sum(cov_eig)) if np.sum(cov_eig)>0 else None),C0prime=Bp-Beprime)
 return d
def main():
 a=argparse.ArgumentParser();a.add_argument('--viscosity-jets',action='store_true');a.add_argument('--nu',type=float,required=True);a.add_argument('--seed',required=True);a.add_argument('--N',type=int,required=True);a.add_argument('--dt',type=float,required=True);a.add_argument('--T',type=float,required=True);a.add_argument('--out',required=True);a.add_argument('--prior');a.add_argument('--sample-step',type=float,default=.01);a=a.parse_args()
 seed=json.load(open(a.seed));assert canonical(seed['modes'])==seed['field_sha'];N=a.N;dt=a.dt;T=a.T;nu=a.nu;assert nu>=0 and (not a.viscosity_jets or nu==0);jets=a.viscosity_jets;K=(N-1)//3;ks,q=mesh(N);mask=(abs(ks[0])<=K)&(abs(ks[1])<=K)&(abs(ks[2])<=K);out=Path(a.out);out.mkdir(parents=True,exist_ok=True);fields=out/'fields';fields.mkdir(exist_ok=True)
 def rhs(v):
  n=project(ft(cross(real(v),real(curl(v,ks)))),ks,q);n[:,~mask]=0.;return n-nu*q*v
 def jet_rhs(v,aa,bb):
  # Rotational form exact derivative of fully projected advective nonlinearity.
  x,y,z=real(v),real(aa),real(bb);wv,wa,wb=real(curl(v,ks)),real(curl(aa,ks)),real(curl(bb,ks))
  n=project(ft(cross(x,wv)),ks,q)
  na=project(ft(cross(y,wv)+cross(x,wa)),ks,q)-q*v
  nb=project(ft(cross(z,wv)+cross(x,wb)+2*cross(y,wa)),ks,q)-2*q*aa
  for a in (n,na,nb):a[:,~mask]=0.
  return (n,na,nb)
 rows=[];dense=[];T0=0.;base=0
 if a.prior:
  old=json.load(open(a.prior));assert old['N']==N and old['dt']==dt and old['field_sha']==seed['field_sha'] and old['nu']==nu and old.get('viscosity_jets',False)==jets;T0=old['T'];base=round(T0/dt);rows=old['rows'];dense=old['dense'];f=fields/rows[-1]['field_file']
  with open(f,'rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==rows[-1]['field_sha']
  with np.load(f) as z:
   uh=z['uh'];assert abs(float(z['t'])-T0)<1e-13
   if jets:ja,jb=z['a_hat'],z['b_hat']
  print('REFINED_OWN_ANCHOR_VERIFIED',N,dt,T0,rows[-1]['field_sha'],flush=True)
 else:
  uh=embed(seed['modes'],N)
  if jets:ja=np.zeros_like(uh);jb=np.zeros_like(uh)
 n=round((T-T0)/dt);stride=round(a.sample_step/dt);assert n%stride==0 and abs(n*dt-(T-T0))<1e-12
 for i in range(n+1):
  t=T0+i*dt
  if jets:kjet1=jet_rhs(uh,ja,jb);k1=kjet1[0]
  else:k1=rhs(uh)
  mm=np.sum(abs(uh)**2,axis=0);U=float(np.sum(mm));Z=float(np.sum(q*mm));AA=float(np.sum(q*q*mm));stretch=float(np.real(np.sum(q*np.conj(uh)*k1)))+nu*AA
  cfl=dt*float(np.max(np.sqrt(np.sum(real(uh)**2,axis=0))))*N/(2*np.pi);tail=float(np.sum((q*q*mm)[(abs(ks[0])>=K-1)|(abs(ks[1])>=K-1)|(abs(ks[2])>=K-1)])/max(AA,1e-300))
  if i>0 or not a.prior:dense.append(dict(t=t,U=U,Z=Z,A=AA,P=stretch,H2_edge=tail,cfl=cfl))
  if i%stride==0 and (i>0 or not a.prior):
   r=physical(uh,N,K,t,nu);assert max(abs(r['U']-U),abs(r['Z']-Z),abs(r['A']-AA),abs(r['P']-stretch))<1e-7*max(AA,1.)
   path=fields/f'state_{base+i:06d}.npz'
   if jets:
    def H2(x):return float(np.sqrt(np.sum(q*q*np.sum(abs(x)**2,axis=0))))
    vn=H2(uh);refnu=seed['chosen']['nu'];forecast={}
    for lev,nv in [('quarter',refnu/4),('nu0',refnu),('quadruple',4*refnu)]:
     forecast[lev]=dict(nu=nv,relative_first=nv*H2(ja)/vn,relative_second=H2(nv*ja+.5*nv*nv*jb)/vn)
    r['viscosity_tangent']=dict(a_H2=H2(ja),b_H2=H2(jb),v_H2=vn,forecast=forecast)
    np.savez_compressed(path,uh=uh,a_hat=ja,b_hat=jb,t=t,N=N,dt=dt)
   else:np.savez_compressed(path,uh=uh,t=t,N=N,dt=dt)
   with open(path,'rb') as f:r['field_sha']=hashlib.file_digest(f,'sha256').hexdigest()
   r['field_file']=path.name;rows.append(r);print('REFINED_VISCOUS_EULER_ACTUAL_SAMPLE',N,dt,t,r['U'],r['P'],r['K'],r['Kprime'],r['pw'],r['Kprime_error'],flush=True)
  if i==n:break
  if jets:
   state=(uh,ja,jb);kjet2=jet_rhs(*(v+dt*k/2 for v,k in zip(state,kjet1)));kjet3=jet_rhs(*(v+dt*k/2 for v,k in zip(state,kjet2)));kjet4=jet_rhs(*(v+dt*k for v,k in zip(state,kjet3)))
   updates=[project(v+dt*(a+2*b+2*c+d)/6,ks,q) for v,a,b,c,d in zip(state,kjet1,kjet2,kjet3,kjet4)]
   for v in updates:v[:,~mask]=0.;assert np.isfinite(v).all()
   uh,ja,jb=updates
   del state,kjet2,kjet3,kjet4,updates
  else:
   k2=rhs(uh+dt*k1/2);k3=rhs(uh+dt*k2/2);k4=rhs(uh+dt*k3)
   uh=project(uh+dt*(k1+2*k2+2*k3+k4)/6,ks,q);uh[:,~mask]=0.
  assert cfl<.2 and np.isfinite(uh).all()
 tt=np.array([r['t'] for r in rows]);dtt=np.diff(tt)
 def summ(v):
  v=np.array(v);tr=lambda x:dtt*(x[:-1]+x[1:])/2
  return dict(initial=float(v[0]),last=float(v[-1]),minimum=float(np.min(v)),maximum=float(np.max(v)),signed=float(np.sum(tr(v))),positive=float(np.sum(tr(np.maximum(v,0.)))),negative=float(np.sum(tr(np.minimum(v,0.)))))
 integ={k:summ([r[k] for r in rows]) for k in ('U','Uprime','Z','Zprime','A','A_prime','P','Pprime','B','Bprime','Bprime_error','K','Kprime','Cp','Cpprime','physical_viscous_stock','physical_viscous_stock_prime','B_prod','Db','Dbprime','I','Iprime','p0','pw','pb','native_omitted_N_H2_relative')}
 for k in rows[0]['Cpprime_terms']:integ['Cpprime.'+k]=summ([r['Cpprime_terms'][k] for r in rows])
 for k in ('P_positive','P_negative','pressure_in_positive_stretch','pressure_in_negative_stretch','Cpprime_identity_error','Be','Beprime','Beprime_error','p','pprime','x','xprime','p_plus_x','Qgeom','Qmin','Rgeom','Rgeom_weighted','Rgeom_covariance','Vs_over_Z','Rg','de','z_e','z_eprime','J_e','RK_viscous','Vp_nu','viscous_mean_return','geom_viscous','geom_net','geom_direct','geom_identity_error'):integ[k]=summ([r[k] for r in rows])
 for k in ('p0_t','pw_t'):integ['pressure_jerk.'+k]=summ([r['pressure_jerk'][k] for r in rows])
 integ['K_endpoint_error']=rows[-1]['K']-rows[0]['K']-integ['Kprime']['signed'];integ['B_endpoint_error']=rows[-1]['B']-rows[0]['B']-integ['Bprime']['signed']
 r=dict(scope='Actual periodic finite Galerkin physical NS/Euler at declared fixed ν, identical frozen initial field and RK4; all K, pressure, B, moments are physical units without any 1/ν or NS activation/energy-clock diagnostic. Full NS/Euler pressure tangent from differentiated Poisson on cubic padded grids; pressure material commutator check not computed at high grids. Native omitted modes measured and raw C_p derivative split independently verified. No continuum Euler/NS regularity claim.',field_sha=seed['field_sha'],nu=nu,viscosity_jets=jets,N=N,K=K,dt=dt,T=T,T0=T0,rows=rows,dense=dense,integrals=integ,gates=dict(U_relative_max=max(abs(x['U']-dense[0]['U'])/dense[0]['U'] for x in dense), energy_balance_residual=float(dense[-1]['U']-dense[0]['U']+2*nu*np.trapezoid([q['Z'] for q in dense],[q['t'] for q in dense])), periodic_small_Z_gate_sampled=(next((q['t'] for q in dense if q['Z']<=nu*nu/52),None) if nu>0 else None),max_H2_edge=max(x['H2_edge'] for x in dense),max_cfl=max(x['cfl'] for x in dense)))
 json.dump(r,open(out/'report.json','w'),sort_keys=True)
 print('REFINED_VISCOUS_EULER_ACTUAL_FINAL',json.dumps({k:v for k,v in r.items() if k not in ('dense','rows')}),flush=True)
if __name__=='__main__':main()
