"""Periodic full nonlinear Fourier-Galerkin RK4 + Lagrangian quadrature.
Material cells are initial cubes advected by the velocity; not vortex identification.
Particle interpolation and spectral truncation errors explicitly monitored.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.ndimage import map_coordinates
def main(a):
 n=a.n;m=a.particles;nu=a.nu;L=2*np.pi;dx=L/n
 k=np.fft.fftfreq(n,1/n); K=np.array(np.meshgrid(k,k,k,indexing="ij"))
 k2=np.sum(K*K,axis=0); safe=np.where(k2==0,1,k2); mask=np.all(abs(K)<n/3,axis=0)
 def F(x):return np.fft.fftn(x,axes=(-3,-2,-1))
 def R(x):return np.fft.ifftn(x,axes=(-3,-2,-1)).real
 def project(v):return (v-K*np.sum(K*v,axis=0)/safe)*mask
 def curl(v):return 1j*np.cross(K,v,axisa=0,axisb=0,axisc=0)
 def grad(v):return np.array([R(1j*K[j]*v) for j in range(3)])
 def rhs(v,detail=False):
  u=R(v);w=R(curl(v));h=F(np.cross(u,w,axisa=0,axisb=0,axisc=0))*mask
  vt=project(h)-nu*k2*v
  if detail:return vt,R(-1j*np.sum(K*h,axis=0)/safe)
  return vt
 def sample(field,X):
  coords=(X%L)/dx
  return np.stack([map_coordinates(f,coords,order=3,mode="grid-wrap",prefilter=True) for f in field.reshape((-1,n,n,n))]).reshape(field.shape[:-3]+(X.shape[1],))
 x,y,z=np.meshgrid(np.arange(n)*dx,np.arange(n)*dx,np.arange(n)*dx,indexing="ij")
 if a.kind=="tg":u=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),np.zeros_like(x)])
 elif a.kind=="shear":u=np.array([np.sin(y),np.zeros_like(x),np.zeros_like(x)])
 else:
  rng=np.random.default_rng(a.seed);u=np.zeros((3,n,n,n))
  for j in range(24):
   w=rng.integers(-4,5,3)
   if not np.any(w):continue
   b=rng.normal(size=3);b-=w*np.dot(b,w)/np.dot(w,w)
   u+=b[:,None,None,None]*np.cos(w[0]*x+w[1]*y+w[2]*z+rng.uniform(0,2*np.pi))
  u/=np.sqrt(np.mean(np.sum(u*u,axis=0)))
 u[0]+=a.boost
 v=project(F(u));X=np.array(np.meshgrid(*[(np.arange(m)+.5)*L/m]*3,indexing="ij")).reshape(3,-1)
 labels={}
 for b in (2,4,8):
  if m%b==0:
   ind=np.floor(X/L*b).astype(int);labels[b]=(ind[0]*b+ind[1])*b+ind[2]
 a.out.mkdir(parents=True,exist_ok=True)
 def diagnostics(t,v,X):
  u=R(v);wh=curl(v);w=R(wh);du=grad(v);dw=grad(wh);vt,B=rhs(v,True)
  advu=np.einsum("j...,ji...->i...",u,du);advw=np.einsum("j...,ji...->i...",u,dw)
  ac=R(vt)+advu;wc=R(curl(vt))+advw
  # B=p+e; p recovered in the rotational formulation.
  pa=-grad(F(B-np.sum(u*u,axis=0)/2));va=R(-nu*k2*v)
  st=np.einsum("j...,ji...->i...",w,du);wv=R(-nu*k2*wh)
  U,W,A,WD,PA,VA,ST,WV=[sample(f,X) for f in (u,w,ac,wc,pa,va,st,wv)]
  # Exact pointwise decomposition |grad omega|²=|grad a|²+a²|grad xi|² away from zeros.
  # At unresolved zeros assign all gradient norm to an explicit unclassified channel.
  amp=np.sqrt(np.sum(w*w,axis=0)); active=amp>1e-10*max(float(amp.max()),1e-30)
  xi=np.divide(w,amp,where=active,out=np.zeros_like(w))
  da=np.einsum("i...,ji...->j...",xi,dw)
  pa2=np.sum(da*da,axis=0); allp=np.sum(dw*dw,axis=(0,1))
  pd2=np.where(active,allp-pa2,0); pzero=np.where(active,0,allp)
  assert pd2.min()>-1e-9*max(float(allp.max()),1)
  strain=(du+np.swapaxes(du,0,1))/2
  # du[j,i]=partial_j u_i; symmetric strain same convention.
  stscalar=np.einsum("i...,ij...,j...->...",w,strain,w)
  Ggrid=float(np.mean(amp*amp));Pgrid=float(np.mean(allp));Igrid=float(np.mean(stscalar))
  Iplus=float(np.mean(np.maximum(stscalar,0)));Iminus=float(np.mean(np.maximum(-stscalar,0)))
  pA=float(pa2.mean());pD=float(pd2.mean());pZ=float(pzero.mean())
  gdgrid=2*float(np.mean(np.sum(w*R(curl(vt)),axis=0)))
  assert abs(pA+pD+pZ-Pgrid)<1e-9*max(Pgrid,1)
  assert abs(Iplus-Iminus-Igrid)<1e-9*max(Iplus,1)
  # Same physical separations at all N. Axis shifts only: lower sampled estimates, not Hölder certificates.
  angular=[]
  for frac in (1/16,1/8,1/4):
   step=int(round(n*frac));dist=step*dx;angles=[]
   for j in range(3):
    other=np.roll(xi,step,axis=j+1);aa=np.roll(amp,step,axis=j)
    pair=(amp>=2*np.sqrt(Ggrid))&(aa>=2*np.sqrt(Ggrid))&active&np.roll(active,step,axis=j)
    sinang=np.sqrt(np.sum(np.cross(xi,other,axisa=0,axisb=0,axisc=0)**2,axis=0))
    if pair.any():angles.extend(sinang[pair].tolist())
   angular.append(dict(distance=dist,pairs=len(angles),sampled_H_half=float(max(angles)/np.sqrt(dist)) if angles else None,mean_sin=float(np.mean(angles)) if angles else None))
  global_budget=dict(G=Ggrid,P=Pgrid,I=Igrid,Iplus=Iplus,Iminus=Iminus,P_amplitude=pA,P_direction=pD,P_unclassified=pZ,direction_fraction=pD/max(Pgrid,1e-300),Gdot=gdgrid,Gdot_identity=2*(Igrid-nu*Pgrid),angular=angular)
  # Measure the strain-weighted directional competition on material cells directly.
  AP,DP,ZP,IS=sample(np.stack((pa2,pd2,pzero,stscalar)),X)
  E=.5*np.mean(np.sum(u*u,axis=0));G=np.mean(np.sum(w*w,axis=0))
  ep=.5*np.mean(np.sum(U*U,axis=0));gp=np.mean(np.sum(W*W,axis=0))
  report=dict(t=t,E=E,G=G,particle_E=ep,particle_G=gp,particle_E_error=ep-E,particle_G_error=gp-G,stretch_budget=global_budget,partitions=[])
  for b,lab in labels.items():
   count=b**3;size=m**3/count
   def avg(s):return np.bincount(lab,weights=s,minlength=count)/m**3
   def center(F):return np.array([avg(f)*count for f in F])
   meanU=center(U);rel=U-meanU[:,lab];rx=X-center(X)[:,lab]
   kin=.5*avg(np.sum(rel*rel,axis=0));cm=.5*np.sum(meanU**2,axis=0)/count
   g=avg(np.sum(W*W,axis=0));kd=avg(np.sum(rel*A,axis=0));gd=2*avg(np.sum(W*WD,axis=0))
   pw=avg(np.sum(rel*PA,axis=0));vw=avg(np.sum(rel*VA,axis=0))
   s=2*avg(np.sum(W*ST,axis=0));d=2*avg(np.sum(W*WV,axis=0))
   cov=np.stack([avg(rx[i]*rx[j])*count for i in range(3) for j in range(3)],axis=1).reshape(count,3,3)
   # Covariance material derivative; axis rates only for simple eigenvalues.
   covdot=np.stack([avg(rx[i]*rel[j]+rel[i]*rx[j])*count for i in range(3) for j in range(3)],axis=1).reshape(count,3,3)
   eig,axes=np.linalg.eigh(cov)
   axisdot=np.einsum("bji,bjk,bki->bi",axes,covdot,axes)
   gap=np.diff(eig,axis=1)
   simple=np.column_stack((gap[:,0],np.minimum(gap[:,0],gap[:,1]),gap[:,1]))>1e-7*eig[:,2,None]
   axisrate=axisdot/np.maximum(eig,1e-30)
   tr=np.trace(cov,axis1=1,axis2=2)
   trrate=np.trace(covdot,axis1=1,axis2=2)/tr
   detscale=np.exp(np.linalg.slogdet(cov)[1]/3)
   detrate=np.trace(np.linalg.solve(cov,covdot),axis1=1,axis2=2)/3
   # Polar coherence is signed cancellation; nematic tensor distinguishes antiparallel alignment.
   mw=center(W); mdw=center(WD)
   normmean=np.sum(mw*mw,axis=0)
   coh=normmean/(count*g+1e-300)
   cohdot=2*np.sum(mw*mdw,axis=0)/(count*g+1e-300)-coh*gd/(g+1e-300)
   wtensor=np.stack([avg(W[i]*W[j])/(g+1e-300) for i in range(3) for j in range(3)],axis=1).reshape(count,3,3)
   nematic=np.linalg.eigvalsh(wtensor)[:,2]
   axial=np.einsum("bji,bjk,bki->bi",axes,wtensor,axes)
   good=(kin>1e-14)&(g>1e-14)
   h=gd[good]/g[good]-kd[good]/kin[good]
   q=g[good]/(2*kin[good])
   hmodel=(s[good]+d[good])/g[good]-(pw[good]+vw[good])/kin[good]
   tol=1e-8
   # chi_j=q*lambda_j; also trace and geometric-mean covariance scales.
   ch=q[:,None]*eig[good]; chrate=h[:,None]+axisrate[good]
   ct=q*tr[good]; cr=h+trrate[good]
   cd=q*detscale[good]; cdr=h+detrate[good]
   goodcoh=cohdot[good]
   valid=simple[good]
   assert np.all(coh>=-1e-10) and np.all(coh<=1+1e-10)
   assert np.all(nematic<=1+1e-10) and np.all(nematic>=1/3-1e-10)
   assert np.max(np.abs(axial.sum(axis=1)-1))<1e-9
   assert np.max(np.abs(np.sum(axisdot,axis=1)-np.trace(covdot,axis1=1,axis2=2)))<1e-9
   geo=dict(chi_axis_max=ch.max(axis=0).tolist(),axis_rate_valid=valid.sum(axis=0).tolist(),chi_axis_growth=np.sum((chrate>tol)&valid,axis=0).tolist(),chi_trace_max=float(ct.max()),chi_det_max=float(cd.max()),chi_trace_growth=int(np.sum(cr>tol)),chi_det_growth=int(np.sum(cdr>tol)),q_growth_trace_non_growth=int(np.sum((h>tol)&(cr<=tol))),q_growth_min_axis_non_growth=int(np.sum((h>tol)&(chrate[:,0]<=tol)&valid[:,0])),polar_mean=float(coh.mean()),polar_min=float(coh.min()),nematic_mean=float(nematic.mean()),polar_loss=int(np.sum(goodcoh < -tol)),q_growth_polar_loss=int(np.sum((h>tol)&(goodcoh < -tol))),q_growth_without_polar_loss=int(np.sum((h>tol)&(goodcoh>=-tol))),polar_loss_without_q_growth=int(np.sum((h<=tol)&(goodcoh < -tol))),elongation_polar_loss=int(np.sum((axisrate[good,2]-axisrate[good,0]>tol)&valid[:,2]&valid[:,0]&(goodcoh < -tol))),elongation_no_polar_loss=int(np.sum((axisrate[good,2]-axisrate[good,0]>tol)&valid[:,2]&valid[:,0]&(goodcoh>=-tol))),min_axis_sq=float(eig[:,0].min()),max_axis_sq=float(eig[:,2].max()))
   ppA,ppD,ppZ,ii=[avg(f) for f in (AP,DP,ZP,IS)]
   # Use the sampled signed stretching and gradient split; local boundary diffusion remains separate.
   dd=nu*ppD
   positive=ii>1e-10
   lost=cohdot < -tol
   locbudget=dict(I=float(ii.sum()),I_positive_cells=int(positive.sum()),polar_loss_positive_I=int(np.sum(lost&positive)),polar_loss_direction_exceeds_positive_I=int(np.sum(lost&positive&(dd>=ii))),polar_loss_stretch_exceeds_all_viscosity=int(np.sum(lost&positive&(ii>nu*(ppA+ppD+ppZ)))),direction_dissipation=float(dd.sum()),amplitude_dissipation=float(nu*ppA.sum()),unclassified_dissipation=float(nu*ppZ.sum()))
   report["partitions"].append(dict(blocks=count,K=float(kin.sum()),C=float(cm.sum()),max_q=float(q.max()),max_logq_rate=float(h.max()),both_decay_growth=int(np.sum((kd[good]<-tol)&(gd[good]<-tol)&(h>tol))),internal_decay_growth=int(np.sum((kd[good]<-tol)&(h>tol))),growth_count=int(np.sum(h>tol)),kinetic_rate_residual_l1=float(np.abs(kd-pw-vw).sum()),vorticity_rate_residual_l1=float(np.abs(gd-s-d).sum()),logq_residual_max=float(np.max(np.abs(h-hmodel))),min_shape_eigenvalue=float(eig[:,0].min()),max_shape_aspect=float(np.sqrt(np.max(eig[:,2]/np.maximum(eig[:,0],1e-30)))),energy_decomposition_error=float(kin.sum()+cm.sum()-ep)))
   report["partitions"][-1].update(geo)
   report["partitions"][-1].update(locbudget)
   np.savez_compressed(a.out/f"material_{b}_{round(t*100000):07d}.npz",K=kin,C=cm,G=g,Kdot=kd,Gdot=gd,pressure=pw,viscous_K=vw,stretch=s,viscous_G=d,shape_eig=eig,shape_cov=cov,shape_covdot=covdot,P_amplitude=ppA,P_direction=ppD,P_unclassified=ppZ,I=ii,axisdot=axisdot,simple_axes=simple,polar=coh,polar_dot=cohdot,nematic=nematic,axis_alignment=axial,good=good)
  if a.kind=="shear":
   # Exact periodic solution u=(exp(-nu*t)sin y + boost,0,0).
   expected=.25*np.exp(-2*nu*t)+.5*a.boost*a.boost
   assert abs(E-expected)<1e-9,(E,expected)
   assert max(abs(p["max_logq_rate"]) for p in report["partitions"])<2e-5,report
   assert max(abs(p["nematic_mean"]-1) for p in report["partitions"])<1e-9,report
   assert all(p["polar_loss"]==0 for p in report["partitions"]),report
  print(json.dumps(report,default=float),flush=True)
  with (a.out/"trace.jsonl").open("a") as f:f.write(json.dumps(report,default=float)+"\n")
 t=0.;steps=0;diagnostics(t,v,X)
 def coupled(v,X):return rhs(v),sample(R(v),X)
 while t<a.T-1e-12:
  umax=np.max(np.sqrt(np.sum(R(v)**2,axis=0)))
  dt=min(a.dt,.2*dx/max(umax,1e-12),.15/(nu*np.max(k2[mask])),a.T-t)
  target=min(a.T,(int((t+1e-10)/.02)+1)*.02);dt=min(dt,target-t)
  a1,b1=coupled(v,X);a2,b2=coupled(v+dt*a1/2,X+dt*b1/2)
  a3,b3=coupled(v+dt*a2/2,X+dt*b2/2);a4,b4=coupled(v+dt*a3,X+dt*b3)
  v=project(v+dt*(a1+2*a2+2*a3+a4)/6);X+=dt*(b1+2*b2+2*b3+b4)/6
  t+=dt;steps+=1
  assert np.isfinite(v).all() and np.isfinite(X).all()
  if abs(t-target)<1e-10:diagnostics(t,v,X)
 print(json.dumps(dict(status="COMPLETED",steps=steps,t=t,n=n,particles=m,kind=a.kind,nu=nu,boost=a.boost,seed=a.seed,dt=a.dt)),flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--n",type=int,required=True);p.add_argument("--particles",type=int,required=True);p.add_argument("--nu",type=float,required=True);p.add_argument("--T",type=float,default=.12);p.add_argument("--dt",type=float,default=.004);p.add_argument("--kind",choices=["tg","random","shear"],required=True);p.add_argument("--seed",type=int,default=173);p.add_argument("--boost",type=float,default=0);p.add_argument("--out",type=Path,required=True);main(p.parse_args())
