"""Periodic full nonlinear dealiased Fourier-Galerkin RK4; local packet diagnostics.
Fixed Eulerian cubes are diagnostic partitions, not identified coherent vortices.
Residual measures discrete product/flux/projection mismatch, not a continuum bound.
"""
import argparse,json
from pathlib import Path
import numpy as np
def main(a):
 n=a.n; nu=a.nu; dx=2*np.pi/n
 k=np.fft.fftfreq(n,1/n); K=np.array(np.meshgrid(k,k,k,indexing="ij"))
 k2=np.sum(K*K,axis=0); safe=np.where(k2==0,1,k2)
 mask=np.all(abs(K)<n/3,axis=0)
 def F(x):return np.fft.fftn(x,axes=(-3,-2,-1))
 def R(x):return np.fft.ifftn(x,axes=(-3,-2,-1)).real
 def project(v):return (v-K*np.sum(K*v,axis=0)/safe)*mask
 def curl(v):return 1j*np.cross(K,v,axisa=0,axisb=0,axisc=0)
 def grad(v):return np.array([R(1j*K[j]*v) for j in range(3)])
 def div(v):return R(1j*np.sum(K*F(v),axis=0))
 def rhs(v,pressure=False):
  u=R(v); w=R(curl(v))
  # rotational form: u_t=P(u x omega)+nu Laplacian u.
  h=F(np.cross(u,w,axisa=0,axisb=0,axisc=0))*mask
  vt=project(h)-nu*k2*v
  if pressure:
   # h-grad(B), B=p+|u|^2/2; mean pressure gauge arbitrary.
   B=R(-1j*np.sum(K*h,axis=0)/safe)
   return vt,B
  return vt
 x,y,z=np.meshgrid(np.arange(n)*dx,np.arange(n)*dx,np.arange(n)*dx,indexing="ij")
 if a.kind=="tg":u=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),np.zeros_like(x)])
 else:
  rng=np.random.default_rng(a.seed)
  # Generate fixed low-mode field independent of N, by direct Fourier waves.
  u=np.zeros((3,n,n,n))
  for j in range(24):
   m=rng.integers(-4,5,3)
   if not np.any(m):continue
   b=rng.normal(size=3); b-=m*np.dot(b,m)/np.dot(m,m)
   u+=b[:,None,None,None]*np.cos(m[0]*x+m[1]*y+m[2]*z+rng.uniform(0,2*np.pi))
  u/=np.sqrt(np.mean(np.sum(u*u,axis=0)))
 v=project(F(u)); a.out.mkdir(parents=True,exist_ok=True)
 def cube(s,b):
  l=n//b
  return s.reshape(b,l,b,l,b,l).mean(axis=(1,3,5))/b**3
 def diagnostics(t,v):
  u=R(v); wh=curl(v); w=R(wh); vt,B=rhs(v,True); ut=R(vt); wt=R(curl(vt))
  e=np.sum(u*u,axis=0)/2; g=np.sum(w*w,axis=0)
  ed=np.sum(u*ut,axis=0); gd=2*np.sum(w*wt,axis=0)
  du=grad(v); dw=grad(wh)
  de=nu*np.sum(du*du,axis=(0,1)); dg=2*nu*np.sum(dw*dw,axis=(0,1))
  stretch=2*np.einsum("i...,j...,ji...->...",w,w,du)
  fe=div(B*u-nu*grad(F(e)))
  fg=div(g*u-nu*grad(F(g)))
  E=e.mean(); G=g.mean(); P=np.sum(dw*dw,axis=(0,1)).mean(); I=stretch.mean()/2
  q=G/(2*E)
  summary=dict(t=t,E=E,G=G,P=P,I=I,q=q,qdot_direct=(gd.mean()-2*q*ed.mean())/(2*E),qdot_NS=(I-nu*(P-G*G/(2*E)))/E,energy_residual=float(ed.mean()+nu*G),enstrophy_residual=float(gd.mean()-2*(I-nu*P)),partitions=[])
  for b in (2,4,8):
   if n%b:continue
   ei,gi,edi,gdi,fei,fgi,dei,dgi,si=[cube(s,b) for s in (e,g,ed,gd,fe,fg,de,dg,stretch)]
   valid=(ei>1e-14*E)&(gi>1e-14*G)
   ep=edi[valid]/ei[valid]; gp=gdi[valid]/gi[valid]; h=gp-ep
   transfer=(fei[valid]>0)
   ge=gi[valid]; ee=ei[valid]
   loc=dict(blocks=b**3,energy_effective_count=float(E*E/np.sum(ei*ei)),energy_peak_fraction=float(ei.max()/E),max_q=float(np.max(ge/(2*ee))),max_qdot_log=float(h.max()),export_count=int(transfer.sum()),export_and_concentration_count=int(np.sum(transfer&(h>0))),both_decay_and_concentration_count=int(np.sum((ep<0)&(gp<0)&(h>0))),energy_local_residual_l1=float(np.abs(edi+fei+dei).sum()),enstrophy_local_residual_l1=float(np.abs(gdi+fgi+dgi-si).sum()))
   summary["partitions"].append(loc)
   np.savez_compressed(a.out/f"packet_{b}_{round(t*100000):07d}.npz",E=ei,G=gi,Edot=edi,Gdot=gdi,FE=fei,FG=fgi,DE=dei,DG=dgi,S=si)
  print(json.dumps(summary,default=float),flush=True)
  with (a.out/"trace.jsonl").open("a") as f:f.write(json.dumps(summary,default=float)+"\n")
 t=0.; diagnostics(t,v)
 steps=0
 while t<a.T-1e-12:
  umax=np.max(np.sqrt(np.sum(R(v)**2,axis=0)))
  dt=min(a.dt,a.cfl*dx/max(umax,1e-12),.15/(nu*np.max(k2[mask])),a.T-t)
  # Force output at fixed physical times for comparison.
  target=min(a.T,(int((t+1e-10)/.02)+1)*.02)
  dt=min(dt,target-t)
  a1=rhs(v);a2=rhs(v+dt*a1/2);a3=rhs(v+dt*a2/2);a4=rhs(v+dt*a3)
  v=project(v+dt*(a1+2*a2+2*a3+a4)/6);t+=dt;steps+=1
  assert np.isfinite(v).all()
  if abs(t-target)<1e-10:diagnostics(t,v)
 print(json.dumps(dict(status="COMPLETED",steps=steps,t=t,n=n,nu=nu,kind=a.kind,seed=a.seed,dt=a.dt)),flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser()
 p.add_argument("--n",type=int,required=True);p.add_argument("--nu",type=float,required=True);p.add_argument("--T",type=float,default=.12);p.add_argument("--dt",type=float,default=.004);p.add_argument("--cfl",type=float,default=.2);p.add_argument("--kind",choices=["tg","random"],required=True);p.add_argument("--seed",type=int,default=173);p.add_argument("--out",type=Path,required=True);main(p.parse_args())
