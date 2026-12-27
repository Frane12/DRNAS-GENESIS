#!/usr/bin/env python3
"""Independent periodic staggered MAC TG solver. All evolution is finite differences.
FFT is exclusively a diagonal solver for the discrete Poisson matrix. Diagnostic reconstruction
is separate, with explicitly reported Nyquist removal and continuum divergence projection.
Normalized volume on [0,2pi]^3. Z=||omega||², H=Z'/2; J+=∫H_+²/Z³.
"""
import argparse,csv,json,pathlib,math,time,hashlib
import numpy as np
from scipy import fft
NU=.01
def plus(a,j):return np.roll(a,-1,j)
def minus(a,j):return np.roll(a,1,j)
def ip(a,b):return float(np.mean(np.sum(a*b,axis=0)))
def norm(a):return float(np.sqrt(np.mean(a*a)))
class MAC:
 def __init__(self,n,workers=2):
  self.n=n;self.dx=2*np.pi/n;self.workers=workers
  k=fft.fftfreq(n)*n;kr=fft.rfftfreq(n)*n
  a,b,c=np.meshgrid(k,k,kr,indexing='ij',sparse=True)
  self.lam=4*(np.sin(a*np.pi/n)**2+np.sin(b*np.pi/n)**2+np.sin(c*np.pi/n)**2)/self.dx**2
  self.inv=np.divide(1,self.lam,out=np.zeros_like(self.lam),where=self.lam>0)
 def div(self,u):return sum(plus(u[j],j)-u[j] for j in range(3))/self.dx
 def grad(self,p):return np.stack([(p-minus(p,j))/self.dx for j in range(3)])
 def lap(self,u):
  return np.stack([sum(plus(v,j)+minus(v,j)-2*v for j in range(3))/self.dx**2 for v in u]) if u.ndim==4 else sum(plus(u,j)+minus(u,j)-2*u for j in range(3))/self.dx**2
 def poisson(self,r):
  rh=fft.rfftn(r,workers=self.workers);rh[0,0,0]=0
  return fft.irfftn(-rh*self.inv,s=r.shape,workers=self.workers)
 def project(self,v):
  p=self.poisson(self.div(v));return v-self.grad(p),p
 def convection(self,u):
  # Momentum flux through upper faces of each velocity control volume. For i≠j,
  # advecting velocity u_j averaged at i-1,i and at j+1; i=j uses face average.
  # The flux advector divergence equals adjacent-cell mean div(u), hence exact
  # discrete quadratic-energy cancellation at compatible div(u)=0.
  C=[]
  for i in range(3):
   c=np.zeros_like(u[i])
   for j in range(3):
    ui=.5*(u[i]+plus(u[i],j))
    if i==j:uj=ui
    else:
     v=plus(u[j],j);uj=.5*(v+minus(v,i))
    f=ui*uj;c+=f-minus(f,j)
   C.append(c/self.dx)
  return np.stack(C)
 def tangent(self,u):
  l=self.lap(u);c=self.convection(u);b,p=self.project(-c);return b+NU*l,p,b,l,c
 def rhs(self,u):return self.tangent(u)[0]
 def step(self,u,dt):
  k1=self.rhs(u);k2=self.rhs(u+.5*dt*k1);k3=self.rhs(u+.5*dt*k2);k4=self.rhs(u+dt*k3)
  # Reproject endpoint once to remove accumulated roundoff, not a physical filter.
  v=u+(dt/6)*(k1+2*k2+2*k3+k4);v,_=self.project(v);return v
 def initial(self):
  x=np.arange(self.n)*self.dx;xc=x+self.dx/2
  u=np.sin(x)[:,None,None]*np.cos(xc)[None,:,None]*np.cos(xc)[None,None,:]
  v=-np.cos(xc)[:,None,None]*np.sin(x)[None,:,None]*np.cos(xc)[None,None,:]
  a=np.stack([u,v,np.zeros_like(u)]);return a
 def native(self,u,tangent=None):
  du,p,b,l,c=self.tangent(u) if tangent is None else tangent
  E=.5*ip(u,u);Z=-ip(u,l);D=NU*ip(l,l);P=-ip(l,b);H=P-D
  curlZ=sum(float(np.mean(((u[(i+2)%3]-minus(u[(i+2)%3],(i+1)%3) -u[(i+1)%3]+minus(u[(i+1)%3],(i+2)%3))/self.dx)**2))for i in range(3))
  pres_res=self.lap(p)-self.div(-c)
  return dict(E_MAC=E,Z_MAC=Z,D_MAC=D,P_MAC=P,H_MAC=H,Jprime_MAC=max(H,0)**2/Z**3,energy_tangent_res_MAC=ip(u,du)+NU*Z,
    nonlinear_energy_MAC=ip(u,-c),Z_curl_MAC=curlZ,div_MAC_Linf=float(np.max(abs(self.div(u)))),pressure_poisson_res_MAC_Linf=float(np.max(abs(pres_res))),
    pressure_work_MAC=ip(u,self.grad(p)),enstrophy_tangent_res_MAC=-ip(l,du)-H,
    pressure_L2_MAC=norm(p),advective_cfl_rate=float(np.sum([np.max(abs(v))for v in u])/self.dx),diffusive_rate=6*NU/self.dx**2)
def align_project(mac,u,p):
 n=mac.n;f=np.rint(fft.fftfreq(n)*n).astype(int);k=np.stack(np.meshgrid(f,f,f,indexing='ij'));q=np.sum(k*k,axis=0)
 U=fft.fftn(u,axes=(1,2,3),norm='forward',workers=mac.workers)
 for i in range(3):
  phase=np.exp(-1j*mac.dx/2*sum(k[j] for j in range(3) if j!=i));U[i]*=phase
 P=fft.fftn(p,norm='forward',workers=mac.workers)*np.exp(-1j*mac.dx/2*sum(k))
 # Even Nyquist planes are ambiguous under staggered interpolation; remove for the
 # diagnostic ONLY; quantify exactly the omitted kinetic/enstrophy weight.
 ny=np.any(abs(k)==n//2,axis=0) if n%2==0 else np.zeros(q.shape,bool)
 energy_raw=.5*float(np.sum(abs(U)**2));z_raw=float(np.sum(q*abs(U)**2))
 nyE=.5*float(np.sum(abs(U[:,ny])**2));nyZ=float(np.sum(q[ny]*abs(U[:,ny])**2))
 U[:,ny]=0;P[ny]=0
 div=np.sum(k*U,axis=0);coef=np.divide(div,q,out=np.zeros_like(div),where=q>0)
 corr=k*coef;U-=corr
 projE=.5*float(np.sum(abs(corr)**2));projZ=float(np.sum(q*abs(corr)**2))
 return f,k,q,U,P,dict(raw_interp_E=energy_raw,raw_interp_Z=z_raw,nyquist_removed_E=nyE,nyquist_removed_Z=nyZ,continuum_projection_E=projE,continuum_projection_Z=projZ,
   phase_aligned_div_L2=float(np.linalg.norm(div)),continuum_projected_div_L2=float(np.linalg.norm(np.sum(k*U,axis=0))))
def reconstruct(mac,u,p,deep=False):
 f,k,q,U,Pmac,meta=align_project(mac,u,p);n=mac.n;N=fft.next_fast_len(2*n if deep else 3*n//2)
 idx=f%N;Q=np.zeros((3,N,N,N),complex);Q[np.ix_(np.arange(3),idx,idx,idx)]=U
 kf=np.rint(fft.fftfreq(N)*N).astype(int);kv=np.meshgrid(kf,kf,kf,indexing='ij',sparse=True);k2=sum(a*a for a in kv)
 def iv(x):return fft.ifftn(x,norm='forward',workers=mac.workers).real
 def fw(x):return fft.fftn(x,norm='forward',workers=mac.workers)
 A=np.stack([np.stack([iv(1j*kv[j]*Q[i])for j in range(3)])for i in range(3)])
 S=(A+A.swapaxes(0,1))*.5
 om=np.stack([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
 E=.5*float(np.sum(abs(U)**2));Z=float(np.sum(q*abs(U)**2));D=NU*float(np.sum(q*q*abs(U)**2))
 P=float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',om,S,om)));H=P-D
 # Tail is a diagnostic of reconstructed polynomial, not a dealiasing cut of MAC.
 tail=float(np.sum((q*q)[q>=(.8*n/2)**2]*np.sum(abs(U[:,q>=(.8*n/2)**2])**2,axis=0))/max(D/NU,1e-300))
 result=dict(**meta,E=E,Z=Z,P=P,D=D,H=H,Jprime=max(H,0)**2/Z**3,diag_pad=N,tail_D=tail)
 if deep:
  # On 2N grid ALL quadratic outputs of the Nyquist-clean interpolant are represented.
  # No clipping of K or B0. This is a diagnostic reconstruction, not solver pressure.
  qs=np.einsum('ijxyz,jixyz->xyz',A,A);qh=fw(qs)
  ph=np.divide(qh,k2,out=np.zeros_like(qh),where=k2>0)
  del A
  K=np.stack([np.stack([iv(-kv[i]*kv[j]*ph)for j in range(3)])for i in range(3)])
  g=np.sum(om**2,axis=0);B0=K+np.einsum('ikxyz,kjxyz->ijxyz',S,S)
  for i in range(3):B0[i,i]-=g/6
  F0=.5*float(np.mean(np.sum(B0*B0,axis=(0,1))));GB=0.
  for i in range(3):
   for j in range(3):GB+=float(np.sum(k2*abs(fw(B0[i,j]))**2))
  Pp=-float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',om,K,om)))
  lhs=Pp-(4*F0-float(np.mean(qs*qs))-float(np.mean(g*g))/12)
  psub=ph[np.ix_(idx,idx,idx)]
  p_err=float(np.linalg.norm(psub-Pmac)/max(np.linalg.norm(psub),1e-300))
  # Raw P_MAC versus continuum Poisson pressure compared on common retained modes.
  result.update(F0=F0,GB=GB,P_pressure=Pp,pressure_square_residual=lhs,pressure_reconstruction_rel_L2=p_err,
     continuum_pressure_L2=float(np.linalg.norm(ph)),qmean=float(np.mean(qs)),B0trace_Linf=float(np.max(abs(np.trace(B0,axis1=0,axis2=1)))))
 return result
def atomic_npz(path,**arr):
 tmp=path.with_suffix('.tmp.npz');np.savez_compressed(tmp,**arr);tmp.replace(path)
def write_rows(path,rows):
 if not rows:return
 cols=list(dict.fromkeys(k for row in rows for k in row))
 tmp=path.with_suffix('.tmp')
 with tmp.open('w')as f:
  w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(rows)
 tmp.replace(path)
def atomic_json(path,x):
 tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(x,indent=2));tmp.replace(path)
def run(n,dt,T,out,workers=2,diag_dt=.02,field_dt=.5):
 out.mkdir(parents=True,exist_ok=True);g=MAC(n,workers);u=g.initial()
 assert np.max(abs(g.div(u)))<1e-12
 # Initial discrete TG exact E=1/8; finite-difference Z consistent with 3 sin symbol.
 z0=3*np.sin(np.pi/n)**2/g.dx**2
 a=g.tangent(u);d=g.native(u,a);assert abs(d['E_MAC']-.125)<1e-12 and abs(d['Z_MAC']-z0)<1e-12
 assert abs(d['nonlinear_energy_MAC'])<1e-12
 assert abs(d['Z_MAC']-d['Z_curl_MAC'])<1e-12
 t=0.;J=Jr=loss=0.;Jcommon=0.;M=d['Z_MAC'];steps=0;rows=[];native_steps=[];last_common=None;nout=round(diag_dt/dt);nout=max(nout,1);nf=max(1,round(field_dt/dt));crossings=[];energy0=d['E_MAC']
 def save(deep,why):
  nonlocal last_common,Jcommon
  ar=g.tangent(u);dc=reconstruct(g,u,ar[1],deep)
  if last_common is not None and t>last_common[0]:Jcommon+=.5*(t-last_common[0])*(last_common[1]+dc['Jprime'])
  last_common=(t,dc['Jprime']);row={'t':t,'step':steps,'reason':why,**d,**dc,'J_MAC':J,'Jrecord_MAC':Jr,'J_reconstructed_sampled':Jcommon,'M_MAC':M,'energy_loss_integral':loss,'energy_balance_res_MAC':energy0-d['E_MAC']-loss}
  rows.append(row);write_rows(out/'diagnostics.csv',rows)
  if deep:
   U=align_project(g,u,ar[1])[3];atomic_npz(out/f'field_{steps:06d}.npz',u_faces=u,u=U,p_MAC=ar[1],t=t,n=n,cut=math.ceil(math.sqrt(3)*(n//2-1)),dt=dt,nu=NU,dx=g.dx)
  print(f"N={n} dt={dt} t={t:.6f} Hmac={d['H_MAC']:.8g} Hrec={dc['H']:.8g} Jmac={J:.8g} tail={dc['tail_D']:.4g} {why}",flush=True)
 save(True,'initial')
 native_steps.append(dict(t=0.,step=0,E=d['E_MAC'],Z=d['Z_MAC'],P=d['P_MAC'],D=d['D_MAC'],H=d['H_MAC'],J_segment=0.,H_MAC=d['H_MAC'],E_MAC=d['E_MAC'],Z_MAC=d['Z_MAC'],P_MAC=d['P_MAC'],D_MAC=d['D_MAC'],J_MAC=0.,Jrecord_MAC=0.,energy_balance_res_MAC=0.,div_MAC_Linf=d['div_MAC_Linf'],pressure_poisson_res_MAC_Linf=d['pressure_poisson_res_MAC_Linf'],energy_tangent_res_MAC=d['energy_tangent_res_MAC'],nonlinear_energy_MAC=d['nonlinear_energy_MAC'],enstrophy_tangent_res_MAC=d['enstrophy_tangent_res_MAC']))
 while t<T-1e-13:
  h=min(dt,T-t);old=d;oldM=M
  if h*d['advective_cfl_rate']>0.7 or h*d['diffusive_rate']>0.7:raise RuntimeError('fixed requested dt exceeded conservative stability guard')
  v=g.step(u,h);d=g.native(v);steps+=1;t+=h
  if not np.isfinite(v).all() or d['div_MAC_Linf']>1e-9:raise RuntimeError('nonfinite or divergence failure')
  J+=h*(old['Jprime_MAC']+d['Jprime_MAC'])/2;loss+=NU*h*(old['Z_MAC']+d['Z_MAC'])/2
  # Record action approximate trapezoid on accepted advancing samples only;
  # report clearly as quadrature, no exact event localization.
  M=max(M,d['Z_MAC']);delta=M-oldM;Jr+=max(delta,0)*max(.5*(old['H_MAC']+d['H_MAC']),0)/(2*max(M,1e-300)**3)
  cross=(old['H_MAC']>0)!=(d['H_MAC']>0)
  if cross:
   crossings.append(dict(t_left=t-h,t_right=t,H_left=old['H_MAC'],H_right=d['H_MAC']))
   # preserve previous actual face field too
   pra=g.tangent(u)[1]
   atomic_npz(out/f'crossing_left_{steps-1:06d}.npz',u_faces=u,u=align_project(g,u,pra)[3],p_MAC=pra,t=t-h,n=n,cut=math.ceil(math.sqrt(3)*(n//2-1)),dt=dt,nu=NU,dx=g.dx)
  u=v
  native_steps.append(dict(t=t,step=steps,E=d['E_MAC'],Z=d['Z_MAC'],P=d['P_MAC'],D=d['D_MAC'],H=d['H_MAC'],J_segment=J,H_MAC=d['H_MAC'],E_MAC=d['E_MAC'],Z_MAC=d['Z_MAC'],P_MAC=d['P_MAC'],D_MAC=d['D_MAC'],J_MAC=J,Jrecord_MAC=Jr,energy_balance_res_MAC=energy0-d['E_MAC']-loss,div_MAC_Linf=d['div_MAC_Linf'],pressure_poisson_res_MAC_Linf=d['pressure_poisson_res_MAC_Linf'],energy_tangent_res_MAC=d['energy_tangent_res_MAC'],nonlinear_energy_MAC=d['nonlinear_energy_MAC'],enstrophy_tangent_res_MAC=d['enstrophy_tangent_res_MAC']))
  deep=steps%nf==0 or cross or t>=T-1e-13
  if deep or steps%nout==0:
   save(deep,'crossing'if cross else 'field'if deep else 'sample');write_rows(out/'native_steps.csv',native_steps)
   atomic_json(out/'progress.json',dict(n=n,dt=dt,t=t,step=steps,crossings=crossings,status='running'))
 write_rows(out/'native_steps.csv',native_steps)
 atomic_json(out/'summary.json',dict(n=n,dt=dt,T_requested=T,t=t,steps=steps,crossings=crossings,status='complete',J_MAC=J,Jrecord_MAC=Jr,J_reconstructed_sampled=Jcommon,energy_loss_integral=loss,energy_balance_res_MAC=energy0-d['E_MAC']-loss,final=rows[-1]))
 hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest()for p in sorted(out.iterdir())if p.is_file()and p.name!='SHA256.json'}
 atomic_json(out/'SHA256.json',hashes)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,required=True);p.add_argument('--T',type=float,default=8);p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--workers',type=int,default=2);p.add_argument('--diag-dt',type=float,default=.02);p.add_argument('--field-dt',type=float,default=.5);a=p.parse_args()
 run(a.n,a.dt,a.T,a.out,a.workers,a.diag_dt,a.field_dt)
