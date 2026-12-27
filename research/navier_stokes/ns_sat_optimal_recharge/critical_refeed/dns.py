
"""Prospective short-time critical-product refill candidate in full dealiased 3D NS.
Periodic [0,2pi]^3, no forcing. Spectral Galerkin with 2/3 dealias and RK4.
"""
import numpy as np
from scipy import fft
import json,sys,time,itertools
KS=[[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[1,1,1]]
X=[0,-1000,-3000,-1000,1000,-2000,-1000,-2000,2000,-2000,-4000,-4000,-2000,-1000,-3000,2000,1000,-2000,-1000,-4000,3000,1000,1000,3000]
def raw(ks,x):
 out=[]
 for j,k in enumerate(ks):
  k=np.array(k);p=np.cross(k,[1,0,0]);p=p if p@p else np.cross(k,[0,1,0]);q=np.cross(k,p)
  z=(x[4*j]*p+x[4*j+1]*q+1j*(x[4*j+2]*p+x[4*j+3]*q))/1000
  out.append((k,z))
 return out
class DNS:
 def __init__(self,N,nu,ks=KS,x=X):
  self.N=N;self.nu=nu
  k=fft.fftfreq(N)*N
  self.k=np.stack(np.meshgrid(k,k,k,indexing='ij'));self.k2=np.sum(self.k**2,axis=0);self.inv=np.zeros_like(self.k2);np.divide(1,self.k2,out=self.inv,where=self.k2>0)
  self.mask=np.all(np.abs(self.k)<N/3,axis=0)
  self.tail=np.any(np.abs(self.k)>=N/4,axis=0)&self.mask
  self.u=np.zeros((3,N,N,N),complex)
  for k,z in raw(ks,x):
   self.u[:,*(k%N)]=z;self.u[:,*((-k)%N)]=np.conjugate(z)
  assert np.max(np.abs(np.sum(self.k*self.u,axis=0)))<1e-12
 def curl(self,u):
  k=self.k
  return 1j*np.stack([k[1]*u[2]-k[2]*u[1],k[2]*u[0]-k[0]*u[2],k[0]*u[1]-k[1]*u[0]])
 def project(self,b):
  b=b-self.k*(np.sum(self.k*b,axis=0)*self.inv)
  return b*self.mask
 def eval(self,u,diag=False):
  o=self.curl(u);up=fft.ifftn(u,axes=(1,2,3),norm='forward').real;op=fft.ifftn(o,axes=(1,2,3),norm='forward').real
  l=np.stack([up[1]*op[2]-up[2]*op[1],up[2]*op[0]-up[0]*op[2],up[0]*op[1]-up[1]*op[0]])
  b=self.project(fft.fftn(l,axes=(1,2,3),norm='forward'));a=self.k2*u;w=b-self.nu*a
  U=np.vdot(u,u).real;Z=np.vdot(o,o).real;A=np.vdot(a,a).real;P=np.vdot(a,b).real;D=self.nu*A;H=P-D;Q=U*H/(self.nu*Z*Z);K=H-self.nu*Z*Z/U
  energy=-self.nu*Z;zrate=2*H;J=max(H,0)**2/Z**3
  rates=np.array([energy,zrate,J])
  if diag:
   spec=np.sum(np.abs(u)**2,axis=0);tail=np.sum(self.k2[self.tail]*spec[self.tail])/Z
   div=np.linalg.norm(np.sum(self.k*u,axis=0).ravel())/np.sqrt(Z)
   Bme=abs(np.vdot(u,b).real)/max(1,np.linalg.norm(u.ravel())*np.linalg.norm(b.ravel()))
   return w,rates,dict(E=U/2,Z=Z,A=A,P=P,D=D,H=H,Q=Q,K=K,Jdot=J,tail=tail,div=div,nonlin_energy_rel=Bme,umax=float(np.max(np.sqrt(np.sum(up*up,axis=0)))))
  return w,rates
 def step(self,u,dt):
  k1,r1=self.eval(u);k2,r2=self.eval(u+dt*k1/2);k3,r3=self.eval(u+dt*k2/2);k4,r4=self.eval(u+dt*k3)
  return self.project(u+dt*(k1+2*k2+2*k3+k4)/6),dt*(r1+2*r2+2*r3+r4)/6
 def run(self,T,dt,tail_gate=.01):
  u=self.u.copy();_,_,d0=self.eval(u,True);budget=np.zeros(3);rows=[dict(t=0.,**d0,J=0.,energy_resid=0.,enstrophy_resid=0.)];t=0.
  steps=round(T/dt);assert abs(steps*dt-T)<1e-12
  for i in range(steps):
   u,delta=self.step(u,dt);budget+=delta;t=(i+1)*dt
   _,_,d=self.eval(u,True)
   rows.append(dict(t=t,**d,J=budget[2],energy_resid=d['E']-d0['E']-budget[0],enstrophy_resid=d['Z']-d0['Z']-budget[1]))
   if d['tail']>tail_gate or d['div']>1e-10 or abs(rows[-1]['energy_resid'])/d0['E']>1e-5:return rows,'GATE_STOP'
  return rows,'COMPLETE'
def summarize(rows,status):
 return dict(status=status,n=len(rows),start=rows[0],last=rows[-1],first_H_pos=next((x for x in rows if x['H']>0),None),first_Q_gt_1=next((x for x in rows if x['Q']>1),None),Qmax=max(x['Q'] for x in rows),tailmax=max(x['tail'] for x in rows),energy_residmax=max(abs(x['energy_resid']) for x in rows),Z_residmax=max(abs(x['enstrophy_resid']) for x in rows))
if __name__=='__main__':
 N=int(sys.argv[1]);nu=float(sys.argv[2]);T=float(sys.argv[3]);dt=float(sys.argv[4])
 rows,status=DNS(N,nu).run(T,dt)
 print(json.dumps(dict(N=N,nu=nu,T=T,dt=dt,summary=summarize(rows,status),rows=rows),separators=(',',':')))
