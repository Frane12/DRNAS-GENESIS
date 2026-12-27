
"""Full projected dealiased Euler control, rank3 field1. ν=0, no viscosity."""
import numpy as np
from scipy import fft
import json,sys,time
KS=[[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[1,1,1]]
X=[0,-1000,-3000,-1000,1000,-2000,-1000,-2000,2000,-2000,-4000,-4000,-2000,-1000,-3000,2000,1000,-2000,-1000,-4000,3000,1000,1000,3000]
def raw(ks=KS,x=X):
 out=[]
 for j,k in enumerate(ks):
  k=np.array(k);p=np.cross(k,[1,0,0]);p=p if p@p else np.cross(k,[0,1,0]);q=np.cross(k,p)
  z=(x[4*j]*p+x[4*j+1]*q+1j*(x[4*j+2]*p+x[4*j+3]*q))/1000
  out.append((k,z))
 return out
def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def ip(a,b):return np.vdot(a,b).real
def phys(u):return fft.ifftn(u,axes=(-3,-2,-1),norm='forward').real
def hat(u):return fft.fftn(u,axes=(-3,-2,-1),norm='forward')
def norm(u):return ip(u,u)
class Euler:
 def __init__(self,N):
  self.N=N
  k=fft.fftfreq(N)*N
  self.k=np.stack(np.meshgrid(k,k,k,indexing='ij'));self.k2=np.sum(self.k**2,axis=0);self.inv=np.zeros_like(self.k2);np.divide(1,self.k2,out=self.inv,where=self.k2>0)
  self.mask=np.all(np.abs(self.k)<N/3,axis=0)
  self.tail=np.any(np.abs(self.k)>=N/4,axis=0)&self.mask
  self.u=np.zeros((3,N,N,N),complex)
  for k,z in raw():
   self.u[:,*(k%N)]=z;self.u[:,*((-k)%N)]=np.conjugate(z)
  assert np.max(np.abs(np.sum(self.k*self.u,axis=0)))<1e-12
 def curl(self,u):return 1j*cross(self.k,u)
 def project(self,b):return (b-self.k*(np.sum(self.k*b,axis=0)*self.inv))*self.mask
 def eval(self,u,diag=False):
  o=self.curl(u);up=phys(u);op=phys(o);b=self.project(hat(cross(up,op)));a=self.k2*u
  U=norm(u);Z=norm(o);A=norm(a);H=ip(a,b);J=max(H,0)**2/Z**3
  rates=np.array([0.,2*H,J])
  if diag:
   spec=np.sum(np.abs(u)**2,axis=0);Atail=np.sum((self.k2[self.tail]**2)*spec[self.tail])/A
   Ztail=np.sum(self.k2[self.tail]*spec[self.tail])/Z
   div=np.linalg.norm(np.sum(self.k*u,axis=0).ravel())/np.sqrt(Z)
   T=np.sum(np.real(np.conjugate(u)*b),axis=0);kabs=np.sqrt(self.k2)
   out=dict(E=U/2,Z=Z,A=A,P=H,H=H,D=0.,EZ=U*Z/2,EZprime=U*H,Jdot=J,Atail=Atail,Ztail=Ztail,div=div,nonlin_energy=ip(u,b),umax=float(np.max(np.sqrt(np.sum(up*up,axis=0)))))
   groups=[(0,2),(2,4),(4,8),(8,np.inf)]
   for j,(lo,hi) in enumerate(groups):
    group=(kabs>=lo)&(kabs<hi)
    out['Eband'+str(j)]=float(.5*np.sum(spec[group]))
    out['Tband'+str(j)]=float(np.sum(T[group]))
    out['Pband'+str(j)]=float(np.sum(self.k2[group]*T[group]))
   return b,rates,out
  return b,rates
 def step(self,u,dt):
  k1,r1=self.eval(u);k2,r2=self.eval(u+dt*k1/2);k3,r3=self.eval(u+dt*k2/2);k4,r4=self.eval(u+dt*k3)
  return self.project(u+dt*(k1+2*k2+2*k3+k4)/6),dt*(r1+2*r2+2*r3+r4)/6
 def full_diag(self,u):
  # Pad by factor 2, which resolves *all* quadratic output frequencies of
  # retained |k_i|<N/3; projected full b, pressure Hessian all computed there.
  M=2*self.N;N=self.N;z=np.zeros((3,M,M,M),complex);q=M//2-N//2
  z[:,q:q+N,q:q+N,q:q+N]=fft.fftshift(u,axes=(1,2,3))
  z=fft.ifftshift(z,axes=(1,2,3))
  kk=fft.fftfreq(M)*M;k=np.stack(np.meshgrid(kk,kk,kk,indexing='ij'));k2=np.sum(k*k,axis=0);inv=np.zeros_like(k2);np.divide(1,k2,out=inv,where=k2>0)
  mask=np.all(np.abs(k)<N/3,axis=0)
  up=phys(z);omhat=1j*cross(k,z);om=phys(omhat)
  grad=np.empty((3,3,M,M,M),float)
  for j in range(3): grad[:,j]=phys(1j*k[j]*z)
  Som=np.einsum('ijxyz,jxyz->ixyz',(grad+grad.swapaxes(0,1))*.5,om,optimize=True)
  strain=float(np.mean(np.sum(Som*Som,axis=0)))
  source=np.einsum('ijxyz,jixyz->xyz',grad,grad,optimize=True);p_hat=hat(source)*inv
  pressure=0.
  for i in range(3):
   for j in range(i,3):
    ph=phys(-k[i]*k[j]*p_hat)
    pressure-=float(np.mean(om[i]*om[j]*ph))*(1 if i==j else 2)
  b=hat(cross(up,om));b-=k*(np.sum(k*b,axis=0)*inv)
  B=norm(b);Bout=float(norm(b[:,~mask]))/B
  initial=np.zeros_like(mask)
  for ki,_ in raw():initial[*(ki%M)]=True;initial[*((-ki)%M)]=True
  Bout_initial=float(norm(b[:,~initial]))/B
  w=b*mask;wt=phys(w);om_t=phys(1j*cross(k,w));bt=hat(cross(wt,om)+cross(up,om_t));bt-=k*(np.sum(k*bt,axis=0)*inv)
  Hprime_gal=ip(k2*w,w)+ip(k2*z,bt)
  return dict(strain=strain,pressure=pressure,Hprime_full=strain+pressure,Hprime_galerkin=Hprime_gal,Hprime_cutoff_defect=Hprime_gal-strain-pressure,B=B,B_out_retained=Bout,B_out_initial=Bout_initial)
 def run(self,T,dt,full_stride=0,tail_gate=.002,cfl_gate=.35):
  u=self.u.copy();_,_,d0=self.eval(u,True);budget=np.zeros(3);rows=[dict(t=0.,**d0,J=0.,energy_resid=0.,enstrophy_resid=0.,CFL=d0['umax']*dt*self.N/3)];t=0.
  diag=[dict(t=0.,**self.full_diag(u))]
  steps=round(T/dt);assert abs(steps*dt-T)<1e-12
  status='COMPLETE'
  for i in range(steps):
   u,delta=self.step(u,dt);budget+=delta;t=(i+1)*dt
   _,_,d=self.eval(u,True);CFL=d['umax']*dt*self.N/3
   row=dict(t=t,**d,J=budget[2],energy_resid=d['E']-d0['E'],enstrophy_resid=d['Z']-d0['Z']-budget[1],CFL=CFL);rows.append(row)
   if full_stride and ((i+1)%full_stride==0):
    fd=self.full_diag(u);diag.append(dict(t=t,**fd))
    if fd['B_out_retained']>.002:status='B_OUT_GATE';break
   if d['Atail']>tail_gate:status='PALINSTROPHY_TAIL_GATE';break
   if d['div']>1e-10 or abs(row['energy_resid'])/d0['E']>1e-7:status='BALANCE_GATE';break
   if CFL>cfl_gate:status='CFL_GATE';break
  if diag[-1]['t']!=rows[-1]['t']:diag.append(dict(t=rows[-1]['t'],**self.full_diag(u)))
  return rows,diag,status
def summary(rows,diag,status):
 return dict(status=status,n=len(rows),start=rows[0],last=rows[-1],first_H_neg=next((x for x in rows if x['H']<0),None),Hmax=max(x['H'] for x in rows),Atailmax=max(x['Atail'] for x in rows),Ztailmax=max(x['Ztail'] for x in rows),CFLmax=max(x['CFL'] for x in rows),energy_residmax=max(abs(x['energy_resid']) for x in rows),Z_residmax=max(abs(x['enstrophy_resid']) for x in rows),B_out_max=max(x['B_out_retained'] for x in diag),Hprime_cutoff_defectmax=max(abs(x['Hprime_cutoff_defect']) for x in diag))
if __name__=='__main__':
 N=int(sys.argv[1]);T=float(sys.argv[2]);dt=float(sys.argv[3]);stride=int(sys.argv[4])
 rows,diag,status=Euler(N).run(T,dt,stride)
 print(json.dumps(dict(N=N,nu=0,T=T,dt=dt,summary=summary(rows,diag,status),rows=rows,diag=diag),separators=(',',':')))
