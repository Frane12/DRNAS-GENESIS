"""Periodic [0,2pi)^3 incompressible Fourier NS; normalized volume averages."""
import argparse,csv,json,math
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.signal import resample
def avg(x):return float(np.mean(x))
def mul(A,u):return np.einsum('ij...,j...->i...',A,u)
def dot(a,b):return np.einsum('i...,i...->...',a,b)
def dd(a,b):return np.einsum('ij...,ij...->...',a,b)
def td(a):return sum(a[i,i] for i in range(3))
def sym(a):return .5*(a+a.swapaxes(0,1))
class Grid:
 def __init__(self,n,nu,K=None):
  self.n=n;self.nu=nu;self.K=K if K is not None else (n-1)//3
  k=fft.fftfreq(n,1/n).round(); z=fft.rfftfreq(n,1/n).round()
  self.k=[k[:,None,None],k[None,:,None],z[None,None,:]]
  self.k2=sum(v*v for v in self.k)
  self.inv2=np.divide(1,self.k2,out=np.zeros_like(self.k2),where=self.k2>0)
  self.mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(q)<=self.K for q in self.k)))
 def f(self,u):return fft.rfftn(u,axes=(-3,-2,-1))
 def inv(self,h):return fft.irfftn(h,s=(self.n,)*3,axes=(-3,-2,-1))
 def grad(self,h):return np.stack([self.inv(1j*q*h) for q in self.k],axis=1)
 def curl(self,h):
  a,b,c=self.k
  return 1j*np.stack([b*h[2]-c*h[1],c*h[0]-a*h[2],a*h[1]-b*h[0]])
 def project(self,h):
  a=sum(q*v for q,v in zip(self.k,h))*self.inv2
  return h-np.stack([q*a for q in self.k])
 def rhs(self,h):
  u=self.inv(h);w=self.inv(self.curl(h))
  l=self.f(np.cross(u,w,axisa=0,axisb=0,axisc=0))
  return (self.project(l)-self.nu*self.k2*h)*self.mask
 def seed(self,eps):
  x=np.arange(self.n)[:,None,None]*2*np.pi/self.n
  y=x.reshape(1,self.n,1); z=x.reshape(1,1,self.n)
  u=np.array(np.broadcast_arrays(np.cos(2*y)+eps*np.cos(z),eps*np.sin(x)+z*0+y*0,np.cos(x)+.1*np.sin(x+2*y)+eps*np.cos(y)+z*0))
  return self.project(self.f(u))*self.mask
def pdd(g,h,ht):
 wh=g.curl(h); w=g.inv(wh); T=g.grad(wh); S=sym(g.grad(h))
 zt=g.curl(ht); a=g.inv(zt)
 return (avg(2*dot(a,mul(S,w))+dot(w,mul(sym(g.grad(ht)),w))),2*g.nu*avg(dd(T,g.grad(zt))))
def diagnostic(g,h):
 # Quartic material means need n_p>4K; products of states also fit exactly.
 n=g.n; K=g.K; m=max(n+2,4*K+2); bg=Grid(m,g.nu,K); nu=g.nu
 v=g.inv(h)
 for j in (1,2,3):v=resample(v,m,axis=j)
 raw=bg.f(v); leak=np.linalg.norm(raw[:,~bg.mask])/np.linalg.norm(raw)
 assert leak<2e-13 and m>4*K
 vhat=raw*bg.mask; A=bg.grad(vhat); S=sym(A)
 wh=bg.curl(vhat); w=bg.inv(wh); B=bg.grad(wh)
 Z=.5*avg(dot(w,w)); E=.5*avg(dot(v,v)); sw=mul(S,w)
 P=avg(dot(w,sw)); D=nu*avg(dd(B,B)); R=P/D
 q=np.einsum('ij...,ji...->...',A,A)
 ph=bg.f(q)*bg.inv2
 Hp=np.stack([np.stack([bg.inv(-h1*h2*ph) for h2 in bg.k]) for h1 in bg.k])
 pressure=-avg(dot(w,mul(Hp,w)))
 X=sum(avg(dot(B[:,j],mul(S,B[:,j]))) for j in range(3))
 I=sum(avg(S[j,k]*dot(B[:,j],B[:,k])) for j in range(3) for k in range(3))
 Y=W=0.
 for j,k in enumerate(bg.k):
  Sj=sym(bg.grad(1j*k*vhat)); Y+=avg(dot(B[:,j],mul(Sj,w)))
  W+=avg(np.einsum('ij...,jk...,ki...->...',S,Sj,Sj))
 L=avg(dot(bg.inv(-bg.k2*wh),bg.inv(-bg.k2*wh)))
 stretch=avg(dot(sw,sw))
 pvis=-2*nu*X-4*nu*Y
 pn=stretch+pressure+pvis; dn=2*nu*(X+Y-I)-2*nu**2*L
 ratio=pn-R*dn
 # Independent Eulerian tangent computed via dealiased Leray rotation.
 full=bg.project(bg.f(np.cross(v,w,axisa=0,axisb=0,axisc=0)))-nu*bg.k2*vhat
 fp,fd=pdd(bg,vhat,full); pp,pd=pdd(bg,vhat,full*bg.mask)
 s2=np.einsum('ik...,kj...->ij...',S,S)
 pressure_check=avg(dd(np.einsum('i...,j...->ij...',w,w)+4*s2,Hp))+2*avg(dd(S,S)*q)
 assert max(abs(pn-fp),abs(dn-fd),abs(X+2*Y+4*W),abs(pressure_check))<2e-10
 div=math.sqrt(avg(td(A)**2))
 return dict(E=E,Z=Z,P=P,D=D,H=P-D,R=R,X=X,Y=Y,I=I,L=L,W=W,stretch=stretch,
  pressure=pressure,pressure_hessian_rms=math.sqrt(avg(dd(Hp,Hp))),P_visc=pvis,P_prime=pn,D_prime=dn,U=ratio,R_prime=ratio/D,
  projected_P_prime=pp,projected_D_prime=pd,projected_U=pp-R*pd,
  full_euler_P_prime=fp,full_euler_D_prime=fd,P_identity_error=pn-fp,D_identity_error=dn-fd,
  X2Y4W_error=X+2*Y+4*W,pressure_trace_error=pressure_check,divergence_rms=div,
  readout_grid=m,input_mask_leak=leak,
  high_enstrophy_fraction=float(np.sum(bg.k2[:, :, :] *abs(vhat)**2*(sum(q*q for q in bg.k)>(.8*K)**2))/np.sum(bg.k2*abs(vhat)**2)))
def run(args):
 nu=args.nu_factor*4/345; g=Grid(args.n,nu); h=g.seed(args.eps);dt=args.dt; out=Path(args.out)
 steps=round(args.T/dt)
 if abs(steps*dt-args.T)>1e-10:raise ValueError('T not multiple of dt')
 targets={round(float(t)/dt) for t in np.arange(0,args.T+.00001,.04)}
 targets|={round(float(t)/dt) for t in np.arange(0,min(args.T+.00001,.04001),.004)}
 targets.add(steps); rows=[]
 with out.open('x') as f:
  for i in range(steps+1):
   if i in targets:
    r={'t':i*dt,**diagnostic(g,h)}
    if i==0:
     wr=csv.DictWriter(f,fieldnames=r.keys());wr.writeheader()
     if args.eps==0:
      t=diagnostic(Grid(args.n,4/345),h)
      exact={'P':.1,'D':.1,'D_prime':(4/345)*(149/345),'P_prime':6889/6900,'U':472957/476100}
      assert max(abs(t[k]-v) for k,v in exact.items())<2e-10,(t,exact)
    rows.append(r);wr.writerow(r);f.flush()
   if i<steps:
    k1=g.rhs(h);k2=g.rhs(h+dt/2*k1);k3=g.rhs(h+dt/2*k2);k4=g.rhs(h+dt*k3)
    h=h+dt/6*(k1+2*k2+2*k3+k4)
 print(json.dumps({'grid':args.n,'retained_coordinate_K':g.K,'samples':len(rows),'nu':nu,'dt':dt,'eps':args.eps,'T':args.T,
 'initial':rows[0],'final':rows[-1]},indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,default=.004)
 p.add_argument('--T',type=float,default=3);p.add_argument('--nu-factor',type=float,default=1.03)
 p.add_argument('--eps',type=float,default=0);p.add_argument('--out',required=True)
 run(p.parse_args())
