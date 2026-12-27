"""Fixed-E localized trig packets; unforced periodic full 3D NS and B-stock."""
import argparse,csv,json
import numpy as np
from scipy.signal import resample
from fourier import Grid,avg,dot,dd,mul,sym
def packet(g,m,flip=False):
 n=g.n
 x,y,z=np.meshgrid(*[np.arange(n)*2*np.pi/n]*3,indexing='ij')
 # Positive-stretch pressure-bearing periodic control plus three independent z-varying modes.
 v=np.stack((np.sin(z)+.5*np.cos(y),np.cos(z)+np.sin(x),np.cos(x)+.5*np.sin(x+y)))
 a=g.inv(g.curl(g.f(v))*g.inv2)
 env=((1+np.cos(x))*(1+np.cos(y))*(1+np.cos(z))/8)**m
 h=g.curl(g.f(a*env)); leak=np.linalg.norm(h[:,~g.mask])/np.linalg.norm(h)
 if leak>1e-12:raise ValueError(('initial packet cannot be truncated',leak))
 h*=g.mask
 h*=(-1 if flip else 1)/np.sqrt(avg(dot(g.inv(h),g.inv(h))))
 return h
def base(g,h):
 w=g.inv(g.curl(h));A=g.grad(h);S=sym(A)
 return (.5*avg(dot(g.inv(h),g.inv(h))),.5*avg(dot(w,w)),avg(dot(w,mul(S,w))),avg(dd(g.grad(g.curl(h)),g.grad(g.curl(h)))))
def diagnostics(g,h,M,prev,t):
 K=g.K;m=4*K+2; bg=Grid(m,g.nu,K); nu=g.nu
 v=g.inv(h)
 for j in (1,2,3):v=resample(v,m,axis=j)
 qh=bg.f(v); leak=np.linalg.norm(qh[:,~bg.mask])/np.linalg.norm(qh)
 assert leak<2e-13
 qh*=bg.mask
 A=bg.grad(qh);S=sym(A);wh=bg.curl(qh);w=bg.inv(wh);dw=bg.grad(wh);B=mul(S,w);bn=np.sqrt(dot(B,B))
 E=.5*avg(dot(v,v));Z=.5*avg(dot(w,w));P=avg(dot(w,B));D=nu*avg(dd(dw,dw));H=P-D
 W=avg(bn**3); mrecord=max(Z,M); Hrec=max(H,0) if Z>=M*(1-2e-13) else 0
 cB=W**(-2/3)*mrecord**(-1.5); Bstock=W**(1/3)*mrecord**(-1.5)
 q=np.einsum('ij...,ji...->...',A,A); ph=bg.f(q)*bg.inv2
 Hp=np.stack([np.stack([bg.inv(-ka*kb*ph) for kb in bg.k]) for ka in bg.k])
 C=np.zeros_like(w); dB=bg.grad(bg.f(B)); heat=long=0
 for j,kv in enumerate(bg.k):
  C+=mul(bg.grad(1j*kv*qh),dw[:,j]); x=dB[:,j]; r=dot(B,x)
  heat+=avg(bn*dot(x,x));long+=avg(np.divide(r*r,bn,out=np.zeros_like(bn),where=bn>0))
 pressure=-avg(bn*dot(B,mul(Hp,w))); mixed=-2*nu*avg(bn*dot(B,C))
 heating=-nu*heat; longitudinal=-nu*long
 norm=-1.5*Bstock*Hrec/mrecord
 raw=pressure+mixed+heating+longitudinal
 full=bg.project(bg.f(np.cross(v,w,axisa=0,axisb=0,axisc=0)))-nu*bg.k2*qh
 def tangent(ht):
  # Eulerian B_t=(ω_t·∇)u+(ω·∇)u_t; equals Sω time differentiation.
  return avg(bn*dot(B,mul(A,bg.inv(bg.curl(ht)))+mul(bg.grad(ht),w)))
 ft=tangent(full); pt=tangent(full*bg.mask)
 ns=g.n; kx,ky,kz=g.k; mulz=np.where((kz==0)|(kz==ns/2),1,2)
 e=g.k2*np.sum(abs(h)**2,axis=0)*mulz
 p=g.k2*e
 max_vel=float(np.max(np.sqrt(dot(v,v)))); e4=avg(dot(v,v)**2)
 return dict(t=t,E=E,Veff_fraction=4*E**2/e4,Z=Z,M=mrecord,P=P,D=D,H=H,R=P/D,W=W,Bstock=Bstock,
  pressure=cB*pressure,mixed_C=cB*mixed,vector_heat=cB*heating,longitudinal_heat=cB*longitudinal,
  record_normalizer=norm,full_stock_rate=cB*raw+norm,full_eulerian_rate=cB*ft+norm,
  projected_rate=cB*pt+norm,signed_projection_defect=cB*(pt-ft),quadrature_defect=cB*(raw-ft),
  raw_pressure=3*pressure,raw_mixed=3*mixed,raw_vector_heat=3*heating,raw_longitudinal=3*longitudinal,
  raw_Wdot_euler=3*ft,raw_Wdot_projected=3*pt,
  H_record=Hrec,tail_Z=float(np.sum(e[np.sqrt(g.k2)>.8*K])/np.sum(e)),tail_D=float(np.sum(p[np.sqrt(g.k2)>.8*K])/np.sum(p)),
  max_vel=max_vel,divergence=float(np.sqrt(avg((A[0,0]+A[1,1]+A[2,2])**2))),leak=float(leak),padded=m)
def only(args):
 g=Grid(args.n,args.nu);h=packet(g,args.m,args.flip);dt=args.dt;T=args.T
 E,Z,P,d0=base(g,h)
 print(json.dumps(dict(E=E,Z=Z,P=P,D_per_nu=d0,critical_nu=P/d0,m=args.m,n=args.n)),flush=True)
 if args.check:return
 steps=round(T/dt); gap=round(args.cadence/dt); assert steps*dt==T and gap>0 and abs(gap*dt-args.cadence)<1e-10
 M=Z; last=None
 with open(args.out,'x') as f:
  for i in range(steps+1):
   if i%gap==0 or i==steps:
    r=diagnostics(g,h,M,last,i*dt);M=r['M'];last=r
    if i==0: wr=csv.DictWriter(f,fieldnames=r);wr.writeheader()
    wr.writerow(r);f.flush()
   if i<steps:
    k1=g.rhs(h);k2=g.rhs(h+dt/2*k1);k3=g.rhs(h+dt/2*k2);k4=g.rhs(h+dt*k3)
    h+=dt/6*(k1+2*k2+2*k3+k4)
    multiplicity=np.where((g.k[2]==0)|(g.k[2]==g.n/2),1,2)
    M=max(M,.5*float(np.sum(g.k2*np.sum(abs(h)**2,axis=0)*multiplicity))/g.n**6)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--n',type=int,required=True);p.add_argument('--m',type=int,required=True)
 p.add_argument('--nu',type=float,default=.02);p.add_argument('--dt',type=float,default=.004)
 p.add_argument('--T',type=float,default=2.);p.add_argument('--cadence',type=float,default=.04)
 p.add_argument('--out');p.add_argument('--check',action='store_true');p.add_argument('--flip',action='store_true')
 only(p.parse_args())
