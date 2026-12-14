"""Scalar Fraction controls and sampled nonlinear T3 Galerkin replay, not R3 proof."""
from fractions import Fraction as F
from random import Random
import numpy as np
import json,sys
from scipy import fft

def exact():
 r=Random(20261214); n=0
 for i in range(3000):
  B,A,C=sorted([F(r.randrange(81),13) for _ in range(3)],reverse=True)
  if i%20==0:C=F(0)
  if i%31==0:A=C=F(0)
  c=F(r.randrange(1,38),37); w=A/(A+c/2); s=C/(A+c/2); d=s*(1-w); P=A/(B+c)*s
  q=F(1) if P==0 else 1+3*P/d if P<=d else 4+12*(P-d)/w; gamma=max(w,4*d)
  assert 0<=gamma<=1 and 1<=q<=16
  for y in [F(0),F(1,4),F(1),F(4),F(16),q,F(r.randrange(6401),100),F(1000),(q+1)/2,(q+16)/2]:
   W=lambda z:min(F(1),max(F(0),(y/z-1)/3))
   G=w*W(F(4))+d*W(F(1))-P*W(F(1,4)); m=(y-q)*G
   assert m>=0 and abs(G)<=gamma*abs(y-q)/12 and y*G*G<=4*gamma*m/3
   if m==0:assert G==0
   n+=1
 return n

class Grid:
 def __init__(self,n):
  self.n=n;a=np.rint(fft.fftfreq(n,1/n));self.k=np.array(np.meshgrid(a,a,np.arange(n//2+1),indexing='ij'));self.x=(self.k*self.k).sum(axis=0);self.mask=np.max(abs(self.k),axis=0)<n/3;self.wt=np.ones(n//2+1);self.wt[1:-1]=2
 def hat(self,u):return fft.rfftn(u,axes=(-3,-2,-1),norm='forward',workers=1)
 def inv(self,v):return fft.irfftn(v,axes=(-3,-2,-1),norm='forward',workers=1)
 def proj(self,v):return (v-self.k*((self.k*v).sum(axis=0)/np.maximum(self.x,1)))*self.mask
 def ip(self,a,b):return float(np.sum((a.conj()*b).real*self.wt))
 def N(self,v):return self.proj(self.hat(np.cross(self.inv(v),self.inv(1j*np.cross(self.k,v,axis=0)),axis=0)))
 def step(self,v,dt,nu):
  f=lambda v:self.N(v)-nu*self.x*v
  a=f(v);b=f(v+dt*a/2);c=f(v+dt*b/2);d=f(v+dt*c);return self.proj(v+dt*(a+2*b+2*c+d)/6)
 def initial(self,case):
  a=np.arange(self.n)*2*np.pi/self.n;x,y,z=np.meshgrid(a,a,a,indexing='ij')
  if case==0:u=np.array([np.sin(2*y)+.3*np.cos(3*z),.7*np.sin(2*z)+.4*np.cos(4*x+z),.8*np.cos(3*x+2*y)])
  else:u=np.array([.5*np.sin(3*y+z)+.2*np.cos(5*z),.8*np.cos(4*x+2*z),.7*np.sin(2*x+4*y)+.3*np.cos(5*x)])
  return self.proj(self.hat(u))

def row(g,v,K,nu):
 x=g.x;band=(x>=(K/4)**2)&(x<(5*K)**2);U,W,H=[np.clip((x/d**2-1)/3,0.,1.) for d in (K/2,K,2*K)]
 B,A,C=[g.ip(v,z*v)/2 for z in (U,W,H)];c=nu**2/(16*K);M=B+c;w=A/(A+c/2);s=C/(A+c/2);P=A/M*s;d=s*(1-w)
 q=1 if P==0 else 1+3*P/d if P<=d else 4+12*(P-d)/w;gamma=max(w,4*d);G=w*H+d*W-P*U;m=(x-q*K*K)*G
 assert m.min()>-1e-12;m=np.maximum(m,0.);ell=v*band;N=g.N(ell);V=np.sqrt(m)*ell;force=np.divide(G,np.sqrt(m),out=np.zeros_like(G),where=m>0)*band*N
 R=g.ip(v,m*v);Rout=g.ip(v*(~band),m*v*(~band));J=g.ip(G*ell,N);f2=g.ip(force,force);sq=g.ip(V-force/(2*nu),V-force/(2*nu));D0=2*nu*q*K*K*P*(c/M+1-w)
 lhs=(J-nu*R)/M-D0;rhs=(f2/(4*nu)-nu*sq-nu*Rout)/M-D0;l4=float(np.mean(np.sum(g.inv(ell)**2,axis=0)**2));cap=4*gamma*l4/9;ncap=gamma/(12*K*K)*g.ip(N*band,N*band)
 defect=abs(lhs-rhs);rel=defect/max(1.,abs(lhs),abs(rhs),f2/(4*nu*M),nu*sq/M);assert rel<1e-11 and f2<=cap+1e-10 and f2<=ncap+1e-10
 full=g.ip(G*v,g.N(v));raw=(full-nu*g.ip(v,x*G*v))/M;balance=abs(raw-(rhs+(full-J)/M));assert balance<1e-8
 return dict(K=K,P=P,source=f2/(4*nu*M),square=nu*sq/M,outside=nu*Rout/M,D0=D0,net=lhs,full=raw,remote=(full-J)/M,defect=defect,relative_defect=rel,full_defect=balance,stress_ratio=f2/cap if cap else 0,force_ratio=f2/ncap if ncap else 0)

def main():
 rows=[]
 for case,nu in [(0,.02),(1,.007)]:
  for n,dt in [(32,.005),(32,.0025),(48,.005)]:
   g=Grid(n);v=g.initial(case);steps=round(.1/dt);E0=g.ip(v,v)/2
   for i in range(steps+1):
    if i%(steps//4)==0:
     assert g.ip(v,v)/2<=E0+1e-10
     for K in (2,3,4):rows.append(dict(case=case,nu=nu,n=n,dt=dt,t=i*dt,E=g.ip(v,v)/2,**row(g,v,K,nu)))
    if i<steps:v=g.step(v,dt,nu)
 def compare(key,spatial):
  return max(abs(a[key]-b[key]) for a in rows for b in rows if a['case']==b['case'] and a['K']==b['K'] and abs(a['t']-b['t'])<1e-12 and ((a['dt']==b['dt'] and a['n']!=b['n']) if spatial else (a['n']==b['n'] and a['dt']!=b['dt'])))
 out=dict(scope='periodic Galerkin RK4; two distinct solenoidal inputs, six evolutions, sampled not interval validated',exact_checks=exact(),nrows=len(rows),max_defect=max(r['defect'] for r in rows),max_relative_defect=max(r['relative_defect'] for r in rows),max_full_defect=max(r['full_defect'] for r in rows),max_stress_ratio=max(r['stress_ratio'] for r in rows),max_force_ratio=max(r['force_ratio'] for r in rows),positive_net=sum(r['net']>0 for r in rows),max_P=max(r['P'] for r in rows),max_dt={k:compare(k,False) for k in ('P','net','source')},max_N={k:compare(k,True) for k in ('P','net','source')},rows=rows)
 with open(sys.argv[1] if len(sys.argv)>1 else 'local07.json','w') as f:json.dump(out,f,indent=2)
 print({k:v for k,v in out.items() if k!='rows'})
if __name__=='__main__':main()
