"""Independent actual pressure-bearing triple-root CENTER sample, periodic 3D.
Exact rational initial center + ν quotient, full generated Fourier convolution.
Finite Galerkin sphere with dealiased RHS; all retained modes, padded pressure
diagnostics include full generated quadratic support. No assumed turnover.
"""
import argparse,json,math,time,hashlib
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from scipy import fft
EPS=Q(1180631730691,10**12); HH=Q(388307179281,10**12); SIG=Q(1,1024)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def smul(x,a):return tuple(x*y for y in a)
def put(m,k,v):m[k]=add(m.get(k,(Q(0),)*3),v)
def exact_initial():
 # Coefficients uhat=i*a, real rational odd a(k), full conjugate pairs.
 u={}
 for s in (-1,1):
  put(u,(0,0,s),(-SIG*s/2,Q(0),Q(0)))
  put(u,(s,0,0),(Q(0),-Q(s,2),Q(0)))
  put(u,(0,s,0),(Q(0),Q(0),-Q(s,2)))
  for t in (-1,1):
   put(u,(s,t,0),(Q(0),Q(0),EPS*s/4))
   put(u,(2*s,t,0),(Q(0),Q(0),-HH*t/4))
 for k,v in u.items():assert dot(k,v)==0 and u[smul(-1,k)]==smul(-1,v)
 raw={}
 for k,a in u.items():
  for j,b in u.items():put(raw,add(k,j),cross(a,smul(-1,cross(j,b))))
 N={}
 for k,v in raw.items():
  z=dot(k,k)
  n=add(v,smul(-dot(k,v)/z,k)) if z else v
  if any(n):N[k]=n
  assert dot(k,n)==0
 M=[sum(Q(dot(k,k))**j*dot(v,v) for k,v in u.items()) for j in range(4)]
 U,Z,A,B=M
 P=sum(dot(k,k)*dot(v,N.get(k,(Q(0),)*3)) for k,v in u.items())
 GA=sum(dot(k,k)**2*dot(v,N.get(k,(Q(0),)*3)) for k,v in u.items())
 assert sum(dot(v,N.get(k,(Q(0),)*3)) for k,v in u.items())==0
 nu=(GA/A-3*P/Z)/(B/A-3*A/Z)
 assert nu>0 and 2*GA/A-6*P/Z-2*nu*(B/A-3*A/Z)==0
 assert abs(float(nu)-.042404606796688844)<1e-12
 freeze=dict(scope="rational CENTER sample; exact D=0 quotient at t0, D'=D'' only near zero at center; true root exists in separate CORE certified box",sigma=str(SIG),epsilon=str(EPS),h=str(HH),nu=str(nu),nu_preview=float(nu),initial_modes=len(u),generated_nonzero_modes=len(N),moments=list(map(str,M)),P=str(P),GA=str(GA),initial_coefficients=[(k,list(map(str,v))) for k,v in sorted(u.items())])
 return u,nu,freeze
NINIT,NUQ,FREEZE=exact_initial();NU=float(NUQ)
def ff(a):return fft.fftn(a,axes=(-3,-2,-1),norm="forward",workers=1)
def inv(a):return fft.ifftn(a,axes=(-3,-2,-1),norm="forward",workers=1).real
def kgrid(n):
 v=np.fft.fftfreq(n,1/n).astype(np.int64)
 return np.meshgrid(v,v,v,indexing="ij",sparse=True)
def cross3(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def curl(u,k):return 1j*cross3(k,u)
def project(f,k,q):
 d=sum(k[j]*f[j] for j in range(3));np.divide(d,q,out=d,where=q>0);d[q==0]=0
 return f-np.stack([k[j]*d for j in range(3)])
class Solver:
 def __init__(self,n):
  self.n=n;self.k=kgrid(n);self.q=sum(x*x for x in self.k);self.cut=n//3;self.mask=self.q<=self.cut**2
  self.tail=self.q>(.8*self.cut)**2
  self.u=np.zeros((3,n,n,n),complex)
  for k,v in NINIT.items():self.u[(slice(None),)+tuple(x%n for x in k)]=1j*np.array([float(x) for x in v])
  assert np.max(abs(sum(self.k[j]*self.u[j] for j in range(3))))<1e-14
 def nonlin(self,u):
  a=inv(u);w=inv(curl(u,self.k));N=project(ff(cross3(a,w)),self.k,self.q);N*=self.mask
  return N,float(np.max(np.sqrt(np.sum(a*a,axis=0))))
 def rhs(self,u):
  N,s=self.nonlin(u);return N-NU*self.q*u,N,s
 def step(self,u,h,k1):
  k2,_,s2=self.rhs(u+h*k1/2);k3,_,s3=self.rhs(u+h*k2/2);k4,_,s4=self.rhs(u+h*k3)
  out=(u+h*(k1+2*k2+2*k3+k4)/6)*self.mask
  return out,max(s2,s3,s4)
 def moments(self,u,N):
  w=np.sum(abs(u)**2,axis=0);ip=np.sum((u.conj()*N).real,axis=0);q=self.q
  U,Z,A,B,C4=[float(np.sum(w*q**j)) for j in range(5)]
  P=float(np.sum(q*ip));GA=float(np.sum(q*q*ip));GB=float(np.sum(q**3*ip))
  Zp=2*(P-NU*A);Ap=2*(GA-NU*B);Bp=2*(GB-NU*C4)
  m=A/Z;c=Z/U;Delta=m-c;V=B/A-m;gamma=c/m;G=U*A-Z*Z;F=U*B-Z*A;ell=F/G;J=GA-ell*P
  AV=A*V;ZDelta2=Z*Delta**2;j=(AV+ZDelta2)/A;source=GA/A-NU*c*(3-gamma);net=source-NU*j
  D=Ap/A-3*Zp/Z;DB=Bp/B-5*Zp/Z
  dsplit=[2*GA/A,-6*P/Z,-2*NU*B/A,6*NU*A/Z];assert abs(sum(dsplit)-D)<1e-10
  assert abs(net-(GA/A-NU*(B/A+c)))<1e-10
  energy=float(np.sum(ip));assert abs(energy)<1e-10*max(1.,abs(P),abs(GA))
  shells=[]
  for lo,hi in ((0,1),(1,4),(4,16),(16,64),(64,256),(256,10**9)):
   k=(q>lo)&(q<=hi)
   shells.append([float(np.sum(q[k]**j*ip[k])) for j in range(3)])
  assert abs(sum(s[0] for s in shells)-energy)<1e-10
  return dict(E=U/2,U=U,Z=Z,A=A,B=B,C4_measured=C4,P=P,GA=GA,GB=GB,Zprime=Zp,Aprime=Ap,Bprime=Bp,H=A/Z**3,D=D,DB=Bp/B-5*Zp/Z,B_ratio=B/Z**5,D_signed=dsplit,H_old=P-NU*A,D_old=NU*A,n=source,j=j,nu_j=NU*j,n_minus_nuj=net,AV=AV,ZDelta2=ZDelta2,AV_over_A=V,ZDelta2_over_A=Delta**2/m,ell=ell,ellP=ell*P,J=J,J_over_A=J/A,Gram=G,Gamma=2*G*J,r=-J/(ell*P) if ell*P>0 else None,energy_nonlinear_transfer=energy,tail_A=float(np.sum(w[self.tail]*q[self.tail]**2)/A),tail_B=float(np.sum(w[self.tail]*q[self.tail]**3)/B),shell_signed= shells)
 def jets(self,u,v,N,row):
  au=inv(u);av=inv(v);wu=inv(curl(u,self.k));wv=inv(curl(v,self.k))
  Np=project(ff(cross3(av,wu)+cross3(au,wv)),self.k,self.q)*self.mask
  q=self.q;w=Np-NU*q*v
  ip=np.sum((v.conj()*N+u.conj()*Np).real,axis=0)
  Pp=float(np.sum(q*ip));GAp=float(np.sum(q*q*ip))
  M2=[2*float(np.sum(q**j*np.sum(abs(v)**2+(u.conj()*w).real,axis=0))) for j in range(4)]
  Z,A,B=row["Z"],row["A"],row["B"];P,GA=row["P"],row["GA"];Zp,Ap,Bp=row["Zprime"],row["Aprime"],row["Bprime"]
  Dp=M2[2]/A-(Ap/A)**2-3*(M2[1]/Z-(Zp/Z)**2)
  terms=[2*GAp/A,-2*GA*Ap/A**2,-6*Pp/Z,6*P*Zp/Z**2,-2*NU*Bp/A,2*NU*B*Ap/A**2,6*NU*Ap/Z,-6*NU*A*Zp/Z**2]
  assert abs(sum(terms)-Dp)<1e-8*max(1.,abs(Dp))
  return dict(Dprime_native=Dp,Dprime_signed=terms,DBprime_native=M2[3]/B-(Bp/B)**2-5*(M2[1]/Z-(Zp/Z)**2),Pprime=Pp,GAprime=GAp,second_moments=M2)
 def pressure(self,u,row):
  # Full generated quadratic spectrum, exact support in padded 2N grid.
  n=self.n;N=2*n;k=kgrid(N);q=sum(x*x for x in k)
  up=np.zeros((3,N,N,N),complex);j=np.flatnonzero(self.mask);ix=np.unravel_index(j,(n,n,n))
  waves=[np.fft.fftfreq(n,1/n).astype(int)[v] for v in ix]
  up[(slice(None),)+tuple(v%N for v in waves)]=u[(slice(None),)+ix]
  a=inv(up);G=np.array([[inv(1j*k[j]*up[i]) for j in range(3)] for i in range(3)])
  adv=np.einsum("jxyz,ijxyz->ixyz",a,G,optimize=True)
  ah=ff(adv);ph=1j*sum(k[i]*ah[i] for i in range(3));np.divide(ph,q,out=ph,where=q>0);ph[q==0]=0
  nh=-ah-np.stack([1j*k[i]*ph for i in range(3)])
  poisson=np.einsum("ijxyz,jixyz->xyz",G,G,optimize=True)
  K=np.array([[inv(-k[i]*k[j]*ph) for j in range(3)] for i in range(3)])
  S=(G+G.swapaxes(0,1))/2;W=(G-G.swapaxes(0,1))/2
  G2=np.einsum("ikxyz,kjxyz->ijxyz",G,G,optimize=True)
  deform=-np.sum(G*G2,axis=(0,1));pressure=-np.sum(G*K,axis=(0,1))
  trace=K[0,0]+K[1,1]+K[2,2];for_aniso=K.copy()
  for i in range(3):for_aniso[i,i]-=trace/3
  omg=inv(curl(up,k));stretch=np.einsum("ixyz,ijxyz,jxyz->xyz",omg,S,omg,optimize=True)
  # Higher gradient pressure projection is likewise zero in global A pairing.
  pforce=inv(-np.stack([1j*k[i]*ph for i in range(3)]))
  Lu=inv(q*up);Lp=inv(q*ff(pforce));P2p=np.sum(Lu*Lp,axis=0)
  err=float(np.sqrt(np.sum(abs(q*ph-ff(poisson))**2))/max(1.,np.sqrt(np.sum(abs(q*ph)**2))))
  cutoff=q>self.cut**2
  norm=np.sum(abs(nh)**2,axis=0);rem=float(np.sum(norm[cutoff])/max(1e-30,np.sum(norm)))
  retained=nh[(slice(None),)+tuple(v%N for v in waves)]
  origN,_=self.nonlin(u);cmp=float(np.sqrt(np.sum(abs(retained-origN[(slice(None),)+ix])**2))/max(1.,np.sqrt(np.sum(abs(retained)**2))))
  def signed(x):return dict(net=float(x.mean()),positive=float(np.maximum(x,0).mean()),negative_magnitude=float(np.maximum(-x,0).mean()))
  assert abs(float(deform.mean())-row["P"])<1e-8 and abs(float(stretch.mean())-row["P"])<1e-8 and abs(float(pressure.mean()))<1e-8 and err<1e-8 and cmp<1e-8
  return dict(pressure_L2=float(np.sum(abs(ph)**2)),pressure_Hessian_L2=float(np.mean(np.sum(K*K,axis=(0,1)))),pressure_anisotropic_Hessian_L2=float(np.mean(np.sum(for_aniso*for_aniso,axis=(0,1)))),strain_L2=float(np.mean(np.sum(S*S,axis=(0,1)))),rotation_L2=float(np.mean(np.sum(W*W,axis=(0,1)))),deformation_P=signed(deform),pressure_P=signed(pressure),vortex_stretch_P=signed(stretch),pressure_GA=signed(P2p),Poisson_relative=err,retained_projection_relative=cmp,generated_nonlinear_outside_cut_fraction=rem,generated_nonlinear_modes=int(np.sum(norm>1e-26)))
def qw(row):
 Z,A,B,P,GA,U=row["Z"],row["A"],row["B"],row["P"],row["GA"],row["U"];Zp=row["Zprime"];Ap=row["Aprime"];Bp=row["Bprime"];m=A/Z;b=B/A;p=P/Z;G=U*A-Z*Z;F=U*B-Z*A;ell=F/G;lam=ell/m
 Q=A/Z**(5/3);lq=row["D"]+4*Zp/(3*Z);r=rs=diff=None
 if P>0 and ell>0:
  r=1-GA/(ell*P);rs=1-(5/3+NU*(b-5*m/3)/p)/lam;diff=r-rs
  assert abs(lq-2*lam*p*(rs-r))<1e-9
 c=Z/U;Delta=m-c;V=b-m;gamma=c/m;n=row["n"];j=row["j"];mu=Zp/Z;W=lq/Z;WJ=W+2*NU*(j-c)/Z
 assert abs(WJ-(2*n/Z-(5/3)*mu/Z))<1e-10
 pi=c*m*V/Delta;R2=row["C4_measured"]-ell*B+pi*A;J=GA-ell*P;assert R2>=-1e-8
 a_rate=Ap/A;Up=-2*NU*Z;mp=(Ap-m*Zp)/Z;cp=(Zp-c*Up)/U;Vp=(Bp-b*Ap)/A-mp;dp=mp-cp;J1p=Ap*V+A*Vp;J2p=Zp*Delta**2+2*Z*Delta*dp
 qterms=[2*row["n_minus_nuj"],-5*mu/3,2*NU*c];assert abs(sum(qterms)-lq)<1e-9 and abs(qterms[0]+qterms[2]-a_rate)<1e-9
 KV=2*NU*V/Z;KD=2*NU*Delta**2/(m*Z);Kc=2*NU/U;K=WJ-W
 kt=[2*NU*J1p/(A*Z**2),2*NU*J2p/(A*Z**2),-2*NU*(a_rate+mu)*row["AV"]/(A*Z**2),-2*NU*(a_rate+mu)*row["ZDelta2"]/(A*Z**2),-4*NU**2/U**2]
 Kv_s=2*NU*(Vp-mu*V)/Z**2;Kd_s=2*NU*(2*Delta*dp/m-Delta**2*mp/m**2-mu*Delta**2/m)/Z**2;assert abs(sum(kt)-(Kv_s+Kd_s-4*NU**2/U**2))<1e-9
 FA=Ap+2*NU*(row["AV"]+row["ZDelta2"]);assert abs(FA-(2*GA-4*NU*c*A+2*NU*c*c*Z))<1e-8*max(1.,abs(FA))
 d=dict(Q=Q,log_Qprime=lq,Qdot=Q*lq,W=W,W_J=WJ,rstar=rs,r_minus_rstar=diff,J_over_AZ=J/(A*Z),orthogonal_logQ_clock_contribution=2*J/(A*Z),Rnorm2=max(0.,R2),pi=pi,logQprime_physical_normalization_terms=qterms,A_log_growth=a_rate,A_log_growth_terms=[qterms[0],qterms[2]],W_A=a_rate/Z,K_V=KV,K_Delta=KD,K_c=Kc,K_memory=K,J1prime_native=J1p,J2prime_native=J2p,K_s_native_first_moments=sum(kt),K_s_signed_terms=kt,K_V_s_native=Kv_s,K_Delta_s_native=Kd_s,F_A=FA)
 if "Dprime_native" in row:
  Pp=row["Pprime"];GAp=row["GAprime"];mu=Zp/Z;mup=2*(Pp-NU*Ap)/Z-mu**2;Lpp=row["Dprime_native"]+4*mup/3;Ws=(Lpp-mu*lq)/Z**2
  d.update(log_Qsecond_native=Lpp,W_s_native=Ws,W_s_normalization=-mu*lq/Z**2)
  # The protected second derivative is valid without P>0 or angular quotient.
  Zpp=row["second_moments"][1];App=row["second_moments"][2];wphys=[App/(A*Z**2),-(a_rate*a_rate+mu*a_rate)/Z**2,-(5/3)*(Zpp/Z-2*mu**2)/Z**2]
  FAp=2*GAp-4*NU*c*Ap+2*NU*c*c*Zp-4*NU*cp*Z*Delta
  wjphys=[FAp/(A*Z**2),-(a_rate+mu)*FA/(A*Z**2),-(5/3)*(mup-mu**2)/Z**2,-4*NU**2/U**2]
  assert abs(sum(wphys)-Ws)<1e-8 and abs(sum(wjphys)-Ws-sum(kt))<1e-8
  d.update(W_J_s_native=sum(wjphys),W_s_physical_normalization_terms=wphys,W_J_s_protected_no_Bprime_terms=wjphys,F_Aprime_native_no_Bprime=FAp)
  if rs is not None:
   Up=-2*NU*Z;mp=(Ap-m*Zp)/Z;bp=(Bp-b*Ap)/A;pp=(Pp-p*Zp)/Z;Gp=Up*A+U*Ap-2*Z*Zp;Fp=Up*B+U*Bp-Zp*A-Z*Ap;ellp=(Fp-ell*Gp)/G;lmp=lam*(ellp/ell-mp/m)
   gg=5/3+NU*(b-5*m/3)/p;ggp=NU*((bp-5*mp/3)/p-(b-5*m/3)*pp/p**2);rsp=-ggp/lam+gg*lmp/lam**2;rp=-GAp/(ell*P)+GA/(ell*P)*(ellp/ell+Pp/P)
   terms=[2*(lmp*p+lam*pp)*(rs-r)/Z**2,2*lam*p*(rsp-rp)/Z**2,-mu*lq/Z**2]
   assert abs(sum(terms)-Ws)<1e-8*max(1.,abs(Ws))
   cp=(Zp-c*Up)/U;gp=gamma*(cp/c-mp/m);npv=GAp/A-GA*Ap/A**2-NU*(cp*(3-gamma)-c*gp);Vp=(Bp-b*Ap)/A-mp;dp=mp-cp;jp=Vp+2*Delta*dp/m-Delta**2*mp/m**2
   wjt=[2*npv/Z**2,-(10/3)*(Pp-NU*Ap)/Z**3,-mu/Z*WJ,(5/3)*(mu/Z)**2];WJs=sum(wjt);assert abs(WJs-(Ws+2*NU*(jp-cp-mu*(j-c))/Z**2))<1e-8
   Jp=GAp-ellp*P-ell*Pp;Js=(Jp/(A*Z)-J/(A*Z)*(Ap/A+Zp/Z))/Z
   Zpp=row["second_moments"][1];App=row["second_moments"][2];wphys=[App/(A*Z**2),-(a_rate*a_rate+mu*a_rate)/Z**2,-(5/3)*(Zpp/Z-2*mu**2)/Z**2]
   FAp=2*GAp-4*NU*c*Ap+2*NU*c*c*Zp-4*NU*cp*Z*Delta
   wjphys=[FAp/(A*Z**2),-(a_rate+mu)*FA/(A*Z**2),-(5/3)*(mup-mu**2)/Z**2,-4*NU**2/U**2]
   assert abs(sum(wphys)-Ws)<1e-8 and abs(sum(wjphys)-WJs)<1e-8 and abs(WJs-Ws-sum(kt))<1e-8
   d.update(rprime_native=rp,rstarprime_native=rsp,W_s_signed_terms=terms,W_J_s_native=WJs,W_J_s_signed_terms=wjt,nprime_native=npv,jprime_native=jp,Jprime_native=Jp,J_over_AZ_s_native=Js,orthogonal_logQ_clock_contribution_s_native=2*Js,W_s_physical_normalization_terms=wphys,W_J_s_protected_no_Bprime_terms=wjphys,F_Aprime_native_no_Bprime=FAp)
 return d
def main():
 a=argparse.ArgumentParser();a.add_argument("--n",type=int,required=True);a.add_argument("--dt",type=float,required=True);a.add_argument("--T",type=float,default=6);a.add_argument("--anchor",required=True);a.add_argument("--anchor-sha",required=True);a.add_argument("--prior",required=True);a.add_argument("--gate",required=True);a.add_argument("--whole",required=True);args=a.parse_args()
 g=Solver(args.n);prior=json.loads(Path(args.prior).read_text());assert json.dumps(prior["freeze"],sort_keys=True)==json.dumps(FREEZE,sort_keys=True) and prior["reason"]=="target" and prior["n"]==48 and prior["dt"]==.002 and args.n in (48,64) and args.dt in (.002,.001)
 gate=json.loads(Path(args.gate).read_text());whole=json.loads(Path(args.whole).read_text());g5=gate["summary"]["N48-spatial"];g4=whole["summary"]["N48-spatial"];assert g5["terminal_sha"]==args.anchor_sha and g5["t"]==5 and g4["last"]["t"]==4
 with open(args.anchor,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==args.anchor_sha
 with np.load(args.anchor) as z:
  old=z["u"].copy();t0=float(z["t"]);assert int(z["n"])==48 and float(z["nu"])==NU and float(z["dt"])==.002
  if args.n==48:u=old.copy()
  else:
   # Exact injective embedding of all old Fourier coefficients, no invented state.
   k=np.fft.fftfreq(48,1/48).astype(int);ix=k%args.n;u=np.zeros((3,args.n,args.n,args.n),complex);u[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]]=old
   assert np.array_equal(u[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]],old) and np.count_nonzero(u)==np.count_nonzero(old)
  assert np.max(abs(u[:,~g.mask]))==0.
 assert abs(t0-prior["t"])<1e-13 and abs(t0-5)<1e-13
 t=t0;rows=[];pressure=[];wall=time.monotonic();reason="target";v,N,s=g.rhs(u);h=args.dt;steps=round((args.T-t0)/h);assert abs(t0+steps*h-args.T)<1e-12
 clock=prior["rows"][-1]["s_energy_clock_sampled"];M=g5["last"]["M_sampled_lower"];prevZ=prior["rows"][-1]["Z"];prevW=qw(prior["rows"][-1])["W"];prevWJ=qw(prior["rows"][-1])["W_J"];regp=regn=regJp=regJn=0.;prior_regp=g4["discrete_variations"]["W"]["positive"]+g5["integrals"]["W_regeneration_positive_discrete"];prior_regn=g4["discrete_variations"]["W"]["negative_magnitude"]+g5["integrals"]["W_regeneration_negative_discrete"]
 prior_Jp=g4["discrete_variations"]["W_J"]["positive"]+g5["integrals"]["W_J_regeneration_positive_discrete"];prior_Jn=g4["discrete_variations"]["W_J"]["negative_magnitude"]+g5["integrals"]["W_J_regeneration_negative_discrete"]
 M0=g4["record_proxy"]["M0"];assert M>=g4["record_proxy"]["Mmax"] and M>=prevZ
 for i in range(steps+1):
  t=t0+i*h;r=g.moments(u,N);r.update(t=t,step=i,history_index=prior["prior_accepted_steps"]+prior["accepted_steps"]+i,speed=s)
  if i==0:
   for k in ("E","Z","A","B","P","GA","D","DB","n_minus_nuj"):assert abs(r[k]-prior["rows"][-1][k])<1e-9*max(1.,abs(r[k]))
  if i%round(.004/h)==0 or i==steps:r.update(g.jets(u,v,N,r))
  if i%round(.02/h)==0 or i==steps:
   pp=g.pressure(u,r);pp.update(t=t,step=i);pressure.append(pp)
   print("TRIPLE_CENTER_SAMPLE",args.n,h,i,t,"D",r["D"],"DB",r["DB"],"net",r["n_minus_nuj"],"tail",r["tail_A"],flush=True)
  r.update(qw(r));M=max(M,r["Z"])
  if i:
   clock+=h*(prevZ+r["Z"])/2;delta=r["W"]-prevW;regp+=max(delta,0.);regn+=max(-delta,0.);deltaJ=r["W_J"]-prevWJ;regJp+=max(deltaJ,0.);regJn+=max(-deltaJ,0.)
  prevZ=r["Z"];prevW=r["W"];prevWJ=r["W_J"];r.update(s_energy_clock_sampled=clock,M_sampled_lower=M,record_mask_sampled=abs(M-r["Z"])<1e-12*max(1.,M),W_regeneration_positive_discrete=regp,W_regeneration_negative_discrete=regn,W_J_regeneration_positive_discrete=regJp,W_J_regeneration_negative_discrete=regJn,W_regeneration_prior_segments_positive=prior_regp,W_regeneration_prior_segments_negative=prior_regn,W_J_regeneration_prior_segments_positive=prior_Jp,W_J_regeneration_prior_segments_negative=prior_Jn,M0=M0,K_record_sampled_upper=r["U"]*r["A"]/M**2,record_L_sampled=math.log(M/M0),record_Phi_sampled=max(0.,math.log(r["U"]*r["A"]/M**2)),actual_C_owner_unclassified=True)
  Nnorm2=float(np.sum(abs(N)**2));r["Nnorm2"]=Nnorm2;r["orthogonal_phase_native"]=r["J"]/math.sqrt(Nnorm2*r["Rnorm2"]) if Nnorm2*r["Rnorm2"]>0 else None
  rows.append(r)
  if r["tail_A"]>5e-5 or r["tail_B"]>5e-4:reason="spectral prethreshold";break
  if i==steps:break
  if time.monotonic()-wall>22*60:reason="wall guard";break
  if h*s*g.cut>.2:reason="CFL prethreshold";break
  tmp,sg=g.step(u,h,v)
  if h*sg*g.cut>.2:reason="CFL stage prethreshold";break
  v2,N2,s2=g.rhs(tmp)
  if not np.all(np.isfinite(tmp)):reason="nonfinite";break
  u=tmp;v,N,s=v2,N2,s2
 assert len(rows)>=1
 keys=("D","DB","P","GA","n","j","nu_j","n_minus_nuj","J_over_A","AV","ZDelta2","Zprime","Aprime","Bprime","Z","log_Qprime","Qdot","W_J")
 integrals={k:sum((b["t"]-a["t"])*(a[k]+b[k])/2 for a,b in zip(rows,rows[1:])) for k in keys}
 if len(rows)>1:
  integrals.update(integral_W_ds_trapezoid=sum((b["s_energy_clock_sampled"]-a["s_energy_clock_sampled"])*(a["W"]+b["W"])/2 for a,b in zip(rows,rows[1:])),log_Q_endpoint=math.log(rows[-1]["Q"]/rows[0]["Q"]),integral_W_J_ds_trapezoid=sum((b["s_energy_clock_sampled"]-a["s_energy_clock_sampled"])*(a["W_J"]+b["W_J"])/2 for a,b in zip(rows,rows[1:])),protected_2nuJ_overZ_ds=sum((b["s_energy_clock_sampled"]-a["s_energy_clock_sampled"])*NU*(a["j"]/a["Z"]+b["j"]/b["Z"]) for a,b in zip(rows,rows[1:])),log_UQ_endpoint=math.log(rows[-1]["U"]*rows[-1]["Q"]/(rows[0]["U"]*rows[0]["Q"])),W_J_discrete_regeneration_positive=regJp,W_J_discrete_regeneration_negative=regJn,W_discrete_regeneration_positive=regp,W_discrete_regeneration_negative=regn,log_H_endpoint=math.log(rows[-1]["H"]/rows[0]["H"]),log_B_endpoint=math.log(rows[-1]["B_ratio"]/rows[0]["B_ratio"]),energy_loss=rows[0]["E"]-rows[-1]["E"])
 signs={k:{s:sum((r[k]>0 if s=="positive" else r[k]<0 if s=="negative" else r[k]==0) for r in rows) for s in ("positive","negative","zero")} for k in ("D","DB","n","n_minus_nuj","P","GA","J_over_A","H_old","log_Qprime","W","W_J")}
 out=dict(scope="Exact own N48 t5 anchor; N48 time half and N64 zero-pad are local controls from same actual checkpoint, original full N48 prior history retained. Numerical periodic Galerkin, not true triple root or R3 proof.",n=args.n,dt=h,reason=reason,accepted_steps=rows[-1]["step"],t=rows[-1]["t"],source_anchor_sha=args.anchor_sha,anchor_time=t0,prior_accepted_steps=prior["prior_accepted_steps"]+prior["accepted_steps"],prior_energy_clock=prior["rows"][-1]["s_energy_clock_sampled"],freeze=FREEZE,rows=rows,pressure=pressure,integrals=integrals,signs=signs,elapsed=time.monotonic()-wall)
 np.savez_compressed("triple_center_t6_terminal.npz",u=u,n=args.n,t=out["t"],nu=NU,dt=h)
 Path("triple_center_t6_history.json").write_text(json.dumps(out,indent=2));print("TRIPLE_CENTER_T6_SUMMARY",json.dumps({k:v for k,v in out.items() if k not in ("rows","pressure")} | dict(first=rows[0],last=rows[-1],pressure_samples=len(pressure))),flush=True)
if __name__=="__main__":main()
