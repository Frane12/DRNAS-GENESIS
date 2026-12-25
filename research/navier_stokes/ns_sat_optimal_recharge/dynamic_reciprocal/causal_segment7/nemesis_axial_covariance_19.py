"""NEMESIS full unforced periodic NS evolution of actual compressing pressure-supported CORE witness.
No forcing/reset; spherical dealiased Galerkin discretization, stage gates and adaptive embedding.
Full polynomial pressure/jet diagnostics on separate alias-free padding, including rejected output
of retained Galerkin momentum as a discrepancy diagnostic. Material positions on continuous lift.
"""
import numpy as np
from scipy import fft
import argparse, csv, json, hashlib, math, time
from pathlib import Path


NU=.001
ABC=(2,-2,2,2)
HEL=3
XINIT=np.array([[np.pi/2,0,0],[0.,0.,0.]])
CAP=1.
AX=(-3,-2,-1)
GATE=1e-4
PRE=4e-5
SEEDS=[{"abc":[0,-2,2,0],"h":3,"expected":{"H":1.4648125,"q":-1,"Db":4.565170533809916,"axisQneg":0.6529913454360222,"axisNetPrime":-16.30879748185569,"axisC":1.6617907649192432,"axisCPrime":11.200595172040027,"axisCriticalWeight":26.406230384500695,"axisWeightedC":43.88162978929317}},{"abc":[1,-2,2,0],"h":4,"expected":{"H":2.951,"q":-1,"Db":8.045995242525063,"axisQneg":1.3419583914900532,"axisNetPrime":-18.069090840058628,"axisC":3.312154218029746,"axisCPrime":10.180595506805131,"axisCriticalWeight":31.65925127452904,"axisWeightedC":104.86032264859497}},{"abc":[1,-2,2,1],"h":3,"expected":{"H":2.2108125,"q":-1,"Db":9.318598167487858,"axisQneg":1.6525217627621231,"axisNetPrime":-2.7831920145885243,"axisC":1.9389789874933607,"axisCPrime":34.55471458355686,"axisCriticalWeight":31.65925127452904,"axisWeightedC":61.38662298108421}},{"abc":[1,-1,2,0],"h":3,"expected":{"H":2.2188125,"q":-1,"Db":8.469771804331083,"axisQneg":1.1980616868846503,"axisNetPrime":-26.45382693952643,"axisC":4.080173342394335,"axisCPrime":10.2789853342885,"axisCriticalWeight":31.65925127452904,"axisWeightedC":129.17523309049727}},{"abc":[2,-2,2,1],"h":4,"expected":{"H":3.943,"q":-1,"Db":13.987779784622488,"axisQneg":2.9776389985098364,"axisNetPrime":-8.636942776756191,"axisC":4.400531026215975,"axisCPrime":20.4806603120379,"axisCriticalWeight":36.91749905101513,"axisWeightedC":162.45659998429088}},{"abc":[2,-1,2,0],"h":4,"expected":{"H":3.951,"q":-1,"Db":13.987779784622488,"axisQneg":2.31097233184317,"axisNetPrime":-36.669760279650795,"axisC":7.3714232972646885,"axisCPrime":15.221491234719055,"axisCriticalWeight":36.91749905101513,"axisWeightedC":272.1345125813999}},{"abc":[2,-1,2,1],"h":3,"expected":{"H":2.9608125,"q":-1,"Db":14.920852164322573,"axisQneg":2.56097233184317,"axisNetPrime":-23.703178710372544,"axisC":6.008986440214329,"axisCPrime":45.38489781794545,"axisCriticalWeight":36.91749905101513,"axisWeightedC":221.83675120417527}},{"abc":[2,0,0,-2],"h":3,"expected":{"H":1.4648125,"q":-1,"Db":4.565170533809916,"axisQneg":0.6529913454360222,"axisNetPrime":-16.30879748185569,"axisC":1.6617907649192432,"axisCPrime":11.200595172040027,"axisCriticalWeight":26.406230384500695,"axisWeightedC":43.88162978929317}},{"abc":[2,0,1,-2],"h":4,"expected":{"H":2.951,"q":-1,"Db":8.045995242525063,"axisQneg":1.3419583914900532,"axisNetPrime":-18.069090840058628,"axisC":3.312154218029746,"axisCPrime":10.180595506805131,"axisCriticalWeight":31.65925127452904,"axisWeightedC":104.86032264859497}},{"abc":[2,0,1,-1],"h":3,"expected":{"H":2.2188125,"q":-1,"Db":8.469771804331083,"axisQneg":1.1980616868846503,"axisNetPrime":-26.45382693952643,"axisC":4.080173342394335,"axisCPrime":10.2789853342885,"axisCriticalWeight":31.65925127452904,"axisWeightedC":129.17523309049727}},{"abc":[2,0,2,-1],"h":4,"expected":{"H":3.951,"q":-1,"Db":13.987779784622488,"axisQneg":2.31097233184317,"axisNetPrime":-36.669760279650795,"axisC":7.3714232972646885,"axisCPrime":15.221491234719055,"axisCriticalWeight":36.91749905101513,"axisWeightedC":272.1345125813999}},{"abc":[2,0,2,0],"h":3,"expected":{"H":2.9648125,"q":-1,"Db":14.920852164322573,"axisQneg":2.2276389985098364,"axisNetPrime":-37.32538193063138,"axisC":7.494432575738686,"axisCPrime":41.46307295417912,"axisCriticalWeight":36.91749905101513,"axisWeightedC":276.6757075027298}},{"abc":[2,1,1,-2],"h":3,"expected":{"H":2.2108125,"q":-1,"Db":9.318598167487858,"axisQneg":1.6525217627621231,"axisNetPrime":-2.7831920145885243,"axisC":1.9389789874933607,"axisCPrime":34.55471458355686,"axisCriticalWeight":31.65925127452904,"axisWeightedC":61.38662298108421}},{"abc":[2,1,2,-2],"h":4,"expected":{"H":3.943,"q":-1,"Db":13.987779784622488,"axisQneg":2.9776389985098364,"axisNetPrime":-8.636942776756191,"axisC":4.400531026215975,"axisCPrime":20.4806603120379,"axisCriticalWeight":36.91749905101513,"axisWeightedC":162.45659998429088}},{"abc":[2,1,2,-1],"h":3,"expected":{"H":2.9608125,"q":-1,"Db":14.920852164322573,"axisQneg":2.56097233184317,"axisNetPrime":-23.703178710372544,"axisC":6.008986440214329,"axisCPrime":45.38489781794545,"axisCriticalWeight":36.91749905101513,"axisWeightedC":221.83675120417527}},{"abc":[-1,-3,3,1],"h":3,"expected":{"H":1.4408125,"q":-1,"Db":9.658128712750568,"axisQneg":1.3797518007008596,"axisNetPrime":-13.481165871691683,"axisC":1.5470200828650242,"axisCPrime":63.50993056036307,"axisCriticalWeight":26.406230384500695,"axisWeightedC":40.850968717583186}},{"abc":[1,-3,3,1],"h":4,"expected":{"H":3.929,"q":-2,"Db":14.183769112997677,"axisQneg":2.460791744900864,"axisNetPrime":0.2257758609141235,"axisC":5.444468363334672,"axisCPrime":101.23774927841642,"axisCriticalWeight":68.57675032554417,"axisWeightedC":373.36394760772595}},{"abc":[3,1,3,-1],"h":1,"expected":{"H":1.4543125,"q":-5,"Db":21.246014143636224,"axisQneg":2.6074148341137007,"axisNetPrime":-67.15257594354628,"axisC":25.319679730492464,"axisCPrime":4.418452254715504,"axisCriticalWeight":184.60412625744118,"axisWeightedC":4674.117353765805}},{"abc":[3,2,3,0],"h":1,"expected":{"H":1.4503125,"q":-3,"Db":26.987104499073638,"axisQneg":4.029974076463021,"axisNetPrime":-46.06151177665719,"axisC":23.881307959305598,"axisCPrime":202.6595807844088,"axisCriticalWeight":126.53864459841142,"axisWeightedC":3021.908340407785}}]
EXPECTED=SEEDS[0]['expected']
def realdot(a,b): return float(np.vdot(a,b).real)
def tf(a): return a-np.trace(a)*np.eye(3)/3
def sym(a): return (a+a.T)/2
def skew(a): return (a-a.T)/2
def cross(a,b): return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))

class Grid:
 def __init__(self,n,workers=2):
  self.n=n;self.workers=workers
  self.f=np.rint(fft.fftfreq(n)*n).astype(int)
  self.k=[self.f[:,None,None],self.f[None,:,None],self.f[None,None,:]]
  self.k2=sum(k*k for k in self.k)
  self.ki=np.divide(1.,self.k2,out=np.zeros_like(self.k2,dtype=float),where=self.k2>0)
  self.cut=n//3-1;self.mask=self.k2<=self.cut**2
  self.tailmask=self.k2>=(.8*self.cut)**2
 def fwd(self,v): return fft.fftn(v,axes=AX,norm='forward',workers=self.workers)
 def inv(self,v): return fft.ifftn(v,axes=AX,norm='forward',workers=self.workers).real
 def curl(self,v): return 1j*cross(self.k,v)
 def dotk(self,v): return sum(k*v[j] for j,k in enumerate(self.k))
 def project(self,v):
  div=self.dotk(v)*self.ki
  return v-np.stack([k*div for k in self.k])
 def nl(self,u): return self.project(self.fwd(cross(self.inv(u),self.inv(self.curl(u)))))
 def rhs(self,u): return self.mask*(self.nl(u)-NU*self.k2*u)
 def tail(self,u):
  a=np.sum(abs(u)**2,axis=0)*self.k2**2
  return float(a[self.tailmask].sum()/max(a.sum(),1e-300))
 def energy(self,u):
  a=np.sum(abs(u)**2,axis=0)
  return .5*float(a.sum()),float((self.k2*a).sum()),float((self.k2**2*a).sum())
 def phase(self,pos):
  return np.exp(1j*self.f*pos[0])[:,None,None]*np.exp(1j*self.f*pos[1])[None,:,None]*np.exp(1j*self.f*pos[2])[None,None,:]
 def at(self,u,phase,der=(),lap=0):
  w=phase
  for j in der:w=w*(1j*self.k[j])
  if lap:w=w*(-self.k2)**lap
  return np.sum(u*w,axis=AX).real
 def vel(self,u,x):return np.array([self.at(u,self.phase(p)) for p in x])
 def pressure_full(self,u):
  # rotational momentum, physical pressure = total pressure - kinetic density
  ur=self.inv(u);omr=self.inv(self.curl(u));force=self.fwd(cross(ur,omr))
  ph=-1j*self.dotk(force)*self.ki-self.fwd(.5*np.sum(ur*ur,axis=0))
  ph[0,0,0]=0
  projected=self.project(force);w=projected-NU*self.k2*u
  return ph,w,projected,ur,omr
def embed(u,g,h):
 out=np.zeros((3,h.n,h.n,h.n),complex);ix=g.f%h.n
 out[np.ix_(np.arange(3),ix,ix,ix)]=u
 return out
def initial(g):
 out=np.zeros((3,g.n,g.n,g.n),complex)
 for ax,bb,cc in ((1,ABC[0],ABC[1]),(2,ABC[2],ABC[3])):
  for m,A in [(0,2.),(1,(bb-1j*cc)/2),(-1,(bb+1j*cc)/2)]:
   for ss in (-1,1):
    k=[m,0,0];k[ax]=ss;v=np.zeros(3,complex);v[0]=A/2;v[ax]=-m*ss*A/2;out[(slice(None),)+tuple(x%g.n for x in k)]+=v
 for m in (-1,1):
  for j in (-1,1):
   for k in (-1,1):
    a=-1j*m*HEL/8
    out[:,m%g.n,j%g.n,k%g.n]+=np.array([a,-m*j*a/2,-m*k*a/2])
 assert np.max(abs(g.dotk(out)))<1e-13
 return out
def step(g,u,x,dt):
 # jointly integrate material particles and velocity coefficients, all RK stages gated.
 if dt*g.cut*float(np.sum(np.sqrt(np.sum(abs(u)**2,axis=0))))>.22:return None,'CFL'
 k1=g.rhs(u);l1=g.vel(u,x)
 v2=u+dt*k1/2;x2=x+dt*l1/2;s2=g.tail(v2)
 if s2>GATE or not np.isfinite(v2).all():return None,'stage2 tail/nonfinite'
 k2=g.rhs(v2);l2=g.vel(v2,x2)
 v3=u+dt*k2/2;x3=x+dt*l2/2;s3=g.tail(v3)
 if s3>GATE or not np.isfinite(v3).all():return None,'stage3 tail/nonfinite'
 k3=g.rhs(v3);l3=g.vel(v3,x3)
 v4=u+dt*k3;x4=x+dt*l3;s4=g.tail(v4)
 if s4>GATE or not np.isfinite(v4).all():return None,'stage4 tail/nonfinite'
 k4=g.rhs(v4);l4=g.vel(v4,x4)
 un=u+dt*(k1+2*k2+2*k3+k4)/6;xn=x+dt*(l1+2*l2+2*l3+l4)/6;s5=g.tail(un)
 if s5>GATE or not np.isfinite(un).all():return None,'endpoint tail/nonfinite'
 loss=NU*dt*sum(w*g.energy(v)[1] for w,v in zip([1,2,2,1],[u,v2,v3,v4]))/6
 return (un,xn,loss,max(s2,s3,s4,s5)),None

def dh(u,W=CAP):
 r=np.linalg.norm(u)
 if r==0:return np.zeros((3,3))
 m=r*r/(r+W);mp=r*(r+2*W)/(r+W)**2
 return m*np.eye(3)+(mp/r)*np.outer(u,u)
def hval(u,W=CAP):
 r=np.linalg.norm(u);return r*r/(r+W)*u
def diag(g,u,x,t,loss,E0,dt,full_jet=True):
 # Distinguish the Galerkin dynamics from the full polynomial equation at same field.
 # M>6*cut for cubic tangent products (M>4*cut sufficient quadratic).
 h=Grid(fft.next_fast_len(4*g.cut+2),g.workers)
 pad=embed(u,g,h);ph,w,N,ur,omr=h.pressure_full(pad)
 native=g.rhs(u)
 pr=0.
 if full_jet:
  # H′ middle term is a physical integral of the cubic tangent against k²u.
  # 4cut+2 suffices for quartic zero-mode integration; pressure projection vanishes
  # in this divergence-free contraction. No need to store all Nt on cubic grid.
  wr=h.inv(w);ar=h.inv(h.k2*pad)
  Hprime=realdot(h.k2*w,N)+float(np.mean(np.sum(ar*(cross(wr,omr)+cross(ur,h.inv(h.curl(w)))),axis=0)))-2*NU*realdot(h.k2*pad,h.k2*w)
  del wr,ar
  # Full p_t needs 6cut+2 cubic padding. Allocate only actual scalar pressure
  # tangent and two real fields there; preserve momentum/pressure on smaller grid.
  hp=Grid(fft.next_fast_len(6*g.cut+2),g.workers)
  ub=hp.inv(embed(u,g,hp));wb=hp.inv(embed(w,h,hp))
  pt=np.zeros((hp.n,hp.n,hp.n),complex)
  for i in range(3):
   for j in range(i,3):
    q=ub[i]*wb[i] if i==j else ub[i]*wb[j]+ub[j]*wb[i]
    pt+=-2*hp.k[i]*hp.k[j]*hp.fwd(q)*hp.ki
  pt[0,0,0]=0
  del wb,q
  wbv=hp.inv(embed(-NU*g.k2*u,g,hp))
  ptv=np.zeros_like(pt)
  for i in range(3):
   for j in range(i,3):
    q=ub[i]*wbv[i] if i==j else ub[i]*wbv[j]+ub[j]*wbv[i]
    ptv+=-2*hp.k[i]*hp.k[j]*hp.fwd(q)*hp.ki
  ptv[0,0,0]=0
  del ub,wbv,q
 else:pt=ptv=None;Hprime=None
 E,Z,A2=h.energy(pad);P=realdot(h.k2*pad,N);H=P-NU*A2
 del ur,omr,N
 endpoints=[]
 for pos in x:
  pg=g.phase(pos);pp=h.phase(pos);U=g.at(u,pg)
  G=np.column_stack([g.at(u,pg,(j,)) for j in range(3)])
  dG=np.stack([np.column_stack([g.at(u,pg,(l,j)) for j in range(3)]) for l in range(3)])
  lapG=np.column_stack([g.at(u,pg,(j,),lap=1) for j in range(3)])
  lap=g.at(u,pg,lap=1);gp=np.array([h.at(ph,pp,(j,)) for j in range(3)])
  K=np.array([[h.at(ph,pp,(i,j)) for j in range(3)] for i in range(3)])
  a=-gp+NU*lap;DG=-G@G-K+NU*lapG
  native_a=g.at(native,pg)+G@U
  native_DG=np.column_stack([g.at(native,pg,(j,)) for j in range(3)])+np.einsum('l,lij->ij',U,dG)
  if full_jet:
   ppbig=hp.phase(pos); DKt=np.array([[hp.at(pt,ppbig,(i,j)) for j in range(3)] for i in range(3)]); del ppbig
   DKa=np.array([[sum(U[l]*h.at(ph,pp,(l,i,j)) for l in range(3)) for j in range(3)] for i in range(3)])
   DK=DKt+DKa
   DlapG=np.column_stack([h.at(w,pp,(j,),lap=1) for j in range(3)])+sum(U[l]*np.column_stack([g.at(u,pg,(l,j),lap=1) for j in range(3)]) for l in range(3))
   D2G=-(DG@G+G@DG)-DK+NU*DlapG
  else:DKt=DKa=DK=DlapG=D2G=None
  endpoints.append(dict(u=U,G=G,dG=dG,lapG=lapG,gp=gp,lap=lap,K=K,a=a,DG=DG,native_a=native_a,native_DG=native_DG,DK=DK,DKt=DKt,DKa=DKa,DlapG=DlapG,D2G=D2G))
 U,V=endpoints
 T=U['G']-V['G'];DT=U['DG']-V['DG'];dK=U['K']-V['K'];Y=tf(dK);X=sym(T);O=skew(T)
 Gbar=(U['G']+V['G'])/2;Sbar=sym(Gbar);Obar=skew(Gbar)
 selfprod=-np.sum(T*(U['G']@U['G']-V['G']@V['G']))
 press=-np.sum(X*Y);vforce=NU*np.sum(T*(U['lapG']-V['lapG']))
 gloss=NU*np.sum((U['dG']-V['dG'])**2);Gamma=np.sum(T*T)/2
 dGamma=np.sum(T*DT);DG_native=U['native_DG']-V['native_DG'];dGamma_native=np.sum(T*DG_native)
 Rso=np.trace(X@(Obar@O+O@Obar));Sself=-2*np.trace(Sbar@X@X);Oself=2*np.trace(Sbar@O@O)
 # exact storage derivative; angular eigenvectors reported, eigenvalue degeneracy explicitly flagged.
 lx,ex=np.linalg.eigh(X);ly,ey=np.linalg.eigh(Y);align=(ex.T@ey)**2
 ds=U['u']-V['u'];y=x[0]-x[1];rho=np.linalg.norm(y);n=y/rho;q=n@ds;dp=ds-q*n;b=-q/rho
 da=U['a']-V['a'];R=np.dot(dp,dp)/rho**2+n@da/rho;Db=b*b-R
 Kmat=.25*np.eye(3)+3*np.outer(n,n);hh=hval(U['u'])-hval(V['u']);B=hh@Kmat@ds;Scrit=B/rho**3
 def force(a,c):return ((dh(U['u'])@a-dh(V['u'])@c)@Kmat@ds+hh@Kmat@(a-c))/rho**3
 pcrit=force(-U['gp'],-V['gp']);vcrit=force(NU*U['lap'],NU*V['lap']);ang=3*hh@(np.outer(dp,n)+np.outer(n,dp))@ds/rho**4
 geom=3*b*Scrit+ang;rate=pcrit+vcrit+geom
 native_rate=force(U['native_a'],V['native_a'])+geom
 f=B/(1+B);fp=1/(1+B)**2;clip_rate=fp*(pcrit+vcrit+ang)+3*b*f/rho**3
 omega=lambda G:np.array([G[2,1]-G[1,2],G[0,2]-G[2,0],G[1,0]-G[0,1]])
 row=dict(t=t,n=g.n,cut=g.cut,dt=dt,E=E,Z=Z,A2=A2,P=P,H=H,Hprime=Hprime,D=NU*A2,tail=g.tail(u),energy_error=E-E0+loss,energy_loss=loss,divergence=float(np.max(abs(g.dotk(u)))),
          x=x.tolist(),rho=rho,q=q,b=b,Db=Db,Theta=R/b**2 if b>1e-12 else None,transverse=np.dot(dp,dp)/rho**2,
          chord_pressure=-n@(U['gp']-V['gp'])/rho,chord_visc=NU*n@(U['lap']-V['lap'])/rho,
          Gamma=Gamma,GammaS=np.sum(X*X)/2,GammaO=np.sum(O*O)/2,self=selfprod,selfS=Sself,selfO=Oself,exchange=Rso,pressure=press,pressure_raw_contract=-press,visc_direct=vforce,grad_loss=gloss,grad_diffusion=vforce+gloss,grad_rate=dGamma,grad_rate_native=dGamma_native,
          grad_balance_error=dGamma-selfprod-press-vforce,grad_exchange_error=selfprod-Sself-Oself,split_error=np.sum(T*T)/2-np.sum(X*X)/2-np.sum(O*O)/2,poisson_trace_error=max(abs(np.trace(e['K'])+np.trace(e['G']@e['G'])) for e in endpoints),
          pressure_norm=float(np.linalg.norm(Y)),strain_norm=float(np.linalg.norm(X)),strain_eigs=lx.tolist(),pressure_eigs=ly.tolist(),strain_vectors=ex.tolist(),pressure_vectors=ey.tolist(),alignment=align.tolist(),eigen_contraction=(lx[:,None]*ly[None,:]*align).tolist(),eigen_gap=min(np.min(np.diff(lx)),np.min(np.diff(ly))),eigen_identity=float(press+np.sum(lx[:,None]*ly[None,:]*align)),
          vorticity_U=omega(U['G']).tolist(),vorticity_V=omega(V['G']).tolist(),
          B=B,Scrit=Scrit,A=rho*Scrit,crit_pressure=pcrit,crit_visc=vcrit,crit_ang=ang,crit_geom=geom,crit_rate=rate,crit_rate_native=native_rate,crit_clip=f/rho**3,crit_clip_rate=clip_rate,crit_complement=(B-f)/rho**3,crit_complement_rate=rate-clip_rate,
          speed_U=np.linalg.norm(U['u']),speed_V=np.linalg.norm(V['u']),material_accel_error=max(np.max(abs(e['a']-e['native_a'])) for e in endpoints),material_grad_error=max(np.max(abs(e['DG']-e['native_DG'])) for e in endpoints))
 if full_jet:
  deltaDK=U['DK']-V['DK'];deltaDKt=U['DKt']-V['DKt'];deltaDKa=U['DKa']-V['DKa']
  dp_strain=-np.sum(sym(DT)*Y);dp_local=-np.sum(X*tf(deltaDKt));dp_adv=-np.sum(X*tf(deltaDKa))
  ps_prime=dp_strain+dp_local+dp_adv
  nprime=-np.sum(DT*(U['G']@U['G']-V['G']@V['G']))-np.sum(T*(U['DG']@U['G']+U['G']@U['DG']-V['DG']@V['G']-V['G']@V['DG']))
  vprime=NU*(np.sum(DT*(U['lapG']-V['lapG']))+np.sum(T*(U['DlapG']-V['DlapG'])))
  Gamma_second=np.sum(DT*DT)+np.sum(T*(U['D2G']-V['D2G']))
  row.update(pressure_prime=ps_prime,pressure_prime_strain=dp_strain,pressure_prime_eulerian_Hessian=dp_local,pressure_prime_transport=dp_adv,self_prime=nprime,visc_prime=vprime,Gamma_second=Gamma_second,grad_second_error=Gamma_second-ps_prime-nprime-vprime)
 row.update(rawPressure=pcrit*rho**3,rawViscosity=vcrit*rho**3,rawAngular=ang*rho**3,rawRate=(pcrit+vcrit+ang)*rho**3,radial=3*b*Scrit,longPressure=float(-n@(U['gp']-V['gp'])),longViscosity=float(NU*n@(U['lap']-V['lap'])),longAcceleration=float(n@da),dperp=float(np.linalg.norm(dp)),axisResidual=float(max(np.max(abs(x[:,1:])),np.max(abs(U['u'][1:])),np.max(abs(V['u'][1:])))),pairU=U['u'].tolist(),pairV=V['u'].tolist(),pairGP_U=U['gp'].tolist(),pairGP_V=V['gp'].tolist(),pairLap_U=U['lap'].tolist(),pairLap_V=V['lap'].tolist(),pairSha=hashlib.sha256(x.tobytes()).hexdigest())
 # Exact axis restriction on the reflection-symmetric continuum field; actual
 # unconstrained numerical particles are audited separately. GL chord integration
 # converges for finite Fourier polynomial; doubled quadrature records discrepancy.
 def chord_axis(order):
  z,wg=np.polynomial.legendre.leggauss(order); xx=(x[0,0]+x[1,0])/2+z*(x[0,0]-x[1,0])/2;wg=wg/2
  def axis_at(v,grid,mul=1):
   coeff=np.sum(v*mul,axis=(-2,-1))
   return (np.exp(1j*xx[:,None]*grid.f)@coeff).real
  uu=axis_at(u[0],g);ss=axis_at(u[0],g,1j*g.k[0]);g22=axis_at(u[1],g,1j*g.k[1]);g33=axis_at(u[2],g,1j*g.k[2])
  c=axis_at(ph,h,-h.k[0]**2+h.k2/3);dc=axis_at(ph,h,1j*h.k[0]*(-h.k[0]**2+h.k2/3))
  avg=lambda a:float(wg@a)
  am=avg(c);sm=avg(ss);var=avg((ss-sm)**2);sh=avg((g22-g33)**2);isotropic=avg(1.5*ss**2+.5*(g22-g33)**2)/3
  result=dict(anisoMean=am,axisStrainMean=sm,axisStrainVariance=var,transverseStrainDifference2=sh,axisIsotropicTrace=isotropic,axisAnisoTransport=avg(uu*dc),axisAnisoCovariance=avg(ss*c)-sm*am,axisViscMean=NU*avg(axis_at(u[0],g,-1j*g.k[0]*g.k2)))
  if full_jet:
   ep=avg(axis_at(pt,hp,-hp.k[0]**2+hp.k2/3));result.update(axisAnisoEulerian=ep,anisoMeanPrime=ep+result['axisAnisoTransport']+result['axisAnisoCovariance'])
  hdiff=g22-g33;Qneg=.5*var+sh/6
  # The exact signed derivative along a moving axial segment, with no division by b.
  K11=axis_at(ph,h,-h.k[0]**2);K22=axis_at(ph,h,-h.k[1]**2);K33=axis_at(ph,h,-h.k[2]**2)
  ls=axis_at(u[0],g,-1j*g.k[0]*g.k2);lh=axis_at(u[1],g,-1j*g.k[1]*g.k2)-axis_at(u[2],g,-1j*g.k[2]*g.k2)
  cov=lambda a,b:avg(a*b)-avg(a)*avg(b)
  Qself=cov(ss,-ss**2)+avg(hdiff*(-g22**2+g33**2))/3
  Qpressure=-cov(ss,K11)-avg(hdiff*(K22-K33))/3
  Qvisc=NU*(cov(ss,ls)+avg(hdiff*lh)/3)
  Qgeom=.5*(cov(ss,ss**2)-2*sm*var)+cov(ss,hdiff**2)/6
  qp=Qself+Qpressure+Qvisc+Qgeom
  compact= -b*0 # explicit signed identity as independently verified below
  qcompact=b*var-cov(ss,c)-b*sh/3+2*cov(ss,hdiff**2)/3-avg(hdiff*(K22-K33))/3+Qvisc
  result.update(axisQneg=Qneg,axisQnegPrime=qp,axisQnegPrimeSelf=Qself,axisQnegPrimePressure=Qpressure,axisQnegPrimeVisc=Qvisc,axisQnegPrimeGeometry=Qgeom,axisQnegPrimeCompact=qcompact,axisQnegPrimeError=qp-qcompact,axisNet=am-Qneg)
  if full_jet:result['axisNetPrime']=result['anisoMeanPrime']-qp
  C=cov(ss,c);Vk=avg((c-am)**2);mu21=avg((ss-sm)**2*(c-am));Bterm=hdiff**2/6+NU*ls
  result.update(axisC=C,axisPressureVar=Vk,axisC_b=b*C,axisC_negativePressureVariance=-Vk,axisC_mu21=.5*mu21,axisC_B=cov(c,Bterm),axisC_B_deformation=cov(c,hdiff**2/6),axisC_B_visc=NU*cov(c,ls))
  if full_jet:
   kE=axis_at(pt,hp,-hp.k[0]**2+hp.k2/3);kEV=axis_at(ptv,hp,-hp.k[0]**2+hp.k2/3);kA=uu*dc;Dk=kE+kA
   Cprime=b*C-Vk+.5*mu21+cov(c,Bterm)+cov(ss,Dk)
   Ds=-ss**2-K11+NU*ls
   Cdirect=cov(Ds,c)+cov(ss,Dk)+mu21
   result.update(axisCPrime=Cprime,axisCPrimeDirect=Cdirect,axisCPrimeError=Cprime-Cdirect,axisC_EulerianInviscid=cov(ss,kE-kEV),axisC_EulerianVisc=cov(ss,kEV),axisC_Transport=cov(ss,kA),axisPressureVarPrime=2*cov(c,Dk)+cov(ss,(c-am)**2),axisPressureVarPrimeEulerianInviscid=2*cov(c,kE-kEV),axisPressureVarPrimeEulerianVisc=2*cov(c,kEV),axisPressureVarPrimeTransport=2*cov(c,kA),axisPressureVarPrimeMoving=cov(ss,(c-am)**2))
  return result
 cd=chord_axis(max(64,2*g.cut));cd2=chord_axis(max(128,4*g.cut));row.update(cd2)
 row['axisQuadError']=max(abs(cd[k]-cd2[k]) for k in cd)
 row['axisDbIdentity']=Db-(.5*b*b+cd2['anisoMean']-.5*cd2['axisStrainVariance']-cd2['transverseStrainDifference2']/6-cd2['axisViscMean'])
 row['axisPressureIdentity']=row['longPressure']/rho-(-cd2['anisoMean']+cd2['axisIsotropicTrace'])
 row['axisPositionResidual']=float(np.max(abs(x[:,1:])))
 # Critical longitudinal soft-stock weight, continuous at equal signed axial speeds.
 uu0=float(U['u'][0]);vv0=float(V['u'][0]);dq=uu0-vv0
 Ce=float((hval(U['u'])[0]-hval(V['u'])[0])/dq) if abs(dq)>1e-10 else float(dh(np.array([(uu0+vv0)/2,0.,0.]))[0,0])
 weight=6.5*Ce*b/rho
 row.update(axisCe=Ce,axisCriticalWeight=weight,axisWeightedNet=weight*row['axisNet'],axisWeightedAniso=weight*row['anisoMean'],axisWeightedQneg=-weight*row['axisQneg'],axisWeightedVisc=-weight*row['axisViscMean'],axisWeightedC=weight*row['axisC'])
 if full_jet:row['axisWeightedNetPrimeContribution']=weight*row['axisNetPrime']

 row['hash']=hashlib.sha256(u.tobytes()).hexdigest()
 return row
def portable_floats(row):
 def cv(x):
  if isinstance(x,np.generic):return x.item()
  raise TypeError(type(x))
 return json.loads(json.dumps(row,default=cv,allow_nan=False))

def checkpoint(out,g,u,x,t,dt,loss,E0,steps,reason):
 name=f"t{t:.8f}_N{g.n}"
 target=out/(name+'.npz');np.savez_compressed(target,u=u,x=x,t=t,n=g.n,cut=g.cut,nu=NU,dt=dt,loss=loss,E0=E0,steps=steps,reason=reason)
 sha=hashlib.sha256(target.read_bytes()).hexdigest()
 (out/(name+'.sha256')).write_text(sha+'  '+target.name+'\n')
 print('CHECKPOINT',json.dumps(dict(t=t,n=g.n,steps=steps,dt=dt,field_sha=hashlib.sha256(u.tobytes()).hexdigest(),archive_sha=sha,reason=reason)),flush=True)
 return target
def run(a):
 out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
 g=Grid(a.n,a.workers);u=initial(g);x=XINIT.copy();t=0.;dt=a.dt;loss=0.;steps=0;E0=g.energy(u)[0]
 if a.resume:
  z=np.load(a.resume);assert float(z['nu'])==NU;g=Grid(int(z['n']),a.workers);u=z['u'];x=z['x'];t=float(z['t']);loss=float(z['loss']);E0=float(z['E0']);steps=int(z['steps']); assert not a.expected_sha or hashlib.sha256(u.tobytes()).hexdigest()==a.expected_sha
  if a.start_n:
   assert a.start_n>=g.n;gnew=Grid(a.start_n,a.workers);u=embed(u,g,gnew);g=gnew
 rows=[];transitions=[];events=[];last={};max_tail=g.tail(u);start=time.monotonic();reason='target'
 # Exact independent initial CORE fraction audit plus actual solver/Poisson reconstruction.

 def observe(full=True):
  full=full and g.n<160
  row=portable_floats(diag(g,u,x,t,loss,E0,dt,full))
  for key in ('pressure','grad_rate','crit_rate','rawRate','longPressure','rawPressure','Db','b','H'):
   v=row[key]
   if key in last and last[key][1]*v<0:events.append(dict(key=key,bracket=[last[key][0],t],signs=[last[key][1],v]))
   if v!=0:last[key]=(t,v)
  rows.append(row)
  with (out/'trace.jsonl').open('a') as f:f.write(json.dumps(row)+'\n')
  slim={k:row[k] for k in ('t','n','dt','H','Gamma','pressure','self','grad_loss','grad_rate','crit_rate','Scrit','rho','b','tail','energy_error','grad_balance_error','grad_rate_native','hash','pairSha','B','rawPressure','rawViscosity','rawAngular','rawRate','longPressure','longViscosity','radial','dperp','axisResidual','Db','Theta','q','longAcceleration','crit_pressure','crit_visc','crit_ang','crit_geom','speed_U','speed_V','pairU','pairV','anisoMean','axisStrainMean','axisStrainVariance','transverseStrainDifference2','axisIsotropicTrace','axisAnisoTransport','axisAnisoCovariance','axisViscMean','axisQuadError','axisDbIdentity','axisPressureIdentity','axisPositionResidual','axisQneg','axisQnegPrime','axisQnegPrimeSelf','axisQnegPrimePressure','axisQnegPrimeVisc','axisQnegPrimeGeometry','axisQnegPrimeError','axisNet','axisCe','axisCriticalWeight','axisWeightedNet','axisWeightedAniso','axisWeightedQneg','axisWeightedVisc','axisWeightedC','axisC','axisPressureVar','axisC_b','axisC_negativePressureVariance','axisC_mu21','axisC_B','axisC_B_deformation','axisC_B_visc','visc_direct','grad_diffusion','material_accel_error','material_grad_error','energy_loss','E','Z','P','D')}
  if full:slim.update({k:row[k] for k in ('pressure_prime','pressure_prime_strain','pressure_prime_eulerian_Hessian','pressure_prime_transport','Gamma_second','anisoMeanPrime','axisAnisoEulerian','axisNetPrime','axisWeightedNetPrimeContribution','axisCPrime','axisCPrimeError','axisC_EulerianInviscid','axisC_EulerianVisc','axisC_Transport','axisPressureVarPrime','axisPressureVarPrimeEulerianInviscid','axisPressureVarPrimeEulerianVisc','axisPressureVarPrimeTransport','axisPressureVarPrimeMoving')})
  print('TRACE',json.dumps(slim),flush=True)
  return row
 row=observe(True)
 if not a.resume:
  for k,v in EXPECTED.items():
   assert abs(row[k]-v)<1e-8*max(1.,abs(v)),(k,row[k],v)
  print('EXACT_CORE_MATCH',json.dumps(EXPECTED),flush=True)
 checkpoint(out,g,u,x,t,dt,loss,E0,steps,'initial or resume')
 nnext={24:32,32:48,48:64,64:80,80:96,96:128,128:160,160:192,192:224}
 OBS=a.obs_step;CK=.025;nextobs=(math.floor(t/OBS+1e-8)+1)*OBS;nextck=(math.floor(t/CK+1e-8)+1)*CK
 def refine(why):
  nonlocal g,u
  n=nnext.get(g.n)
  if n is None or n>a.max_n:return False
  oldn=g.n;oldtail=g.tail(u)
  h=Grid(n,a.workers);un=embed(u,g,h)
  assert abs(h.energy(un)[0]-g.energy(u)[0])<1e-11
  checkpoint(out,g,u,x,t,dt,loss,E0,steps,'pre-refine')
  g=h;u=un
  transitions.append(dict(t=t,from_n=oldn,to_n=n,oldtail=oldtail,newtail=g.tail(u),why=why))
  print('REFINE',json.dumps(transitions[-1]),flush=True)
  return True
 while t<a.T-1e-12:
  if time.monotonic()-start>a.seconds:reason='wall_budget';break
  if g.tail(u)>=PRE:
   if not refine('accepted-stage prethreshold'):reason='spectral_capacity_prethreshold';break
  hstep=min(dt,a.T-t,nextobs-t)
  if hstep<1e-13:
   nextobs+=OBS;continue
  result,err=step(g,u,x,hstep)
  if err:
   if err=='CFL':
    dt/=2;transitions.append(dict(t=t,dt=dt,why='CFL rejected, not accepted'));print('DT_HALVE',json.dumps(transitions[-1]),flush=True);continue
   if 'nonfinite' in err and not np.isfinite(u).all():reason='nonfinite';break
   if not refine('rejected trial not accepted: '+err):reason='spectral_capacity_rejected trial';break
   continue
  u,x,dL,sTail=result;t+=hstep;steps+=1;loss+=dL;max_tail=max(max_tail,sTail)
  if abs(t-nextobs)<1e-11 or t>=a.T-1e-12:
   t=nextobs if abs(t-nextobs)<1e-11 else t
   observe(abs(t/.02-round(t/.02))<1e-7 or t>=a.T-1e-12)
   nextobs+=OBS
  if t>=nextck-1e-12:
   checkpoint(out,g,u,x,t,dt,loss,E0,steps,'milestone');nextck+=CK
 # terminal full jet even when wall/gate stops; no rejected field accepted.
 if abs(rows[-1]['t']-t)>1e-11 or 'pressure_prime' not in rows[-1]:observe(True)
 checkpoint(out,g,u,x,t,dt,loss,E0,steps,reason)
 keys=sorted(set(k for row in rows for k in row));(out/'trace.csv').write_text('')
 with (out/'trace.csv').open('w',newline='') as f:
  wr=csv.DictWriter(f,fieldnames=keys);wr.writeheader()
  for row in rows:wr.writerow({k:json.dumps(v) if isinstance(v,(list,dict)) else v for k,v in row.items()})
 summary=dict(reason=reason,accepted=t,n=g.n,dt=dt,steps=steps,max_tail=max_tail,first=rows[0],last=rows[-1],events=events,transitions=transitions)
 (out/'summary.json').write_text(json.dumps(summary,indent=2));print('DONE',json.dumps({k:v for k,v in summary.items() if k not in ('first','last')}),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--seed',type=int,required=True);p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,required=True);p.add_argument('--T',type=float,default=2.);p.add_argument('--max-n',type=int,default=128);p.add_argument('--seconds',type=int,default=7200);p.add_argument('--workers',type=int,default=2);p.add_argument('--out',required=True);p.add_argument('--resume');p.add_argument('--expected-sha');p.add_argument('--start-n',type=int);p.add_argument('--obs-step',type=float,default=.01);a=p.parse_args();seed=SEEDS[a.seed];ABC=tuple(seed['abc']);HEL=seed['h'];EXPECTED=seed['expected'];run(a)
