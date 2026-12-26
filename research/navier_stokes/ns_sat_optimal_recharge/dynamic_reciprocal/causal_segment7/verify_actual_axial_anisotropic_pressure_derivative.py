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
ABC=(-1,-1,-1,-1)
HEL=-1
XINIT=np.array([[np.pi/2,0,0],[0.,0.,0.]])
CAP=1.
AX=(-3,-2,-1)
GATE=1e-4
PRE=4e-5
EXPECTED={'H':7781/16000,'B':169/24,'rawPressure':533/72,'rawViscosity':-533/16000,'rawRate':1061203/144000,'rho':np.pi/2,'q':-1.,'longPressure':-2/3,'longViscosity':3/1000,'transverse':0.}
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
 for ax in (1,2):
  for m,A in [(0,2.),(1,(-1+1j)/2),(-1,(-1-1j)/2)]:
   for s in (-1,1):
    k=[m,0,0];k[ax]=s;v=np.zeros(3,complex);v[0]=A/2;v[ax]=-m*s*A/2;out[(slice(None),)+tuple(x%g.n for x in k)]+=v
 for m in (-1,1):
  for j in (-1,1):
   for k in (-1,1):
    a=1j*m/8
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
  del ub,wb,q
 else:pt=None;Hprime=None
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

import numpy as np, json,io,zipfile,hashlib,urllib.request,math
from scipy import fft
# Original RK4/geometry code, loaded by caller as original module namespace.
def sha(x):return hashlib.sha256(x).hexdigest()
def scalar(z):return float(np.real(z))
def projection_terms(U,V,gpU,gpV,lapU,lapV,rho,nu=.001):
 r=float(U[0]);s=float(V[0]);q=r-s
 ap=-float(gpU[0]);av=-float(gpV[0]);vp=nu*float(lapU[0]);vv=nu*float(lapV[0])
 Fp=ap-av;Fv=vp-vv;F=Fp+Fv;b=-q/rho
 hh=lambda x:x**3/(abs(x)+1)
 dh=lambda x:abs(x)**2*(2*abs(x)+3)/(abs(x)+1)**2
 K=3.25;delta=hh(r)-hh(s);B=K*delta*q;S=B/rho**3
 def partial(a,b):
  rel=K*((dh(r)+dh(s))/2*q+delta)*(a-b)
  common=K*(dh(r)-dh(s))*q*(a+b)/2
  total=K*((dh(r)*a-dh(s)*b)*q+delta*(a-b))
  ce=((dh(r)*a-dh(s)*b)*q-delta*(a-b))/q**2 if q else float('nan')
  return rel,common,total,ce
 pr,pc,Bp,cep=partial(ap,av);vr,vc,Bv,cev=partial(vp,vv)
 Ce=delta/q if q else float('nan')
 return dict(r=r,s=s,rho=rho,q=q,b=b,bprime=b*b-F/rho,pressureU=ap,pressureV=av,viscU=vp,viscV=vv,Fp=Fp,Fv=Fv,pressure_common_accel=(ap+av)/2,B=B,S=S,Ce=Ce,Ce_pressure_prime=cep,Ce_visc_prime=cev,Ce_prime=cep+cev,rawPressure=Bp,rawViscosity=Bv,rawPressure_relative=pr,rawPressure_common=pc,rawVisc_relative=vr,rawVisc_common=vc,pressure_identity=Bp-pr-pc,visc_identity=Bv-vr-vc,pressure_stock= Bp/rho**3,pressure_stock_relative=pr/rho**3,pressure_stock_common=pc/rho**3,visc_stock=Bv/rho**3,radial=3*b*S,crit_rate=(Bp+Bv)/rho**3+3*b*S,Ce_relative_pressure=2*K*Ce*q*Fp if q else 0.,Ce_shape_pressure=K*q*q*cep)
def fft_pressure(g,u):
 h=Grid(fft.next_fast_len(4*g.cut+2),workers=2);v=embed(u,g,h);ur=h.inv(v);del v
 p=np.zeros((h.n,)*3,complex)
 for i in range(3):
  for j in range(i,3):
   term=h.fwd(ur[i]*ur[j]);term*=-(1 if i==j else 2)*h.k[i]*h.k[j]*h.ki
   p+=term
 p[0,0,0]=0
 return h,p
def chord(g,u,x,t,dt,kind,fieldsha,pairsha,trace=None):
 h,p=fft_pressure(g,u)
 x0,x1=float(x[1,0]),float(x[0,0]);rho=x1-x0;mid=(x0+x1)/2
 assert rho>0
 k=g.f;kcenter=np.fft.fftshift(k);k2c=np.arange(2*g.n-1)+2*kcenter[0]
 avgk=np.exp(1j*k*mid)*np.sinc(k*rho/(2*np.pi))
 def avg(a):return scalar(np.sum(a*avgk))
 def product(a,b):return scalar(np.sum(np.convolve(np.fft.fftshift(a),np.fft.fftshift(b))*np.exp(1j*k2c*mid)*np.sinc(k2c*rho/(2*np.pi))))
 G=[[np.sum(1j*g.k[j]*u[i],axis=(1,2)) for j in range(3)] for i in range(3)]
 g1,g2,g3=[G[i][i] for i in range(3)]
 avgs=avg(g1);var=product(g1,g1)-avgs**2;tdiff=product(g2-g3,g2-g3)
 offdiag=max(np.sqrt(max(0,product(G[i][j],G[i][j]))) for i in range(3) for j in range(3) if i!=j)
 trG2=sum(product(G[i][j],G[j][i]) for i in range(3) for j in range(3))
 diagG2=sum(product(G[i][i],G[i][i]) for i in range(3))
 om2=sum(product(G[i][j]-G[j][i],G[i][j]-G[j][i]) for i,j in [(2,1),(0,2),(1,0)])
 # Independent analytic pressure Hessian integration.
 p1=np.sum(p,axis=(1,2));lapP=np.sum(-h.k2*p,axis=(1,2));kh=h.f
 avgh=np.exp(1j*kh*mid)*np.sinc(kh*rho/(2*np.pi))
 K11=scalar(np.sum(-kh**2*p1*avgh));traceK=scalar(np.sum(lapP*avgh));aniso=K11-traceK/3
 lapg=np.sum(-g.k2*1j*g.k[0]*u[0],axis=(1,2));vlap=avg(lapg)*NU
 U,V=g.vel(u,x)
 gp=np.array([[h.at(p,h.phase(pos),(j,)) for j in range(3)] for pos in x])
 lap=np.array([g.at(u,g.phase(pos),lap=1) for pos in x])
 # Actual endpoint coordinates; compare axis projection and actual n, no constraint on evolution.
 az=projection_terms(U,V,gp[0],gp[1],lap[0],lap[1],rho,NU)
 neg=.5*var+tdiff/6
 geom=.5*az['b']**2-neg+aniso-vlap
 out=dict(t=t,n=g.n,dt=dt,kind=kind,field_sha=fieldsha,pair_sha=pairsha,avg_s=avgs,Var=var,transverse_dev_sq=tdiff/2,Qneg=neg,avg_K11=K11,avg_K0_11=aniso,avg_nuDeltaG11=vlap,chord_rhs=geom,chord_residual=az['bprime']-geom,poisson_trace_residual=traceK+trG2,axis_offdiag_rms=offdiag,axis_omega_rms=np.sqrt(max(0.,om2)),axis_position=max(np.max(abs(x[:,1:])),np.max(abs((U-V)[1:]))),trG2_offdiag=trG2-diagG2,**az)
 if trace:
  out['trace_field_sha_equal']=fieldsha==trace['hash'];out['trace_pair_sha_equal']=pairsha==trace.get('pairSha');out['trace_rawPressure_error']=az['rawPressure']-trace['rawPressure'];out['trace_rate_error']=az['crit_rate']-trace['crit_rate'];out['trace_Db_error']=az['bprime']-trace['Db']
 return {k:(float(v) if isinstance(v,np.generic) else v) for k,v in out.items()}

def series(a,grid):
 return (np.fft.fftshift(a),int(np.fft.fftshift(grid.f)[0]))
def derive(g,u,x,t,dt,fieldsha,pairsha,trace):
 rho=float(x[0,0]-x[1,0]);mid=float((x[0,0]+x[1,0])/2)
 def avg(*ar):
  coeff=np.array([1.],complex);kmin=0
  for a,k in ar:coeff=np.convolve(coeff,a);kmin+=k
  f=np.arange(len(coeff))+kmin
  return float(np.sum(coeff*np.exp(1j*f*mid)*np.sinc(f*rho/(2*np.pi))).real)
 def cov(a,b):return avg(a,b)-avg(a)*avg(b)
 def deriv(a):return (a[0]*1j*(np.arange(len(a[0]))+a[1]),a[1])
 def ss(arr,grid):return series(arr.sum(axis=(1,2)),grid)
 h=Grid(fft.next_fast_len(4*g.cut+2),workers=2);pad=embed(u,g,h)
 p,w,N,ur,omr=h.pressure_full(pad);del N,ur,omr,pad
 hp=Grid(fft.next_fast_len(6*g.cut+2),workers=2)
 ub=hp.inv(embed(u,g,hp));wb=hp.inv(embed(w,h,hp));del w
 pt=np.zeros((hp.n,)*3,complex)
 for i in range(3):
  for j in range(i,3):
   zz=ub[i]*wb[i] if i==j else ub[i]*wb[j]+ub[j]*wb[i]
   pt+=-2*hp.k[i]*hp.k[j]*hp.fwd(zz)*hp.ki
 pt[0,0,0]=0;del ub,wb
 u1=ss(u[0],g);s=ss(1j*g.k[0]*u[0],g);ds=ss(-g.k2*1j*g.k[0]*u[0],g)
 K11=ss(-h.k[0]**2*p,h)
 b=-avg(s);m=avg(s);var=avg(s,s)-m*m;mu3=avg(s,s,s)-3*m*avg(s,s)+2*m**3
 varTerms=[4*b*var,-mu3,-2*cov(s,K11),2*NU*cov(s,ds)]
 # independent line mean from full material s equation on symmetry axis
 smaterial=(-avg(s,s)-avg(K11)+NU*avg(ds))
 avg_sprime=smaterial+var
 avg_s2prime=-2*avg(s,s,s)-2*avg(s,K11)+2*NU*avg(s,ds)+avg(s,s,s)-m*avg(s,s)
 var_direct=avg_s2prime-2*m*avg_sprime
 klist=[];ktlist=[]
 for i in range(3):
  for j in range(3):
   klist.append(ss((-h.k[i]*h.k[j]+(h.k2/3 if i==j else 0))*p,h))
   ktlist.append(ss((-hp.k[i]*hp.k[j]+(hp.k2/3 if i==j else 0))*pt,hp))
 del p,pt
 k=klist[0];kt=ktlist[0];a=avg(k);a_euler=avg(kt);a_adv=avg(u1,deriv(k));a_cov=cov(s,k);aprime=a_euler+a_adv+a_cov
 norm2=sum(avg(z,z) for z in klist);A=np.sqrt(max(0,norm2));normEuler=2*sum(avg(z,dz) for z,dz in zip(klist,ktlist))
 normAdv=2*sum(avg(z,u1,deriv(z)) for z in klist)
 normCov=sum(avg(s,z,z)-m*avg(z,z) for z in klist)
 Aprime=(normEuler+normAdv+normCov)/(2*A);C=a/A;Cprime=aprime/A-a*Aprime/A**2
 # sampled sign range plus derivative-envelope between points; numerical bounds not interval-certified
 kval=k[0];ks=np.arange(len(kval))+k[1];xx=np.linspace(float(x[1,0]),float(x[0,0]),1025)
 values=(np.exp(1j*xx[:,None]*ks)@kval).real;lip=np.sum(abs(ks*kval));delta=rho/(2*1024)
 hdiff=ss(1j*g.k[1]*u[1]-1j*g.k[2]*u[2],g)
 # y/z symmetric fields K22=K33; exact zero continuum. numerical deviations measured.
 Kdiff=(klist[4][0]-klist[8][0],klist[4][1]);dh=ss(-g.k2*(1j*g.k[1]*u[1]-1j*g.k[2]*u[2]),g)
 h2=avg(hdiff,hdiff)
 h2terms=[-2*b*h2,3*(avg(s,hdiff,hdiff)-m*h2),-2*avg(hdiff,Kdiff),2*NU*avg(hdiff,dh)]
 return dict(t=t,n=g.n,dt=dt,field_sha=fieldsha,pair_sha=pairsha,trace_hash_equal=fieldsha==trace['hash'],trace_pair_equal=pairsha==trace['pairSha'],b=b,var=var,var_terms=varTerms,var_prime=sum(varTerms),var_direct=var_direct,var_residual=sum(varTerms)-var_direct,h2=h2,h2terms=h2terms,h2prime=sum(h2terms),a=a,a_euler=a_euler,a_adv=a_adv,a_cov=a_cov,a_prime=aprime,A=A,A_prime=Aprime,A_prime_terms=[normEuler/(2*A),normAdv/(2*A),normCov/(2*A)],c=C,cprime=Cprime,ampContribution=Aprime*C,shapeContribution=A*Cprime,k_min_sample=float(values.min()),k_max_sample=float(values.max()),k_min_envelope=float(values.min()-lip*delta),k_max_envelope=float(values.max()+lip*delta),sym_norm_residual=norm2-1.5*avg(k,k),axis=np.max(abs(x[:,1:])))
def run_derivative(a):
 raw=Path(a['path']).read_bytes();assert sha(raw)==a['digest'].split(':')[1]
 z=zipfile.ZipFile(io.BytesIO(raw));trace=[json.loads(line) for line in z.read('trace.jsonl').splitlines()]
 def tr(t):return next(r for r in trace if abs(r['t']-t)<1e-10)
 def cp(f):
  bb=z.read(f);assert sha(bb)==z.read(f[:-4]+'.sha256').decode().split()[0];return np.load(io.BytesIO(bb),allow_pickle=False)
 n=cp('t0.40000000_N80.npz');u=n['u'];x=n['x'];t=float(n['t']);dt=float(n['dt']);g=Grid(int(n['n']),2);nextobs=(math.floor(t/.01+1e-8)+1)*.01
 for target in [.43,.44]:
  while t<target-1e-12:
   hs=min(dt,target-t,nextobs-t)
   if hs<1e-13:nextobs+=.01;continue
   result,err=step(g,u,x,hs)
   if err:raise RuntimeError(err)
   u,x,dl,ta=result;t+=hs
   if abs(t-nextobs)<1e-11:t=nextobs;nextobs+=.01
  print(json.dumps(derive(g,u,x,target,dt,sha(u.tobytes()),sha(x.tobytes()),tr(target))),flush=True)
 n=cp('t0.56150000_N128.npz');u=n['u'];x=n['x'];t=float(n['t']);dt=float(n['dt']);g=Grid(int(n['n']),2)
 print(json.dumps(derive(g,u,x,t,dt,sha(u.tobytes()),sha(x.tobytes()),tr(t))),flush=True)

if __name__=='__main__':
 import argparse
 q=argparse.ArgumentParser();q.add_argument('--zip',required=True);q.add_argument('--digest',required=True);a=q.parse_args();run_derivative(dict(path=a.zip,digest=a.digest))
