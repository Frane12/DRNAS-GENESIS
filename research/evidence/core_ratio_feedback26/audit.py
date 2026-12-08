"""Periodic Galerkin trajectory diagnostics + native finite observation queries.
Not R3, not interval enclosures, not a proof of universal decay."""
import numpy as np
import itertools,json,pathlib,subprocess,sys,hashlib,math
out=pathlib.Path("ratio-feedback26-output");out.mkdir(exist_ok=True)
class Flow:
 def __init__(self,n,k):
  self.n=n;self.k=k
  f=np.fft.fftfreq(n,1/n)
  self.ks=np.stack(np.meshgrid(f,f,f,indexing="ij"),axis=-1)
  self.k2=np.sum(self.ks**2,axis=-1)[...,None]
  self.mask=(np.max(abs(self.ks),axis=-1)<=k)[...,None]
 def fft(self,x):return np.fft.fftn(x,axes=(0,1,2),norm="forward")
 def ifft(self,x):return np.fft.ifftn(x,axes=(0,1,2),norm="forward").real
 def proj(self,x):return self.mask*(x-self.ks*np.sum(x*self.ks,axis=-1,keepdims=True)/np.where(self.k2==0,1,self.k2))
 def curl(self,u):return 1j*np.cross(self.ks,u)
 def dot(self,a,b):return float(np.vdot(a,b).real)
 def norm(self,a):return math.sqrt(max(0,self.dot(a,a)))
 def nl(self,u):return self.proj(self.fft(np.cross(self.ifft(u),self.ifft(self.curl(u)))))
 def rhs(self,u,nu):return self.nl(u)-nu*self.k2*u
 def step(self,u,nu,dt):
  a=self.rhs(u,nu);b=self.rhs(u+dt*a/2,nu);c=self.rhs(u+dt*b/2,nu);d=self.rhs(u+dt*c,nu)
  return u+dt*(a+2*b+2*c+d)/6
 def initial(self,seed,kind):
  x,y,z=np.meshgrid(*[2*np.pi*np.arange(self.n)/self.n]*3,indexing="ij")
  rng=np.random.default_rng(seed);a=np.zeros(x.shape+(3,))
  modes=[(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1)]
  if kind==1:modes += [(2,1,0),(0,2,1),(1,0,2)]
  if kind==2:modes=[(1,1,0),(1,-1,0),(0,1,1),(1,0,1),(2,0,1),(1,2,0),(0,0,1),(1,1,1)]
  for i,j,k in modes:
   phase=i*x+j*y+k*z;a+=np.sin(phase)[...,None]*rng.normal(size=3)+np.cos(phase)[...,None]*rng.normal(size=3)
  u=self.proj(self.fft(a));J=self.k2*u;P=self.dot(J,self.nl(u));q=self.dot(J,J)
  assert abs(P)>1e-8
  # Designed positive-production initial ratio, not a blind panel.
  return u*(.12*q/P)

class Geometry(Flow):
 def start(self,m):
  g=np.stack(np.meshgrid(*[2*np.pi*np.arange(self.n)/self.n]*3,indexing="ij"),axis=-1)
  u=np.zeros_like(self.ks,dtype=complex)
  for j in range(m):
   a=2*np.pi*j/m
   center=np.array([np.pi+1.6*np.cos(a),np.pi+1.6*np.sin(a),np.pi+.55*np.sin(2*a+.4)])
   axis=np.array([.65*np.cos(a+.8),.65*np.sin(a+.8),(-1)**j*.8])
   potential=np.exp(2.5*(np.sum(np.cos(g-center),axis=-1)-3))[...,None]*axis
   u+=self.mask*self.curl(self.fft(potential))
  return u*math.sqrt(8/(self.dot(u,u)/2))
 def sample(self,u,nu,t):
  # Diagnostic padding for quartic integrals, not a higher-resolution trajectory.
  M=4*self.k+3; f=np.fft.fftfreq(M,1/M)
  ks=np.stack(np.meshgrid(f,f,f,indexing="ij"),axis=-1);k2=np.sum(ks**2,axis=-1)
  indices=np.arange(-self.k,self.k+1)
  def pad(a):
   b=np.zeros((M,M,M,3),complex)
   b[np.ix_(indices%M,indices%M,indices%M)]=a[np.ix_(indices%self.n,indices%self.n,indices%self.n)]
   return b
  def inv(a):return np.fft.ifftn(a,axes=(0,1,2),norm="forward").real
  def mean(a):return float(np.mean(a))
  def grad(a):return np.stack([inv(1j*ks[...,j:j+1]*a) for j in range(3)],axis=-1)
  def sym(a):return (a+np.swapaxes(a,-1,-2))/2
  def contract(a,b):return np.sum(a*b,axis=-1)
  def mv(a,b):return np.einsum("...ij,...j->...i",a,b)
  up=pad(u); ut=self.rhs(u,nu);utp=pad(ut)
  wp=1j*np.cross(ks,up);w=inv(wp);wt=inv(1j*np.cross(ks,utp))
  A=grad(up);S=sym(A);St=sym(grad(utp));Sw=mv(S,w)
  X=contract(w,w);Ppoint=contract(w,Sw);Z=mean(X)/2
  P=mean(Ppoint);J=self.k2*u;Q=self.dot(J,J);F=P-nu*Q
  E=self.dot(u,u)/2
  # Exact derivative of the finite Galerkin production observable.
  Pd=mean(2*contract(wt,Sw)+contract(w,mv(St,w)))
  Qd=2*self.dot(J,self.k2*ut);Fd=Pd-nu*Qd
  # Continuum-form instantaneous diagnostic at the band-limited state.
  # Pressure Hessian from the full quadratic source, without Galerkin cutoff.
  traceAA=np.einsum("...ij,...ji->...",A,A)
  ph=np.fft.fftn(traceAA,axes=(0,1,2),norm="forward")/np.where(k2==0,1,k2)
  ph[0,0,0]=0
  Hp=np.stack([np.stack([inv(-ks[...,i]*ks[...,j]*ph) for j in range(3)],axis=-1) for i in range(3)],axis=-2)
  pressure=-mean(contract(w,mv(Hp,w)))
  strain2=mean(contract(Sw,Sw))
  vw=nu*mean(2*contract(inv(-k2[...,None]*wp),Sw)+contract(w,mv(sym(grad(-k2[...,None]*up)),w)))
  residual=Pd-(strain2+pressure+vw)
  # Independently calculate the Galerkin projection correction, rather than
  # merely labeling the difference as a numerical residual.
  def ff(a):return np.fft.fftn(a,axes=(0,1,2),norm="forward")
  U=inv(up);nf=ff(np.cross(U,w))
  nf=nf-ks*np.sum(nf*ks,axis=-1,keepdims=True)/np.where(k2[...,None]==0,1,k2[...,None])
  delta=utp-(nf-nu*k2[...,None]*up)
  correction=mean(2*contract(inv(1j*np.cross(ks,delta)),Sw)+contract(w,mv(sym(grad(delta)),w)))
  scale=max(1.,abs(Pd),strain2,abs(pressure),abs(vw))
  correction_error=abs(correction-residual)/scale
  assert correction_error<1e-8,(t,correction_error)
  # Isotropic and anisotropic parts of Hessian of pressure.
  pressure_iso=mean(X*traceAA)/3
  pressure_dev=pressure-pressure_iso
  Qnl=2*self.dot(J,self.k2*self.nl(u));Qvis=-2*nu*self.dot(J,self.k2*J)
  assert abs(Qd-Qnl-Qvis)<1e-8*max(1.,abs(Qnl),abs(Qvis))
  R=P/(nu*Q);Rdot=(Pd-P*Qd/Q)/(nu*Q)
  parts=dict(strain=strain2/(nu*Q),pressure_iso=pressure_iso/(nu*Q),
             pressure_dev=pressure_dev/(nu*Q),visc_P=vw/(nu*Q),
             projection=correction/(nu*Q),Q_nonlinear=-R*Qnl/Q,Q_viscous=-R*Qvis/Q)
  assert abs(sum(parts.values())-Rdot)<1e-8*max(1.,sum(abs(v) for v in parts.values()))
  # Orientation term is nonnegative, strain evolution contributes -strain2.
  amp=2*mean(np.divide(Ppoint**2,X,out=np.zeros_like(X),where=X>1e-28))
  orient=2*strain2-amp
  assert orient>=-1e-8*max(1,strain2)
  # Eigensystem: actual weighted alignment and contributions for all three axes.
  lam,V=np.linalg.eigh(S);proj=np.einsum("...ij,...i->...j",V,w)
  weights=np.mean(proj**2,axis=(0,1,2))/(2*Z)
  eigP=np.mean(lam*proj**2,axis=(0,1,2))
  assert abs(float(eigP.sum())-P)<1e-8*max(1,abs(P),strain2)
  # Signed normalized mean stretching, and its exact Galerkin derivative.
  s=P/(2*Z);sd=Pd/(2*Z)-P*F/(2*Z*Z)
  tail=self.dot(self.curl(u)*(np.max(abs(self.ks),axis=-1)[...,None]>=self.k-1),self.curl(u))/(2*Z)
  return dict(t=t,E=E,Z=Z,F=F,P=P,Q=Q,Pd=Pd,Qd=Qd,Fd=Fd,pressure=pressure,strain2=strain2,visc_production=vw,
    truncation_residual=residual,orientation=orient,amplitude=amp,alignment=weights.tolist(),axis_production=eigP.tolist(),s=s,sd=sd,tail_fraction=tail,R=R,Rdot=Rdot,ratio_parts=parts,correction_error=correction_error,Qnl=Qnl,Qvis=Qvis,pressure_iso=pressure_iso,pressure_dev=pressure_dev)
 def run(self,m,nu=.04,T=.54,dt_factor=1.):
  u=self.start(m);rows=[self.sample(u,nu,0.)];t=0.;steps=0
  for j in range(1,round(T/.015)+1):
   target=j*.015
   while target-t>1e-12:
    speed=float(np.max(np.linalg.norm(self.ifft(u),axis=-1)))
    dt=min(dt_factor*.005,dt_factor*.20/max(1e-12,speed*math.sqrt(3)*self.k),dt_factor*.2/(nu*3*self.k*self.k),target-t)
    u=self.step(u,nu,dt);t+=dt;steps+=1
    assert steps<30000
   rows.append(self.sample(u,nu,target))
  crossings=[]
  for a,b in zip(rows,rows[1:]):
   if a["F"]>0>=b["F"]:
    f=a["F"]/(a["F"]-b["F"]);crossings.append(dict(t=a["t"]+f*(b["t"]-a["t"]),bracket=[a,b]))
  energy=sum(.0075*(a["Z"]+b["Z"]) for a,b in zip(rows,rows[1:]))
  p=dict(m=m,N=self.n,K=self.k,nu=nu,dt_factor=dt_factor,steps=steps,crossings=crossings,energy_defect=abs(rows[-1]["E"]-rows[0]["E"]+2*nu*energy)/rows[0]["E"],
   max_tail=max(r["tail_fraction"] for r in rows),max_relative_truncation=max(abs(r["truncation_residual"])/max(1,abs(r["Pd"]),r["strain2"],abs(r["pressure"]),abs(r["visc_production"])) for r in rows))
  return p,rows

panels=[];traces=[]
# Same six-component field; progressively increase retained bandwidth.
# One half-step and one viscosity control. No parameter tuning after results.
for m,n,k,nu,d in [(6,30,9,.04,1.),(6,42,13,.04,1.),(6,42,13,.04,.5),(6,54,17,.04,1.),(6,42,13,.07,1.)]:
 p,rs=Geometry(n,k).run(m,nu,dt_factor=d);panels.append(p);traces.append(rs)
 p["max_correction_error"]=max(r["correction_error"] for r in rs)
 roots=[]
 for c in p["crossings"]:
  a,b=c["bracket"];f=a["F"]/(a["F"]-b["F"])
  vals={key:(1-f)*a[key]+f*b[key] for key in ["Rdot","Pd","Qd","P","Q","tail_fraction","correction_error"]}
  vals["t"]=c["t"];vals["bracket"]=[a["t"],b["t"]]
  vals["ratio_parts"]={key:(1-f)*a["ratio_parts"][key]+f*b["ratio_parts"][key] for key in a["ratio_parts"]}
  # Report interpolation of derivatives, not a validated root enclosure.
  vals["without_projection_Rdot"]=vals["Rdot"]-vals["ratio_parts"]["projection"]
  vals["relative_projection"]=abs(vals["ratio_parts"]["projection"])/max(1e-30,sum(abs(x) for x in vals["ratio_parts"].values()))
  roots.append(vals)
 p["root_diagnostics"]=roots
 print("PANEL",json.dumps({key:v for key,v in p.items() if key!="crossings"}),flush=True)
(out/"traces.json").write_text(json.dumps(dict(panels=panels,traces=traces),indent=2))
domain=[(i,r) for i,rs in enumerate(traces) for r in rs]
eps=1e-7
queries=[
 ("ratio_falls_while_enstrophy_grows",lambda r:r["Rdot"]<-eps and r["R"]>1+eps),
 ("ratio_rises_while_enstrophy_decays",lambda r:r["Rdot"]>eps and r["R"]<1-eps),
 ("ratio_falls_with_growing_production",lambda r:r["Rdot"]<-eps and r["Pd"]>eps),
 ("ratio_falls_with_decreasing_dissipation",lambda r:r["Rdot"]<-eps and r["Qd"]<-eps),
 ("ratio_falls_without_projection_contribution",lambda r:r["Rdot"]<-eps and r["Rdot"]-r["ratio_parts"]["projection"]<-eps),
 ("ratio_fall_depends_on_projection_sign",lambda r:r["Rdot"]<-eps and r["Rdot"]-r["ratio_parts"]["projection"]>eps),
 ("deviatoric_pressure_opposes_ratio_growth",lambda r:r["ratio_parts"]["pressure_dev"]<-eps),
 ("isotropic_pressure_opposes_ratio_growth",lambda r:r["ratio_parts"]["pressure_iso"]<-eps),
 ("negative_ratio_derivative_with_all_terms_nonnegative",lambda r:r["Rdot"]<-eps and min(r["ratio_parts"].values())>=0),
 ("viscosity_Q_term_positive_for_positive_ratio",lambda r:r["R"]>eps and r["ratio_parts"]["Q_viscous"]>eps),
]
bits=(len(domain)-1).bit_length();native=[]
for name,pred in queries:
 allowed=[q for q,(i,r) in enumerate(domain) if pred(r)]
 expected="SAT" if allowed else "UNSAT"
 clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(bits))+" 0" for i in range(2**bits) if i not in allowed]
 src=out/(name+".cnf");cert=out/(name+".cert")
 src.write_text("p cnf "+str(bits)+" "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
 raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
 (out/(name+".json")).write_text(raw);result=json.loads(raw);assert result["status"]==expected and cert.is_file()
 ex=None
 if allowed:
  i,r=domain[allowed[0]];ex=dict(N=panels[i]["N"],nu=panels[i]["nu"],**{k:r[k] for k in ["t","R","Rdot","Pd","Qd","ratio_parts"]})
 row=dict(name=name,status=expected,count=len(allowed),example=ex,cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest());native.append(row);print("NATIVE",json.dumps(row),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="periodic finite Galerkin; exact projection correction at sampled states, not error enclosure or R3 proof",panels=panels,native=native),indent=2))
print("NATIVE_RATIO_FEEDBACK26_VERIFIED",len(native),len(domain),flush=True)
