"""Periodic Galerkin trajectory diagnostics + native finite observation queries.
Not R3, not interval enclosures, not a proof of universal decay."""
import numpy as np
import itertools,json,pathlib,subprocess,sys,hashlib,math
out=pathlib.Path("anisotropic-loss27-output");out.mkdir(exist_ok=True)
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

class Loss(Geometry):
 def sample(self,u,nu,t,pad_factor=1):
  ut=self.rhs(u,nu);w0=self.curl(u);wt0=self.curl(ut);J=self.k2*u
  Q=self.dot(J,J);Qd=2*self.dot(J,self.k2*ut)
  P=self.dot(J,self.nl(u));Z=self.dot(w0,w0)/2;E=self.dot(u,u)/2
  M=(4*self.k+3) if pad_factor==1 else (6*self.k+3)
  f=np.fft.fftfreq(M,1/M);ks=np.stack(np.meshgrid(f,f,f,indexing="ij"),axis=-1)
  ids=np.arange(-self.k,self.k+1)
  def pad(a):
   b=np.zeros((M,M,M,3),complex)
   b[np.ix_(ids%M,ids%M,ids%M)]=a[np.ix_(ids%self.n,ids%self.n,ids%self.n)]
   return b
  def inv(a):return np.fft.ifftn(a,axes=(0,1,2),norm="forward").real
  def grad(a):return np.stack([inv(1j*ks[...,j:j+1]*a) for j in range(3)],axis=-1)
  def dot(a,b):return np.sum(a*b,axis=-1)
  def mv(a,b):return np.einsum("...ij,...j->...i",a,b)
  def tmv(a,b):return np.einsum("...ij,...i->...j",a,b)
  w=inv(pad(w0));wt=inv(pad(wt0));A=grad(pad(w0));B=grad(pad(wt0))
  m=np.sqrt(dot(w,w));good=m>1e-12*max(1.,float(m.max()))
  xi=np.divide(w,m[...,None],out=np.zeros_like(w),where=good[...,None])
  xi[...,0]+=~good
  xid=np.divide(wt-xi*dot(xi,wt)[...,None],m[...,None],out=np.zeros_like(w),where=good[...,None])
  g=tmv(A,xi);gd=tmv(B,xi)+tmv(A,xid)
  a=mv(A,xi);ad=mv(B,xi)+mv(A,xid)
  b=dot(xi,a);bd=dot(xid,a)+dot(xi,ad)
  sq=np.sum(A*A,axis=(-1,-2));sqd=2*np.sum(A*B,axis=(-1,-2))
  mag=dot(g,g);magd=2*dot(g,gd);ax=dot(a,a);axd=2*dot(a,ad)
  am=b*b;amd=2*b*bd
  values=[am,mag-am,ax-am,sq-mag-ax+am]
  rates=[amd,magd-amd,axd-amd,sqd-magd-axd+amd]
  names=["ax_mag","tr_mag","ax_dir","tr_dir"]
  D={k:nu*float(np.mean(v)) for k,v in zip(names,values)}
  Dd={k:nu*float(np.mean(v)) for k,v in zip(names,rates)}
  assert min(D.values())>=-1e-9*max(1,nu*Q)
  # div omega=0 implies tr_dir >= ax_mag/2 (tangential block trace).
  assert float(np.min(values[3]-values[0]/2))>=-1e-8*max(1,float(sq.max()))
  err=abs(sum(D.values())-nu*Q)/max(1.,nu*Q)
  derr=abs(sum(Dd.values())-nu*Qd)/max(1.,sum(abs(x) for x in Dd.values()),abs(nu*Qd))
  assert max(err,derr)<1e-9
  # Differentiate global dissipation tensor in fixed Cartesian directions.
  flat=A.reshape(-1,3,3)
  T=nu*np.einsum("nki,nkj->ij",flat,flat)/(M**3)
  eig=np.linalg.eigvalsh(T);assert eig[0]>=-1e-8
  # Independently calculate exact time derivative of production on the retained field.
  Sw=np.zeros_like(w)
  Ugrad=grad(pad(u));S=(Ugrad+np.swapaxes(Ugrad,-1,-2))/2
  Utgrad=grad(pad(ut));St=(Utgrad+np.swapaxes(Utgrad,-1,-2))/2
  Sw=mv(S,w)
  Pd=float(np.mean(2*dot(wt,Sw)+dot(w,mv(St,w))))
  R=P/(nu*Q);Rdot=(Pd-P*Qd/Q)/(nu*Q)
  rparts={k:-R*v/(nu*Q) for k,v in Dd.items()}
  assert abs(Rdot-(Pd/(nu*Q)+sum(rparts.values())))<1e-9*max(1.,abs(Rdot),sum(abs(x) for x in rparts.values()))
  frac={k:v/(nu*Q) for k,v in D.items()}
  tail=self.dot(w0*(np.max(abs(self.ks),axis=-1)[...,None]>=self.k-1),w0)/(2*Z)
  return dict(t=t,E=E,Z=Z,F=P-nu*Q,P=P,Q=Q,Pd=Pd,Qd=Qd,R=R,Rdot=Rdot,
   D=D,Dd=Dd,fractions=frac,ratio_loss_parts=rparts,ratio_prod=Pd/(nu*Q),
   ax_fraction=frac["ax_mag"]+frac["ax_dir"],direction_fraction=frac["ax_dir"]+frac["tr_dir"],
   tensor_eigs=eig.tolist(),tensor_anisotropy=float(eig[-1]/max(eig[0],1e-30)),
   div_max=float(np.max(abs(np.trace(A,axis1=-2,axis2=-1)))),
   near_zero_gradient_fraction=float(np.mean(sq*(~good)))/max(Q,1e-30),
   split_error=err,derivative_error=derr,tail=tail)
 def run(self,m,nu,T=.48,dt_factor=1.):
  u=self.start(m);rows=[self.sample(u,nu,0.)];t=0.;steps=0;roots=[];pad_checks=[]
  h=.02
  for j in range(1,round(T/h)+1):
   target=j*h
   while target-t>1e-12:
    speed=float(np.max(np.linalg.norm(self.ifft(u),axis=-1)))
    dt=min(dt_factor*.005,dt_factor*.20/max(1e-12,speed*math.sqrt(3)*self.k),dt_factor*.2/(nu*3*self.k*self.k),target-t)
    u=self.step(u,nu,dt);t+=dt;steps+=1
    assert steps<30000
   r=self.sample(u,nu,target);a=rows[-1];rows.append(r)
   if a["F"]>0>=r["F"]:
    f=a["F"]/(a["F"]-r["F"])
    def lin(k):return (1-f)*a[k]+f*r[k]
    root={k:lin(k) for k in ["t","Rdot","Pd","Qd","ax_fraction","direction_fraction","tensor_anisotropy","tail"]}
    for k in ["D","Dd","fractions","ratio_loss_parts"]:
     root[k]={q:(1-f)*a[k][q]+f*r[k][q] for q in a[k]}
    root["bracket"]=[a["t"],r["t"]];roots.append(root)
    # Check quadrature sensitivity at the first state after crossing.
    b=self.sample(u,nu,target,pad_factor=2)
    pad_checks.append(dict(t=target,max_fraction_error=max(abs(r["fractions"][k]-b["fractions"][k]) for k in r["fractions"]),
     max_derivative_difference=max(abs(r["Dd"][k]-b["Dd"][k]) for k in r["Dd"])/max(1.,sum(abs(v) for v in b["Dd"].values()))))
  ed=abs(rows[-1]["E"]-rows[0]["E"]+2*nu*sum(h*(a["Z"]+b["Z"])/2 for a,b in zip(rows,rows[1:])))/rows[0]["E"]
  return dict(m=m,N=self.n,K=self.k,nu=nu,steps=steps,roots=roots,pad_checks=pad_checks,energy_defect=ed,
   max_tail=max(r["tail"] for r in rows),max_split_error=max(r["split_error"] for r in rows),
   max_derivative_error=max(r["derivative_error"] for r in rows),
   max_zero_gradient_fraction=max(r["near_zero_gradient_fraction"] for r in rows)),rows
panels=[];traces=[]
# Same fixed six-component field and a second three-component geometry.
for m,n,k,nu in [(6,30,9,.04),(6,42,13,.04),(6,54,17,.04),(6,42,13,.07),(3,42,13,.04)]:
 p,rs=Loss(n,k).run(m,nu);panels.append(p);traces.append(rs);print("PANEL",json.dumps(p),flush=True)
(out/"traces.json").write_text(json.dumps(dict(panels=panels,traces=traces),indent=2))
domain=[(i,r) for i,rs in enumerate(traces) for r in rs]
eps=1e-7
queries=[
 ("transverse_loss_dominates_axial",lambda r:r["ax_fraction"]<.5-eps),
 ("axial_loss_dominates_transverse",lambda r:r["ax_fraction"]>.5+eps),
 ("direction_loss_dominates_magnitude",lambda r:r["direction_fraction"]>.5+eps),
 ("all_directional_losses_grow_before_turnover",lambda r:r["R"]>1+eps and r["Rdot"]<-eps and min(r["Dd"].values())>eps),
 ("direction_loss_grows_while_magnitude_loss_falls",lambda r:r["Dd"]["ax_dir"]+r["Dd"]["tr_dir"]>eps and r["Dd"]["ax_mag"]+r["Dd"]["tr_mag"]<-eps),
 ("transverse_direction_loss_grows_before_turnover",lambda r:r["R"]>1+eps and r["Rdot"]<-eps and r["Dd"]["tr_dir"]>eps),
 ("ratio_falls_while_total_loss_falls",lambda r:r["R"]>1+eps and r["Rdot"]<-eps and r["Qd"]<-eps),
 ("violate_tangential_trace_reserve",lambda r:r["D"]["tr_dir"]<r["D"]["ax_mag"]/2-eps),
 ("nonnegative_ratio_with_negative_all_four_loss_derivatives",lambda r:r["R"]>1+eps and max(r["Dd"].values())<-eps),
 ("global_dissipation_tensor_anisotropy_over_two",lambda r:r["tensor_anisotropy"]>2+eps),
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
  i,r=domain[allowed[0]];ex=dict(N=panels[i]["N"],m=panels[i]["m"],nu=panels[i]["nu"],**{k:r[k] for k in ["t","R","Rdot","D","Dd","ax_fraction","direction_fraction","tensor_anisotropy"]})
 row=dict(name=name,status=expected,count=len(allowed),example=ex,cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest());native.append(row);print("NATIVE",json.dumps(row),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="periodic finite Galerkin; local axis split with quadrature comparison; finite observation SAT only; no R3 proof",panels=panels,native=native),indent=2))
print("NATIVE_ANISOTROPIC_LOSS27_VERIFIED",len(native),len(domain),flush=True)
