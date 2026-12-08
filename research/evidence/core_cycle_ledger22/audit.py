"""Periodic Galerkin trajectory diagnostics + native finite observation queries.
Not R3, not interval enclosures, not a proof of universal decay."""
import numpy as np
import itertools,json,pathlib,subprocess,sys,hashlib,math
out=pathlib.Path("cycle-ledger22-output");out.mkdir(exist_ok=True)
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
 def orth(self,x,basis):
  # Gram-Schmidt in real Hilbert space of real-valued Fourier fields.
  r=x.copy();B=[]
  for b in basis:
   z=b.copy()
   for v in B:z-=self.dot(z,v)*v
   nz=self.norm(z)
   if nz>1e-12*max(1.,self.norm(b)):B.append(z/nz)
  for v in B:r-=self.dot(r,v)*v
  return r
 def sample(self,u,nu,Z0,t):
  omega=self.curl(u);J=self.k2*u;N=self.nl(u)
  E=self.dot(u,u)/2;Z=self.dot(omega,omega)/2;P=self.dot(J,N);Q=self.dot(J,J);F=P-nu*Q
  cutoff=1.5*(1+Z/Z0)**.4
  mask=self.k2>cutoff**2;w=u*mask;v=u-w;wh=self.curl(w);vl=self.curl(v);Jh=J*mask;Jl=J-Jh
  X=self.dot(wh,wh);Y=self.dot(Jh,Jh);A=self.orth(Jh,[w,wh]);B=Jh-A
  Ns=mask*self.nl(w);R=self.orth(Ns,[1j*self.ks[...,i:i+1]*w for i in range(3)])
  self_rate=self.dot(Jh,Ns)-nu*Y
  # Independently expand the Lamb cross terms instead of defining mixed by subtraction.
  mixed_N=self.proj(self.fft(np.cross(self.ifft(v),self.ifft(vl))+np.cross(self.ifft(v),self.ifft(wh))+np.cross(self.ifft(w),self.ifft(vl))))
  mixed=self.dot(Jl,N)+self.dot(Jh,mixed_N)
  reconstructed=mixed-nu*self.dot(Jl,Jl)+self.dot(R,R)/(4*nu)-nu*self.dot(A-R/(2*nu),A-R/(2*nu))-nu*self.dot(B,B)
  err=abs(F-reconstructed)/max(1.,abs(P),nu*Q)
  assert err<1e-8,(t,err)
  alpha=self.norm(A)/math.sqrt(Y) if Y>0 else 0.;beta=self.norm(R)/(nu*math.sqrt(Y)) if Y>0 else 0.;fh=X/(2*Z) if Z>0 else 0.
  gate=alpha*beta;clock=alpha**4*fh**3*Z**2
  assert self_rate<=nu*Y*(gate-1)+1e-8*max(1.,nu*Y)
  return dict(t=t,E=E,Z=Z,F=F,low_diss=nu*self.dot(Jl,Jl),tail_fraction=self.dot(omega*(np.max(abs(self.ks),axis=-1)[...,None]>=self.k-1),omega)/(2*Z) if Z else 0.,alpha=alpha,beta=beta,gate=gate,fh=fh,clock=clock,clock_gated=clock if gate>1 else 0.,self_rate=self_rate,mixed=mixed,identity_error=err,cutoff=cutoff,high_modes=int(np.sum(mask*self.mask)),nu=nu)

# Re-examine the single previously observed coarse recurrence near t=.30.
# Same initial seed and viscosity, finer spatial / time resolution.
def trial(n,k,dt_factor):
 flow=Flow(n,k);nu=.035;u=flow.initial(1902,1);Z0=flow.dot(flow.curl(u),flow.curl(u))/2
 rows=[flow.sample(u,nu,Z0,0.)];E0=rows[0]["E"];t=0.;steps=0;h=.005;T=.46
 for j in range(1,round(T/h)+1):
  target=j*h
  while target-t>1e-12:
   speed=float(np.max(np.linalg.norm(flow.ifft(u),axis=-1)))
   dt=min(dt_factor*.006*(4/k),dt_factor*.25/max(1e-12,speed*math.sqrt(3)*k),dt_factor*.25/(nu*3*k*k),target-t)
   u=flow.step(u,nu,dt);t+=dt;steps+=1
   assert steps<50000
  rows.append(flow.sample(u,nu,Z0,target))
 def integrate(a,b):
  arow=rows[a];brow=rows[b];ss=rows[a:b+1]
  def trap(fn):
   return sum((y["t"]-x["t"])*(fn(x)+fn(y))/2 for x,y in zip(ss,ss[1:]))
  mw=trap(lambda x:x["mixed"]/(x["Z"]+Z0))
  sw=trap(lambda x:x["self_rate"]/(x["Z"]+Z0))
  dw=trap(lambda x:x["low_diss"]/(x["Z"]+Z0))
  wp=trap(lambda x:max(0,x["self_rate"])/(x["Z"]+Z0))
  wn=trap(lambda x:max(0,-x["self_rate"])/(x["Z"]+Z0))
  dW=math.log((brow["Z"]+Z0)/(arow["Z"]+Z0)); cost=arow["E"]-brow["E"]
  return dict(t0=arow["t"],t1=brow["t"],delta_W=dW,energy_spent=cost,energy_fraction=cost/E0,
              mixed=mw,self_signed=sw,self_positive=wp,self_negative=wn,low_diss=dw,
              W_residual=dW-(mw+sw-dw),energy_defect=(cost-2*nu*trap(lambda x:x["Z"]))/E0)
 # Require sampled signs beyond scale-aware deadband, record all crossings.
 tol=1e-7*max(1,max(abs(r["F"]) for r in rows))
 nonzero=[(i,1 if r["F"]>tol else -1) for i,r in enumerate(rows) if abs(r["F"])>tol]
 cross=[]
 for (i,s),(j,v) in zip(nonzero,nonzero[1:]):
  if s!=v:
   x,y=rows[i],rows[j];root=x["t"]+(y["t"]-x["t"])*x["F"]/(x["F"]-y["F"])
   cross.append(dict(i=i,j=j,t=root,kind="down" if s>0 else "up",bracket=[x["t"],y["t"]],F=[x["F"],y["F"]]))
 # Full sampled refeeding episodes only, from sampled trough to next peak.
 episodes=[]
 for p,c in enumerate(cross):
  if c["kind"]=="up" and p+1<len(cross) and cross[p+1]["kind"]=="down":
   d=cross[p+1];a=c["j"];b=d["i"]
   if b>a:episodes.append(integrate(a,b))
 total=integrate(0,len(rows)-1)
 # Matching physical-time window centered on the previous observed coarse rebound.
 window=integrate(round(.28/h),round(.36/h))
 result=dict(N=n,K=k,dt_factor=dt_factor,seed=1902,nu=nu,steps=steps,E0=E0,Z0=Z0,
             crossings=cross,complete_refeeds=episodes,window_028_036=window,total=total,
             max_tail_fraction=max(r["tail_fraction"] for r in rows),
             max_identity_error=max(r["identity_error"] for r in rows))
 return result,rows

panels=[];traces=[]
for n,k,d in [(14,4,.5),(18,5,.5),(24,7,1.),(24,7,.5),(30,9,1.)]:
 result,rows=trial(n,k,d);panels.append(result);traces.append(rows);print("PANEL",json.dumps(result),flush=True)
(out/"traces.json").write_text(json.dumps(dict(panels=panels,traces=traces),indent=2))
# CORE independently verifies SAT models / UNSAT CNF proofs for observed labels.
# These finite truth-table queries are not continuum certificates.
domain=[(i,j,r,s) for i,rs in enumerate(traces) for j,(r,s) in enumerate(zip(rs,rs[1:]))]
def pos(r,k):return r[k]>1e-6*max(1,abs(r["F"]))
def neg(r,k):return r[k]<-1e-6*max(1,abs(r["F"]))
queries=[
 ("coarse_rebound",lambda i,r,s:panels[i]["N"]==14 and neg(r,"F") and pos(s,"F")),
 ("fine_rebound",lambda i,r,s:panels[i]["N"]>=24 and neg(r,"F") and pos(s,"F")),
 ("fine_global_growth_high_self_decay",lambda i,r,s:panels[i]["N"]>=24 and pos(r,"F") and neg(r,"self_rate")),
 ("fine_positive_self_while_global_decays",lambda i,r,s:panels[i]["N"]>=24 and neg(r,"F") and pos(r,"self_rate")),
 ("fine_growth_without_mixed_or_positive_self",lambda i,r,s:panels[i]["N"]>=24 and pos(r,"F") and r["mixed"]<=0 and r["self_rate"]<=0),
 ("fine_rebound_with_high_self_negative_at_both_ends",lambda i,r,s:panels[i]["N"]>=24 and neg(r,"F") and pos(s,"F") and neg(r,"self_rate") and neg(s,"self_rate")),
 ("fine_energy_increase",lambda i,r,s:panels[i]["N"]>=24 and s["E"]>r["E"]+1e-8*max(1,r["E"])),
 ("fine_clock_growth_while_signed_self_negative",lambda i,r,s:panels[i]["N"]>=24 and neg(r,"self_rate") and neg(s,"self_rate") and s["clock"]>r["clock"]+1e-6*max(1,r["clock"])),
]
bits=(len(domain)-1).bit_length();native=[]
for name,pred in queries:
 allowed=[q for q,(i,j,r,s) in enumerate(domain) if pred(i,r,s)]
 expected="SAT" if allowed else "UNSAT"
 clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(bits))+" 0" for i in range(2**bits) if i not in allowed]
 src=out/(name+".cnf");cert=out/(name+".cert")
 src.write_text("p cnf "+str(bits)+" "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
 raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
 (out/(name+".json")).write_text(raw);result=json.loads(raw);assert result["status"]==expected and cert.is_file()
 ex=None
 if allowed:
  i,j,r,s=domain[allowed[0]];ex=dict(N=panels[i]["N"],dt_factor=panels[i]["dt_factor"],t=r["t"],F=[r["F"],s["F"]],self_rate=[r["self_rate"],s["self_rate"]],mixed=[r["mixed"],s["mixed"]])
 row=dict(name=name,status=expected,count=len(allowed),example=ex,cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest());native.append(row);print("NATIVE",json.dumps(row),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="periodic finite Galerkin sampled trajectories; no global or continuum certificate",panels=panels,native=native),indent=2))
print("NATIVE_CYCLE_LEDGER22_VERIFIED",len(native),len(domain),flush=True)
