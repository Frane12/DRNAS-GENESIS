"""Periodic Galerkin trajectory diagnostics + native finite observation queries.
Not R3, not interval enclosures, not a proof of universal decay."""
import numpy as np
import itertools,json,pathlib,subprocess,sys,hashlib,math
out=pathlib.Path("dynamic-refeeding21-output");out.mkdir(exist_ok=True)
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
  return dict(t=t,E=E,Z=Z,F=F,alpha=alpha,beta=beta,gate=gate,fh=fh,clock=clock,clock_gated=clock if gate>1 else 0.,self_rate=self_rate,mixed=mixed,identity_error=err,cutoff=cutoff,high_modes=int(np.sum(mask*self.mask)),nu=nu)
 def run(self,seed,kind,nu,T=.8):
  u=self.initial(seed,kind);Z0=self.dot(self.curl(u),self.curl(u))/2;rows=[self.sample(u,nu,Z0,0.)];t=0.
  steps=0;maxcfl=0.
  for j in range(1,round(T/.02)+1):
   target=j*.02
   while target-t>1e-12:
    speed=float(np.max(np.linalg.norm(self.ifft(u),axis=-1)))
    dt=min(.006*(4/self.k),.25/max(1e-12,speed*math.sqrt(3)*self.k),.25/(nu*3*self.k**2),target-t)
    maxcfl=max(maxcfl,speed*math.sqrt(3)*self.k*dt);u=self.step(u,nu,dt);t+=dt;steps+=1
    assert steps<50000
   rows.append(self.sample(u,nu,Z0,target))
  def integ(key):
   return sum(.01*(a[key]+b[key]) for a,b in zip(rows,rows[1:]))
  eps=1e-7*max(1.,max(abs(r["F"]) for r in rows))
  signs=[1 if r["F"]>eps else -1 if r["F"]<-eps else 0 for r in rows]
  nz=[s for s in signs if s]
  turns=sum(a==1 and b==-1 for a,b in zip(nz,nz[1:]));refeed=sum(a==-1 and b==1 for a,b in zip(nz,nz[1:]))
  summary=dict(seed=seed,kind=kind,N=self.n,K=self.k,nu=nu,steps=steps,maxcfl=maxcfl,turns=turns,refeed=refeed,positive_global=sum(s==1 for s in signs),positive_self=sum(r["self_rate"]>eps for r in rows),open_gate=sum(r["gate"]>1+1e-7 for r in rows),max_gate=max(r["gate"] for r in rows),clock_integral=integ("clock"),gated_integral=integ("clock_gated"),energy_defect=abs(rows[-1]["E"]-rows[0]["E"]+2*nu*integ("Z"))/max(1.,rows[0]["E"]),identity_error=max(r["identity_error"] for r in rows))
  return summary,rows
all_runs=[];summaries=[]
for seed,kind in [(1901,0),(1902,1),(1903,2)]:
 for nu in [.035,.08]:
  for n,k in [(14,4),(18,5)]:
   summary,rows=Flow(n,k).run(seed,kind,nu);summaries.append(summary);all_runs.append(rows)
   print("TRAJECTORY",json.dumps(summary),flush=True)
(out/"traces.json").write_text(json.dumps(dict(summaries=summaries,traces=all_runs),indent=2))
# Observation queries only: encode measured classifications, forbid padding indices.
# Numerical tolerance is conservative but NOT a certified interval.
domain=[(i,j,r,s) for i,rs in enumerate(all_runs) for j,(r,s) in enumerate(zip(rs,rs[1:]))]
def rising(r,s,k):return s[k]>r[k]+1e-6*max(1.,abs(r[k]))
def falling(r,s,k):return r[k]>s[k]+1e-6*max(1.,abs(r[k]))
def pos(r,k):return r[k]>1e-6*max(1.,abs(r["F"]))
queries=[
 ("global_growth_with_both_factors_increasing",lambda r,s:pos(r,"F") and pos(s,"F") and rising(r,s,"alpha") and rising(r,s,"fh")),
 ("global_growth_without_factor_decrease",lambda r,s:pos(r,"F") and pos(s,"F") and not falling(r,s,"alpha") and not falling(r,s,"fh")),
 ("positive_self_high_with_closed_gate",lambda r,s:pos(r,"self_rate") and r["gate"]<1-1e-6),
 ("open_gate_with_negative_self_high",lambda r,s:r["gate"]>1+1e-6 and r["self_rate"]<-1e-6),
 ("global_growth_with_negative_self_high",lambda r,s:pos(r,"F") and r["self_rate"]<-1e-6),
 ("high_self_growth_while_global_decays",lambda r,s:pos(r,"self_rate") and r["F"]<-1e-6),
 ("clock_increases_while_global_decays",lambda r,s:r["F"]<-1e-6 and s["F"]<-1e-6 and rising(r,s,"clock")),
 ("sampled_global_refeeding",lambda r,s:r["F"]<-1e-6 and s["F"]>1e-6),
 ("both_factors_increase_at_fixed_cutoff_modes",lambda r,s:r["high_modes"]==s["high_modes"] and rising(r,s,"alpha") and rising(r,s,"fh")),
]
bits=(len(domain)-1).bit_length();native=[]
for name,pred in queries:
 allowed=[i for i,(_,_,r,s) in enumerate(domain) if pred(r,s)]
 expected="SAT" if allowed else "UNSAT"
 clauses=[" ".join(str(-(j+1) if i>>j&1 else j+1) for j in range(bits))+" 0" for i in range(2**bits) if i not in allowed]
 src=out/(name+".cnf");cert=out/(name+".cert")
 src.write_text("p cnf "+str(bits)+" "+str(len(clauses))+"\n"+"\n".join(clauses)+"\n")
 raw=subprocess.check_output([sys.executable,"runtime/core/run.py",str(src),str(cert),"--seconds","20","--audit-seconds","20"],text=True)
 (out/(name+".json")).write_text(raw);result=json.loads(raw);assert result["status"]==expected and cert.is_file()
 ex=None
 if allowed:
  i,j,r,s=domain[allowed[0]];ex=dict(run=i,seed=summaries[i]["seed"],N=summaries[i]["N"],nu=r["nu"],t=r["t"],F=[r["F"],s["F"]],alpha=[r["alpha"],s["alpha"]],fh=[r["fh"],s["fh"]],gate=r["gate"],self_rate=r["self_rate"])
 row=dict(name=name,status=expected,count=len(allowed),example=ex,cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest());native.append(row);print("NATIVE",json.dumps(row),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="periodic finite Galerkin, observed labels only, not rigorous time intervals or R3",summaries=summaries,native=native),indent=2))
print("NATIVE_DYNAMIC_REFEEDING21_VERIFIED",len(native),len(domain),flush=True)
