"""Evolve tagged solenoidal vorticity with the common full periodic NS velocity.
Tags are linear components, not uniquely identified material vortex tubes.
Finite Galerkin diagnostics and native observation queries, not R3 proof."""
import numpy as np
import pathlib, json, subprocess, sys, hashlib, math
out=pathlib.Path("vortex-network23-output");out.mkdir(exist_ok=True)
class Flow:
 def __init__(self,n,k,m):
  self.n=n;self.k=k;self.m=m
  f=np.fft.fftfreq(n,1/n)
  self.ks=np.stack(np.meshgrid(f,f,f,indexing="ij"),axis=-1)
  self.k2=np.sum(self.ks**2,axis=-1)[...,None]
  self.mask=(np.max(abs(self.ks),axis=-1)<=k)[...,None]
  self.grid=np.stack(np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing="ij"),axis=-1)
 def fft(self,x):return np.fft.fftn(x,axes=(-4,-3,-2),norm="forward")
 def ifft(self,x):return np.fft.ifftn(x,axes=(-4,-3,-2),norm="forward").real
 def curl(self,w):return 1j*np.cross(self.ks,w)
 def vel(self,w):return self.curl(w)/np.where(self.k2==0,1,self.k2)
 def inner(self,a,b):return float(np.vdot(a,b).real)
 def initial(self):
  tags=[]
  for j in range(self.m):
   a=2*np.pi*j/self.m
   center=np.array([np.pi+1.6*np.cos(a),np.pi+1.6*np.sin(a),np.pi+.55*np.sin(2*a+.4)])
   axis=np.array([.65*np.cos(a+.8),.65*np.sin(a+.8),(-1)**j*.8])
   potential=np.exp(2.5*(np.sum(np.cos(self.grid-center),axis=-1)-3))[...,None]*axis
   u=self.mask*self.curl(self.fft(potential));tags.append(self.curl(u))
  w=np.stack(tags);u=self.vel(w.sum(axis=0))
  return w*math.sqrt(8/(self.inner(u,u)/2))
 def rhs(self,w,nu):
  u=self.ifft(self.vel(w.sum(axis=0)))
  return self.mask*self.curl(self.fft(np.cross(u,self.ifft(w))))-nu*self.k2*w
 def step(self,w,nu,dt):
  a=self.rhs(w,nu);b=self.rhs(w+dt*a/2,nu);c=self.rhs(w+dt*b/2,nu);d=self.rhs(w+dt*c,nu)
  return w+dt*(a+2*b+2*c+d)/6
 def sample(self,w,nu,t):
  omega=w.sum(axis=0);u=self.vel(omega);J=self.curl(omega);W=self.ifft(w);U=self.vel(w)
  O=W.sum(axis=0);Ur=self.ifft(u)
  P=self.inner(J,self.fft(np.cross(Ur,O)));Q=self.inner(J,J);E=self.inner(u,u)/2;Z=self.inner(omega,omega)/2
  M=np.empty((self.m,self.m));L=np.empty_like(M)
  for j in range(self.m):
   grad=np.stack([self.ifft(1j*self.ks[...,i:i+1]*U[j]) for i in range(3)],axis=-1)
   S=(grad+np.swapaxes(grad,-1,-2))/2
   SO=np.einsum("...ab,...b->...a",S,O)
   M[:,j]=np.mean(np.sum(W*SO,axis=-1),axis=(1,2,3))
   L[:,j]=np.mean(np.einsum("i...a,...ab,i...b->i...",W,S,W),axis=(1,2,3))
  err=abs(float(M.sum())-P)/max(1,abs(P),nu*Q)
  assert err<1e-8,(t,err)
  # Cross terms matter: Z is NOT sum of positive tag norms.
  gram=np.real(w.reshape(self.m,-1).conj()@w.reshape(self.m,-1).T)/2
  assert abs(float(gram.sum())-Z)<1e-8*max(1,Z)
  tagQ=np.sum(abs(self.curl(w))**2,axis=(1,2,3,4))
  tagged_rates=L.sum(axis=1)-nu*tagQ
  dW=self.rhs(w,nu)
  tag_actual=np.real(np.sum(w.conj()*dW,axis=(1,2,3,4)))
  tag_err=float(np.max(abs(tagged_rates-tag_actual)))/max(1.,float(np.max(abs(tag_actual))),float(np.max(nu*tagQ)))
  assert tag_err<1e-8,(t,tag_err)
  cross=M.copy();np.fill_diagonal(cross,0)
  tail=np.max(abs(self.ks),axis=-1)[...,None]>=self.k-1
  return dict(t=t,E=E,Z=Z,F=P-nu*Q,P=P,Q=Q,M=M.tolist(),tag_stretch=L.tolist(),tag_rates=tagged_rates.tolist(),
              cross_enstrophy=float(gram.sum()-np.trace(gram)),self_production=float(np.trace(M)),cross_production=float(cross.sum()),
              identity_error=err,tag_error=tag_err,tail_fraction=self.inner(omega*tail,omega)/(2*Z))
 def run(self,nu=.04,T=.6):
  w=self.initial();t=0.;rows=[self.sample(w,nu,t)];steps=0
  for j in range(1,round(T/.03)+1):
   target=j*.03
   while target-t>1e-12:
    speed=float(np.max(np.linalg.norm(self.ifft(self.vel(w.sum(axis=0))),axis=-1)))
    dt=min(.006,.22/max(1e-12,speed*math.sqrt(3)*self.k),.2/(nu*3*self.k*self.k),target-t)
    w=self.step(w,nu,dt);t+=dt;steps+=1
    assert steps<30000
   rows.append(self.sample(w,nu,target))
  integral=sum(.015*(a["Z"]+b["Z"]) for a,b in zip(rows,rows[1:]))
  eps=1e-8*max(1,max(abs(r["F"]) for r in rows));signs=[1 if r["F"]>eps else -1 for r in rows if abs(r["F"])>eps]
  result=dict(m=self.m,N=self.n,K=self.k,nu=nu,steps=steps,initial_F=rows[0]["F"],final_F=rows[-1]["F"],
   downcrossings=sum(a==1 and b==-1 for a,b in zip(signs,signs[1:])),upcrossings=sum(a==-1 and b==1 for a,b in zip(signs,signs[1:])),
   energy_fraction=(rows[0]["E"]-rows[-1]["E"])/rows[0]["E"],
   energy_defect=abs(rows[-1]["E"]-rows[0]["E"]+2*nu*integral)/rows[0]["E"],
   max_tail_fraction=max(r["tail_fraction"] for r in rows),max_identity_error=max(r["identity_error"] for r in rows),max_tag_error=max(r["tag_error"] for r in rows))
  return result,rows
panels=[];traces=[]
for m in (2,3,6,12):
 for n,k in [(16,5),(22,7)]:
  p,r=Flow(n,k,m).run();panels.append(p);traces.append(r);print("PANEL",json.dumps(p),flush=True)
(out/"traces.json").write_text(json.dumps(dict(panels=panels,traces=traces),indent=2))
# L_ij is the stretching of tag i by tag j; positive directed loops
# are simultaneous graph diagnostics, not paths of energy transport.
def cycle(L):
 m=len(L);eps=1e-8*max(1,max(abs(x) for row in L for x in row))
 graph=[[j for j in range(m) if i!=j and L[j][i]>eps] for i in range(m)]
 def dfs(i,path):
  for j in graph[i]:
   if j==path[0] and len(path)>=3:return True
   if j not in path and len(path)<m and dfs(j,path+[j]):return True
  return False
 return any(dfs(i,[i]) for i in range(m))
def mutual(L):
 eps=1e-8*max(1,max(abs(x) for row in L for x in row))
 return any(L[i][j]>eps and L[j][i]>eps for i in range(len(L)) for j in range(i))
domain=[(i,r) for i,rs in enumerate(traces) for r in rs]
queries=[
 ("positive_mutual_stretching",lambda r:mutual(r["tag_stretch"])),
 ("positive_directed_cycle_length_at_least_three",lambda r:cycle(r["tag_stretch"])),
 ("cycle_while_global_enstrophy_decreases",lambda r:cycle(r["tag_stretch"]) and r["F"]<-1e-7),
 ("mutual_stretching_while_global_enstrophy_decreases",lambda r:mutual(r["tag_stretch"]) and r["F"]<-1e-7),
 ("tag_grows_while_global_enstrophy_decreases",lambda r:max(r["tag_rates"])>1e-7 and r["F"]<-1e-7),
 ("global_growth_while_cross_production_negative",lambda r:r["cross_production"]<-1e-7 and r["F"]>1e-7),
 ("global_growth_without_positive_total_production",lambda r:r["P"]<=0 and r["F"]>1e-7),
 ("global_decay_despite_positive_cross_production",lambda r:r["cross_production"]>1e-7 and r["F"]<-1e-7),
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
  i,r=domain[allowed[0]];ex=dict(m=panels[i]["m"],N=panels[i]["N"],t=r["t"],F=r["F"],cross_production=r["cross_production"],tag_stretch=r["tag_stretch"],tag_rates=r["tag_rates"])
 row=dict(name=name,status=expected,count=len(allowed),example=ex,cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest());native.append(row);print("NATIVE",json.dumps(row),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="periodic finite tagged decomposition; nonunique tags; no continuum certificate",panels=panels,native=native),indent=2))
print("NATIVE_VORTEX_NETWORK23_VERIFIED",len(native),len(domain),flush=True)
