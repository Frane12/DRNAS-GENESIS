"""Evolve tagged solenoidal vorticity with the common full periodic NS velocity.
Tags are linear components, not uniquely identified material vortex tubes.
Finite Galerkin diagnostics and native observation queries, not R3 proof."""
import numpy as np
import pathlib, json, subprocess, sys, hashlib, math
out=pathlib.Path("overlap-gram24-output");out.mkdir(exist_ok=True)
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

class AuditFlow(Flow):
 def sample(self,w,nu,t):
  row=super().sample(w,nu,t)
  m=self.m;W=self.ifft(w);omega=w.sum(axis=0);u=self.vel(omega)
  grad=np.stack([self.ifft(1j*self.ks[...,i:i+1]*u) for i in range(3)],axis=-1)
  S=(grad+np.swapaxes(grad,-1,-2))/2
  J=self.curl(w);a=w.reshape(m,-1);b=J.reshape(m,-1)
  G=np.real(a.conj()@a.T);D=np.real(b.conj()@b.T)
  H=np.empty((m,m))
  for j in range(m):
   SW=np.einsum("...ab,...b->...a",S,W[j])
   H[:,j]=np.mean(np.sum(W*SW,axis=-1),axis=(1,2,3))
  H=(H+H.T)/2
  Gdot=2*(H-nu*D)
  dw=self.rhs(w,nu).reshape(m,-1)
  exact=np.real(dw.conj()@a.T+a.conj()@dw.T)
  scale=max(1.,np.max(abs(exact)),np.max(abs(H)),nu*np.max(abs(D)))
  assert np.max(abs(Gdot-exact))/scale<1e-8
  idx=np.triu_indices(m,1);cs=float(2*H[idx].sum());cd=float(-2*nu*D[idx].sum());cprime=cs+cd
  own=float(np.trace(Gdot)/2)
  assert abs(own+cprime-row["F"])<1e-8*max(1.,abs(own),abs(cprime))
  ev=np.linalg.eigvalsh(G);assert ev[0]>-1e-9*max(1,ev[-1])
  # rho derivative: separates norm growth from changing overlap/alignment.
  rho=np.zeros_like(G);rd=np.zeros_like(G)
  for i in range(m):
   for j in range(m):
    if G[i,i]>1e-16 and G[j,j]>1e-16:
     norm=math.sqrt(G[i,i]*G[j,j]);rho[i,j]=G[i,j]/norm
     rd[i,j]=Gdot[i,j]/norm-rho[i,j]*(Gdot[i,i]/G[i,i]+Gdot[j,j]/G[j,j])/2
  # Exact relabeling using two proportional tags: each follows the same linear
  # tagged equation. Equal tags and signed tags leave total omega unchanged.
  # Gdot transformed directly from actual derivative of omega, no new PDE.
  F=row["F"];eq=[.5,.5];signed=[2.,-1.]
  def relabel(c):
   z=np.stack([v*omega for v in c]);zd=np.stack([v*self.rhs(w,nu).sum(axis=0) for v in c])
   assert self.inner(z.sum(axis=0)-omega,z.sum(axis=0)-omega)<1e-16*max(1.,self.inner(omega,omega))
   p=self.inner(zd[0],z[1])+self.inner(z[0],zd[1])
   assert abs(p-2*c[0]*c[1]*F)<1e-8*max(1.,abs(F))
   return p
  row.update(Cprime=cprime,Cstrain=cs,Cvisc=cd,own_rate=own,rho=rho.tolist(),rho_dot=rd.tolist(),G=G.tolist(),Gdot=Gdot.tolist(),
             equal_split_Cprime=relabel(eq),signed_split_Cprime=relabel(signed),gram_error=float(np.max(abs(Gdot-exact))/scale))
  return row
panels=[];traces=[]
for m,n,k in [(2,16,5),(2,22,7),(3,22,7),(6,22,7)]:
 p,rs=AuditFlow(n,k,m).run();panels.append(p);traces.append(rs)
 r=rs[17] # t=.51
 p.update(max_gram_error=max(x["gram_error"] for x in rs),t051={key:r[key] for key in ["t","F","own_rate","Cprime","Cstrain","Cvisc","rho","rho_dot","tag_rates","equal_split_Cprime","signed_split_Cprime"]})
 print("PANEL",json.dumps(p),flush=True)
(out/"traces.json").write_text(json.dumps(dict(panels=panels,traces=traces),indent=2))
domain=[(i,r) for i,rs in enumerate(traces) for r in rs]
eps=1e-7
queries=[
 ("all_tags_grow_while_total_decays",lambda r:min(r["tag_rates"])>eps and r["F"]<-eps),
 ("negative_overlap_due_to_strain_alone",lambda r:r["Cprime"]<-eps and r["Cstrain"]<-eps and r["Cvisc"]>=0),
 ("negative_overlap_due_to_viscosity_alone",lambda r:r["Cprime"]<-eps and r["Cvisc"]<-eps and r["Cstrain"]>=0),
 ("both_terms_negative",lambda r:r["Cstrain"]<-eps and r["Cvisc"]<-eps),
 ("negative_overlap_without_negative_contributor",lambda r:r["Cprime"]<-eps and r["Cstrain"]>=0 and r["Cvisc"]>=0),
 ("global_decay_with_all_tags_growing_and_nonnegative_overlap",lambda r:r["F"]<-eps and min(r["tag_rates"])>eps and r["Cprime"]>=0),
 ("overlap_sign_reversal_by_signed_relabeling",lambda r:r["F"]<-eps and r["equal_split_Cprime"]<-eps and r["signed_split_Cprime"]>eps),
 ("negative_overlap_while_total_grows",lambda r:r["Cprime"]<-eps and r["F"]>eps),
 ("negative_alignment_derivative_during_collective_decay",lambda r:r["F"]<-eps and any(r["rho_dot"][i][j]<-eps for i in range(len(r["rho_dot"])) for j in range(i))),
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
  i,r=domain[allowed[0]];ex=dict(m=panels[i]["m"],N=panels[i]["N"],**{key:r[key] for key in ["t","F","own_rate","Cprime","Cstrain","Cvisc","tag_rates","equal_split_Cprime","signed_split_Cprime"]})
 row=dict(name=name,status=expected,count=len(allowed),example=ex,cert_sha256=hashlib.sha256(cert.read_bytes()).hexdigest());native.append(row);print("NATIVE",json.dumps(row),flush=True)
(out/"summary.json").write_text(json.dumps(dict(scope="periodic finite tagged decomposition; nonunique tags; no continuum certificate",panels=panels,native=native),indent=2))
print("NATIVE_OVERLAP_GRAM24_VERIFIED",len(native),len(domain),flush=True)
