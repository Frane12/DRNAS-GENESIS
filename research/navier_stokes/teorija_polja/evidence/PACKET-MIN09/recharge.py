"""Unforced 3D periodic NS adversarial stress. A finite Galerkin experiment, not a continuum proof."""
import argparse,json,time
from pathlib import Path
import numpy as np
import scipy.fft as fft

def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
class Grid:
 def __init__(self,n,cut=True):
  self.n=n;self.ax=np.rint(fft.fftfreq(n)*n).astype(int);self.az=np.arange(n//2+1);self.k=np.array(np.meshgrid(self.ax,self.ax,self.az,indexing='ij'),float);self.k2=np.sum(self.k**2,axis=0);self.inv2=np.divide(1.,self.k2,out=np.zeros_like(self.k2),where=self.k2>0);self.mask=(np.max(abs(self.k),axis=0)<n/3) if cut else np.ones(self.k2.shape,bool);self.mask[0,0,0]=False;self.w=np.ones(n//2+1);self.w[1:-1]=2
 def F(self,x):return fft.rfftn(x,axes=(-3,-2,-1),workers=2)/self.n**3
 def inv(self,x):return fft.irfftn(x,s=(self.n,)*3,axes=(-3,-2,-1),workers=2)*self.n**3
 def proj(self,v):return (v-self.k*np.sum(self.k*v,axis=0)*self.inv2)*self.mask
 def ip(self,a,b):return float(np.sum((a.conj()*b).real*self.w))
 def curl(self,v):return 1j*cross(self.k,v)
 def N(self,v):return self.proj(self.F(cross(self.inv(v),self.inv(self.curl(v)))))
 def rhs(self,v,nu):return self.N(v)-nu*self.k2*v
 def G(self,v):return self.ip(v,self.k2*v)
 def norm(self,v,G):return v*np.sqrt(G/self.G(v))
 def grad(self,v,N=None):
  if N is None:N=self.N(v)
  y=self.inv(self.k2*v);return self.proj(self.k2*N+self.F(cross(self.inv(self.curl(v)),y))+self.curl(self.F(cross(y,self.inv(v)))))
def pad(v,g,h):
 out=np.zeros((3,h.n,h.n,h.n//2+1),complex);ix=g.ax%h.n;iz=g.az;out[:,ix[:,None,None],ix[None,:,None],iz[None,None,:]]=v;return out
def optimize(g,seed,G,nu,steps):
 rng=np.random.default_rng(seed);r=np.sqrt(g.k2);support=(r<=6)&(r>0)
 v=g.norm(g.proj(g.F(rng.standard_normal((3,g.n,g.n,g.n))))*support*np.exp(-((r-3.5)/1.8)**2),G)
 def obj(v):return g.ip(g.k2*v,g.N(v))-nu*g.ip(g.k2*v,g.k2*v)
 first=old=obj(v);raw=g.proj(g.F(rng.standard_normal((3,g.n,g.n,g.n))))*support;d=raw-v*g.ip(g.k2*v,raw)/G;grad=g.grad(v)-2*nu*g.k2**2*v;eps=1e-5;fd=(obj(g.norm(v+eps*d,G))-obj(g.norm(v-eps*d,G)))/(2*eps);gd=g.ip(grad,d)
 for i in range(steps):
  d=(g.grad(v)-2*nu*g.k2**2*v)*support*g.inv2;d-=v*g.ip(g.k2*v,d)/G;dg=g.G(d)
  if dg<1e-20:break
  d*=np.sqrt(G/dg);alpha=.12
  for _ in range(10):
   c=g.norm(v+alpha*d,G);value=obj(c)
   if value>old+1e-10:break
   alpha*=.5
  else:break
  v,old=c,value
 return v,dict(seed=seed,initial=first,optimized=old,iterations=i+1,gradient_rel_error=abs(fd-gd)/max(1,abs(fd),abs(gd)))

def audit(g,v,nu):
 # Full continuum instantaneous tangent at a finite Fourier polynomial.
 # M=3N/2 > 4K, K<N/3. Products up to degree four integrate without aliasing.
 h=Grid(3*g.n//2,False);z=pad(v,g,h); w=h.curl(z)
 u=h.inv(z);om=h.inv(w)
 def deriv(z):return np.array([h.inv(1j*h.k[j]*z) for j in range(3)])
 A=deriv(z);dw=deriv(w);S=(A+A.swapaxes(0,1))/2
 def mul(A,v):return np.einsum("ij...,j...->i...",A,v)
 def dot(a,b):return float(np.mean(np.sum(a*b,axis=0)))
 Sw=mul(S,om);I=dot(om,Sw);P=h.ip(h.k2*z,h.k2*z);G=h.G(z);E=h.ip(z,z)/2
 # Poisson pressure Hessian: Delta p=-tr((grad u)^2).
 trA2=np.einsum("ij...,ji...->...",A,A);ph=h.F(trA2)*h.inv2
 H=np.array([[h.inv(-h.k[i]*h.k[j]*ph) for j in range(3)] for i in range(3)])
 deform=dot(Sw,Sw);pressure=-dot(om,mul(H,om))
 # Exact trace / trace-free pressure Hessian decomposition, with Poisson trace audit.
 trH=np.trace(H,axis1=0,axis2=1);om2=np.sum(om*om,axis=0)
 pressure_trace=-float(np.mean(om2*trH))/3
 pressure_dev=pressure-pressure_trace
 trace_prediction=float(np.mean(om2*(np.sum(S*S,axis=(0,1))-om2/2)))/3
 assert abs(pressure_trace-trace_prediction)<2e-8*max(1,abs(pressure_trace),abs(trace_prediction))
 del H,trA2,ph,trH,om2
 lapw=h.inv(-h.k2*w);lapA=deriv(-h.k2*z);lapS=(lapA+lapA.swapaxes(0,1))/2
 visc_I=nu*(2*dot(lapw,Sw)+dot(om,mul(lapS,om)));del lapA,lapS
 # P' = 2 grad omega:grad(S omega)-2 grad omega:grad u transport-2nu||Delta omega||².
 stretchP=2*float(np.mean(np.sum(dw*deriv(h.F(Sw)),axis=(0,1))))
 advP=-2*float(np.mean(np.einsum("ki...,kj...,ji...->...",dw,A,dw)))
 viscP=-2*nu*dot(lapw,lapw)
 # Direct tangent independently from velocity RHS, full bandwidth and truncated.
 N=h.N(z);f=N-nu*h.k2*z
 keep=np.max(abs(h.k),axis=0)<g.n/3
 def direct(f):
  wt=h.inv(h.curl(f));At=deriv(f);St=(At+At.swapaxes(0,1))/2
  return 2*dot(wt,Sw)+dot(om,mul(St,om)),2*h.ip(h.k2*z,h.k2*f)
 If,Pf=direct(f);Ig,Pg=direct(f*keep)
 Ip=deform+pressure+visc_I;Pp=stretchP+advP+viscP
 assert abs(If-Ip)<2e-8*max(1,abs(If),abs(deform),abs(pressure),abs(visc_I)),(If,Ip)
 assert abs(Pf-Pp)<2e-8*max(1,abs(Pf),abs(stretchP),abs(advP),abs(viscP)),(Pf,Pp)
 R=I/(nu*P)
 Rdot=(If-R*nu*Pf)/(nu*P);Rdot_g=(Ig-R*nu*Pg)/(nu*P)
 # This rate measures growth relative to G²; finite time integral of G follows energy.
 excess=(I-nu*P)/(G*G)
 # Signed b derivative; positive part is only differentiable a.e.
 bdot=(If-nu*Pf)/(G*G)-4*G*excess**2
 bdot_g=(Ig-nu*Pg)/(G*G)-4*G*excess**2
 # Full instantaneous tangent and finite Galerkin tangent differ for I'.
 # The explicit quotient derivative is cross-checked from the signed G'.
 assert abs(bdot-((If-nu*Pf)*G-2*(I-nu*P)*2*(I-nu*P))/G**3)<2e-8*max(1,abs(bdot))
 return dict(bdot_full=bdot,bdot_galerkin=bdot_g,b_source_full=(If-nu*Pf)/G**2,b_normalization=-4*G*excess**2,b_source_pressure_trace=pressure_trace/G**2,b_source_pressure_dev=pressure_dev/G**2,b_source_deform=deform/G**2,b_source_viscous_I=visc_I/G**2,b_source_dissipation_renewal=-nu*Pf/G**2,pressure_trace=pressure_trace,pressure_dev=pressure_dev,E=E,G=G,P=P,I=I,R=R,Rdot=Rdot,Rdot_galerkin=Rdot_g,I_dot_full=If,I_dot_galerkin=Ig,I_dot_deformation=deform,I_dot_pressure=pressure,I_dot_viscous=visc_I,P_dot_full=Pf,P_dot_galerkin=Pg,P_dot_stretch=stretchP,P_dot_transport=advP,P_dot_viscous=viscP,I_identity_error=If-Ip,P_identity_error=Pf-Pp,turn_margin=If-nu*Pf,normalized_excess=excess,discarded_I_dot=If-Ig,nonlinear_residual_relative=np.sqrt(h.ip(N*(~keep),N*(~keep))/max(h.ip(N,N),1e-300)))
def run(a):
 g0=Grid(24);x=np.arange(g0.n)*2*np.pi/g0.n;X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
 if a.kind=='optimized':
  opts=[optimize(g0,s,144,.0005,35) for s in range(4)];v0,info=max(opts,key=lambda x:x[1]['optimized']);print('OPTIMIZATION',info,flush=True)
 elif a.kind in ('shear','tail','heat-tail'):v0=g0.proj(g0.F(np.array([np.sin(Y),0*X,0*X])))
 elif a.kind=='tg':v0=g0.norm(g0.proj(g0.F(np.array([np.sin(X)*np.cos(Y)*np.cos(Z),-np.cos(X)*np.sin(Y)*np.cos(Z),0*X]))),144)
 else:
  r=np.sqrt(g0.k2);v0=g0.norm(g0.proj(g0.F(np.random.default_rng(a.seed).standard_normal((3,g0.n,g0.n,g0.n))))*((r<=6)&(r>0))*np.exp(-((r-3.5)/1.8)**2),144)
 g=Grid(a.n)
 if a.kind in ('tail','heat-tail'):
  assert a.freq>=3 and a.freq<a.n/3
  x=np.arange(a.n)*2*np.pi/a.n;X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
  if a.kind=='heat-tail':
   field=np.array([np.sin(Y)+np.sin(a.freq*Y)/a.freq**2,0*X,0*X])
  else:field=np.array([np.sin(Y),0*X,np.sin(X)-np.cos(X)*np.sin(Y)+np.sin(a.freq*X)/a.freq**2])
  v=g.proj(g.F(field))
 else:v=g.proj(pad(v0,g0,g))
 t=0.;steps=0;rows=[];a.out.mkdir(parents=True,exist_ok=True)
 # Fixed physical radial cutoffs; all moments use identical volume-average convention.
 cuts=np.array([0,4,8,12,16,24]);masks=[g.k2>=K*K for K in cuts]
 nu=a.nu;alpha=2*nu*cuts**2
 def band(v,f):
  N=f+nu*g.k2*v
  power=np.sum(abs(v)**2,axis=0)*g.w
  work=np.sum((v.conj()*N).real,axis=0)*g.w
  m=[];tr=[];loss=[]
  for mask in masks:
   p=power[mask];w=work[mask];l=g.k2[mask]
   E=.5*p.sum();G=(l*p).sum();P=(l*l*p).sum();Q=(l**3*p).sum()
   m.append([E,G,P]);tr.append([w.sum(),2*(l*w).sum(),2*(l*l*w).sum()]);loss.append([nu*G,2*nu*P,2*nu*Q])
  return np.array(m),np.array(tr),np.array(loss)
 initial,_,_=band(v,g.rhs(v,nu));signed=np.zeros_like(initial);plus=np.zeros_like(initial);minus=np.zeros_like(initial);lossint=np.zeros_like(initial);drop=np.zeros_like(initial)
 heat=initial[:,1].copy()
 def diag():
  row=dict(t=t,**audit(g,v,a.nu))
  E0=rows[0]['E'] if rows else row['E'];G0=rows[0]['G'] if rows else row['G']
  B=max(0.,row['normalized_excess']);c=E0*row['normalized_excess']/a.nu
  clock=1-row['E']/E0
  factor=E0**2/(a.nu**2*row['G'])
  row.update(B=B,c=c,energy_clock=clock,c_clock_dot_full=factor*row['bdot_full'],c_clock_dot_galerkin=factor*row['bdot_galerkin'],c_clock_source=factor*row['b_source_full'],c_clock_normalization=-4*c*c)
  # Diagnostic only: a sampled maximum is not an interval supremum.
  sampled_cmax=max([0.,c]+[r['c'] for r in rows])
  row.update(sampled_cmax=sampled_cmax,sampled_envelope_logG=2*sampled_cmax*clock,logG_ratio=float(np.log(row['G']/G0)))
  if rows:
   prev=rows[-1]; row['bdot_secant']=(row['normalized_excess']-prev['normalized_excess'])/(t-prev['t'])
   row['clock_ledger_trapezoid']=prev.get('clock_ledger_trapezoid',0.)+(c+prev['c'])*(clock-prev['energy_clock'])
  else: row['clock_ledger_trapezoid']=0.
  m,j,loss=band(v,g.rhs(v,nu))
  defect=m-initial-signed+lossint
  # Corrected variable removes P' and its potentially huge sixth-order moment exactly.
  z=E0*row['P']/row['G']**2;d=c+z
  sourceI=E0**2*row['I_dot_full']/(nu**2*row['G']**3)
  dclock=sourceI-4*c*d
  zclock=E0**2*row['P_dot_full']/(nu*row['G']**3)-4*c*z
  assert abs(dclock-(row['c_clock_dot_full']+zclock))<1e-8*max(1,abs(dclock),abs(zclock),abs(row['c_clock_dot_full']))
  row.update(corrected_d=d,storage_z=z,d_clock_source=sourceI,d_clock_dot=dclock,storage_clock_dot=zclock)
  row["bands"]=[]
  for i,K in enumerate(cuts):
   # Downward P variation <= initial P + positive nonlinear P influx.
   cap=nu*(initial[i,2]+plus[i,2])
   down=nu*drop[i,2]
   row["bands"].append(dict(K=int(K),E=float(m[i,0]),G=float(m[i,1]),P=float(m[i,2]),J_energy=float(j[i,0]),J_enstrophy=float(j[i,1]/2),J_palinstrophy=float(j[i,2]/2),Q=float(loss[i,2]/(2*nu)),net_moment_rate=(j[i]-loss[i]).tolist(),signed_transfer=signed[i].tolist(),positive_transfer=plus[i].tolist(),negative_transfer=minus[i].tolist(),dissipation_integral=lossint[i].tolist(),ledger_defect=defect[i].tolist(),P_downward_nu=down,P_downward_cap=cap,cap_margin=cap-down,G_heat_envelope=float(heat[i]),G_heat_margin=float(heat[i]-m[i,1])))
  assert np.max(abs(m[0]-np.array([row['E'],row['G'],row['P']])))<2e-8*max(1,row['P'])
  assert abs(j[0,0])<2e-8*max(1,row['E'])
  assert abs(j[0,1]/2-row['I'])<2e-8*max(1,abs(row['I']))
  assert abs(j[0,2]-loss[0,2]-row['P_dot_full'])<2e-8*max(1,abs(row['P_dot_full']),abs(j[0,2]),loss[0,2])
  if a.kind=='heat-tail':
   k=a.freq;idx=1;expected=.5*np.exp(-2*nu*k*k*t)
   assert abs(m[idx,2]-expected)<2e-6,(m[idx,2],expected)
   assert abs(j[idx,2])<1e-9 and abs(nu*drop[idx,2]-nu*(.5-expected))<2e-7
  rows.append(row)
  if a.kind=='tail' and t==0:
   k=a.freq;nu=a.nu
   expected=dict(E=.625+.25/k**4,G=1.5+.5/k**2,P=2.5,I=.25,I_dot_full=5/16-nu+1/(4*k*k),P_dot_full=1.5-6*nu-nu*k*k)
   for key,val in expected.items():assert abs(row[key]-val)<2e-8*max(1,abs(val)),(key,row[key],val)
   assert abs(row['I_dot_pressure'])<1e-8
   assert row['c']>0
  if a.kind=='shear':
   assert abs(row['E']-.25*np.exp(-2*a.nu*t))<1e-9 and abs(row['I'])<1e-10 and abs(row['Rdot'])<1e-8,row
   assert abs(row['bdot_full']+2*a.nu**2/row['G'])<1e-8,row
  print(json.dumps(row),flush=True);(a.out/'trace.json').write_text(json.dumps(rows,indent=2))
 diag()
 while t<a.T-1e-12:
  speed=float(np.max(np.sqrt(np.sum(g.inv(v)**2,axis=0))))
  target=min(a.T,(int((t+1e-10)/a.sample)+1)*a.sample)
  dt=min(a.dt,target-t,.25*(2*np.pi/g.n)/max(speed,1e-15),.3/max(a.nu*float(g.k2[g.mask].max()),1e-15))
  if dt<1e-10:raise RuntimeError('step budget exhausted')
  v1=v;k1=g.rhs(v1,nu);v2=v+dt*k1/2;k2=g.rhs(v2,nu);v3=v+dt*k2/2;k3=g.rhs(v3,nu);v4=v+dt*k3;k4=g.rhs(v4,nu)
  # Integrate signed and gross positive/negative NET BAND work using the same RK4 stages.
  panels=[band(x,f) for x,f in ((v1,k1),(v2,k2),(v3,k3),(v4,k4))]
  heat*=np.exp(-alpha*dt)
  for weight,stage,(_,j,loss) in zip((1,2,2,1),(0,.5,.5,1),panels):
   h=dt*weight/6;signed+=h*j;plus+=h*np.maximum(j,0);minus+=h*np.maximum(-j,0);lossint+=h*loss;drop+=h*np.maximum(loss-j,0)
   heat+=h*np.exp(-alpha*dt*(1-stage))*np.maximum(j[:,1],0)
  v=g.proj(v+dt*(k1+2*k2+2*k3+k4)/6);t+=dt;steps+=1
  assert np.isfinite(v).all()
  if abs(t-target)<1e-10:diag()
  if steps>200000:raise RuntimeError('step budget exhausted')
 np.savez_compressed(a.out/'checkpoint.npz',v=v,n=a.n,t=t,nu=a.nu)
 print(json.dumps(dict(status='COMPLETED',n=a.n,kind=a.kind,t=t,steps=steps,nu=a.nu)),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--nu',type=float,required=True);p.add_argument('--T',type=float,required=True);p.add_argument('--dt',type=float,default=.0025);p.add_argument('--sample',type=float,default=.02);p.add_argument('--kind',choices=['optimized','tg','random','shear','tail','heat-tail'],required=True);p.add_argument('--seed',type=int,default=173);p.add_argument('--freq',type=int,default=6);p.add_argument('--out',type=Path,required=True);run(p.parse_args())
