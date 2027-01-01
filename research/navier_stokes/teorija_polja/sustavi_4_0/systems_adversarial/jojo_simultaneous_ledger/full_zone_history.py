"""Full pressure-source partition on one native periodic 3DNS path.
All scalar channels advected/diffused with same actual u. Explicit fluid
projection and scalar projection/quadrature remainder, not energy sources.
The scalar sum independently time-integrates projected environment q."""
from transported_return import *
from fluid3d.simultaneous.flow import mv
NAMES=['initial','core_before_first','core_after_first','environment_pressure','cubic','viscous','fluid_projection','moving_mask','scalar_projection_quadrature']
class Full(Diagnostic):
 def adv(self,u,h):
  gh=self.gh
  return -1j*np.sum(gh.k*gh.hat(u*gh.real(h)),0)
 def stage(self,s,x,h,birth,t,diag=False,initial=False):
  g=self.g;gp=self.gp;gh=self.gh;u=gp.real(s.a);A=gp.gradient(s.a);S=sym(A)
  q=np.einsum('ij...,ji...->...',A,A)
  At=gp.gradient(s.R);qt=2*np.einsum('ij...,ji...->...',A,At)
  LapA=gp.gradient(-g.q*s.a)
  visD=2*self.nu*np.einsum('ij...,ji...->...',A,LapA)
  cubic=-2*np.einsum('ij...,jk...,ki...->...',A,A,A,optimize=True)
  qh=self.f(q);gradq=self.inv(1j*self.k*qh);lapq=self.inv(-np.sum(self.k*self.k,0)*qh)
  advq=np.sum(u*gradq,0)
  Z=.5*np.sum(g.weight*g.q*np.sum(abs(s.a)**2,axis=0))
  Zp=np.sum(g.weight*g.q*np.real(np.sum(s.a.conj()*s.R,axis=0)))
  rho=.2+.4*self.z0/(self.z0+Z);rhop=-.4*self.z0*Zp/(self.z0+Z)**2
  v=g.point(s.a,x[:,None])[:,0]
  dx=self.x-x[:,None,None,None];dx-=g.period[:,None,None,None]*np.rint(dx/g.period[:,None,None,None])
  r=np.sqrt(np.sum(dx*dx,0));n=np.divide(dx,r,out=np.zeros_like(dx),where=r>0)
  y=np.clip(r/rho-1,0,1);mu=1-10*y**3+15*y**4-6*y**5
  der=-30*y*y*(1-y)**2;der2=-60*y*(1-y)*(1-2*y)
  mt=der*(-np.sum(v[:,None,None,None]*n,0)/rho-r/rho*rhop/rho)
  grad=der*n/rho;lap=der2/rho**2+np.divide(2*der,rho*r,out=np.zeros_like(r),where=r>0)
  z=1-mu;zt=-mt;gz=-grad;lz=-lap
  b=gh.hat(z*q)
  if initial:return b
  bt=gh.hat(z*qt+zt*q)
  cqh=self.f(mu*q);SHc=np.zeros(self.shape);SHe=np.zeros(self.shape)
  for i in range(3):
   for j in range(i,3):
    fac=-(1 if i==j else 2)*self.k[i]*self.k[j]*self.invq
    SHc+=S[i,j]*self.inv(fac*cqh)
    SHe+=S[i,j]*self.inv(fac*(qh-cqh))
  qc=-2*SHc;qe=-2*SHe
  rq=qt+advq-cubic-visD-qc-qe
  mask=q*(zt+np.sum(u*gz,0)-self.nu*lz)-2*self.nu*np.sum(gz*gradq,0)
  F=np.zeros_like(h);F[1+birth]=gh.hat(z*qc);F[3]=gh.hat(z*qe);F[4]=gh.hat(z*cubic);F[5]=gh.hat(z*(visD-self.nu*lapq));F[6]=gh.hat(z*rq);F[7]=gh.hat(mask)
  Ft=bt-self.adv(u,b)+self.nu*gh.q*b
  F[8]=Ft-F.sum(0)
  dh=F.copy()
  for j in range(len(h)):
   if np.any(h[j]):dh[j]+=self.adv(u,h[j])-self.nu*gh.q*h[j]
  if not diag:return dh,None
  comm=-self.adv(u,b)-gh.hat(np.sum(u*(z*gradq+q*gz),0))
  # Additional remaining difference from non-bandlimited mask derivative / quadrature.
  diff=F[8]-comm
  w=g.point(s.w,x[:,None])[:,0];allh=np.concatenate([h,b[None],h.sum(0)[None]])
  K=np.stack([gh.point((self.hs*hh).reshape(9,-1),x[:,None])[:,0].reshape(3,3) for hh in allh])
  gp=np.array([-w@HH@w for HH in K])
  wg=self.gp.real(s.w);zone=np.zeros((len(allh),3,3))
  for i in range(3):
   for j in range(i,3):
    val=-np.mean(gh.real(self.hs[i,j]*allh)*(mu*wg[i]*wg[j]),axis=AX)
    zone[:,i,j]=zone[:,j,i]=val
  nrm=lambda hh:float(np.sqrt(np.sum(gh.weight*abs(hh)**2)))
  return dh,dict(t=t,Z=float(Z),P=float(w@sym(g.point((1j*s.a[:,None]*g.k).reshape(9,-1),x[:,None])[:,0].reshape(3,3))@w),
   marker=gp.tolist(),zone=zone.sum((1,2)).tolist(),relative_state_error=nrm(h.sum(0)-b)/max(nrm(b),1e-300),
   source_remainders=[nrm(F[6]),nrm(F[8]),nrm(comm),nrm(diff)],derivative_identity=nrm(dh.sum(0)-bt-self.adv(u,h.sum(0)-b)+self.nu*gh.q*(h.sum(0)-b)),source_norms=[nrm(f) for f in F])
def run(N,dt,T,nu,eps,pad,hm,out,sample):
 g=Mesh(N,np.sqrt([3.,2.,6.]));X,Y,Z=g.phase;a=g.project(g.hat(np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X+4*np.sin(Y))])));a[:,g.q==0]=0
 z0=.5*np.sum(g.weight*g.q*np.sum(abs(a)**2,axis=0));x=np.array([0.,0.,np.pi])/g.lens
 D=Full(g,nu,z0,pad,hm);h=np.zeros((len(NAMES),D.gh.q.size),complex);rows=[];start=time.time();i0=round(T0/dt);i1=round(T1/dt);iT=round(T/dt)
 key={round(t/dt) for t in (2.32,4.68,6.36,6.4,6.5,7,8,8.5,8.7,8.8) if t<=T}
 def save():Path(out).write_text(json.dumps(dict(N=N,dt=dt,T=T,nu=nu,eps=eps,pad=pad,hm=hm,sample=sample,names=NAMES+['direct','sum'],rows=rows,elapsed=time.time()-start),separators=(',',':'),allow_nan=False))
 for i in range(iT+1):
  s=Stage(g,a,nu);v=g.point(a,x[:,None])[:,0]
  if i==i0:h[0]=D.stage(s,x,h,0,i*dt,initial=True)
  birth=int(i>=i1)
  take=i>=i0 and ((i-i0)%sample==0 or i in key or i==iT)
  if i>=i0:
   h1,row=D.stage(s,x,h,birth,i*dt,take)
   if take:
    rows.append(row)
    if i in key or i==iT:
     print(N,i*dt,'state err',row['relative_state_error'],'zone',row['zone'],'source remainder',row['source_remainders'],'elapsed',time.time()-start,flush=True);save()
  if i==iT:break
  a2=a+dt*s.R/2;x2=x+dt*v/2;s2=Stage(g,a2,nu);v2=g.point(a2,x2[:,None])[:,0]
  a3=a+dt*s2.R/2;x3=x+dt*v2/2;s3=Stage(g,a3,nu);v3=g.point(a3,x3[:,None])[:,0]
  a4=a+dt*s3.R;x4=x+dt*v3;s4=Stage(g,a4,nu);v4=g.point(a4,x4[:,None])[:,0]
  if i>=i0:
   h2,_=D.stage(s2,x2,h+dt*h1/2,birth,(i+.5)*dt)
   h3,_=D.stage(s3,x3,h+dt*h2/2,birth,(i+.5)*dt)
   h4,_=D.stage(s4,x4,h+dt*h3,birth,(i+1)*dt)
   h+=dt*(h1+2*h2+2*h3+h4)/6
  a=g.project(a+dt*(s.R+2*s2.R+2*s3.R+s4.R)/6)
  x=(x+dt*(v+2*v2+2*v3+v4)/6)%g.period
 save()
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',nargs=3,type=int,required=True);p.add_argument('--dt',type=float,default=.02);p.add_argument('--T',type=float,default=8.8);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--pad',type=int,default=5);p.add_argument('--hm',type=int,default=1);p.add_argument('--sample',type=int,default=4);p.add_argument('--out',required=True);run(**vars(p.parse_args()))
