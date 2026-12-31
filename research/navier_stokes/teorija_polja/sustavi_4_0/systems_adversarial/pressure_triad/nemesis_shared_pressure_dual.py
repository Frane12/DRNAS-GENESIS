import numpy as np
from itertools import product
from scipy.fft import fftn,ifftn
import hashlib,json,time
class Grid:
 def __init__(self,N,shift=0):
  self.N=N;self.M=4*N+1;self.shape=(self.M,)*3;self.x=np.meshgrid(*[2*np.pi*np.arange(self.M)/self.M+shift]*3,indexing='ij')
  k=np.fft.fftfreq(self.M,1/self.M);self.k=np.array(np.meshgrid(k,k,k,indexing='ij'));self.l=np.sum(self.k**2,axis=0);self.inv_l=np.divide(1,self.l,out=np.zeros_like(self.l),where=self.l>0);self.mask=np.max(np.abs(self.k),axis=0)<=N;self.idx=np.nonzero(self.mask)
  K=self.k[:,self.mask].T.astype(int);self.K=K;self.mode={tuple(k):i for i,k in enumerate(K)}
  self.Kidx=np.flatnonzero((K*K).sum(1)>1);K=K[self.Kidx];self.kh=K
  idx={tuple(k):i for i,k in enumerate(K)}
  self.J=np.array([(i,j,l) for i,x in enumerate(K) for j,y in enumerate(K) if j>i and (l:=idx.get(tuple(-x-y),-1))>j])
  self.sig=np.sum(K[self.J]**2,axis=(1,2));self.rates=np.unique(self.sig)
 def ft(self,x):
  y=fftn(x,axes=(-3,-2,-1),norm='forward');y[...,~self.mask]=0;return y
 def inv(self,x): return ifftn(x,axes=(-3,-2,-1),norm='forward').real
 def proj(self,u):return u-self.k*self.inv_l*np.sum(self.k*u,axis=0)
 def adv(self,u,v):
  U=self.inv(u);return self.ft(sum(U[i]*self.inv(1j*self.k[i]*v) for i in range(3)))
 def curl(self,u):return np.cross(1j*self.k,u,axisa=0,axisb=0,axisc=0)
 def ip(self,a,b):return float(np.vdot(a,b).real)
 def raw(self,u):return -self.adv(u,u)
 def rhs(self,X,nu):
  u,w=X;n=self.raw(u);F=self.proj(n);g=F-n
  return np.stack((F-nu*self.l*u,g-self.adv(u,w)-nu*self.l*w))
 def initial(self,seed='plus'):
  x,y,z=self.x
  if seed=='plus':r=np.stack((-np.sin(y),-np.sin(x),np.cos(y)+np.cos(x+y)))
  elif seed=='minus':r=np.stack((-np.cos(y)-np.sin(y),-np.cos(x),np.cos(x)-np.sin(x)-np.cos(y)-np.sin(y)-np.sin(x+y)))
  elif seed in ('3d','3d2'):
   K=[(1,0,0),(0,1,0),(1,1,0),(1,0,1),(0,1,-1),(0,0,1)]
   rows=[[(1,1-1j,-1-1j),(1+1j,-1+1j,-1j),(-1j,-1-1j,-1-1j),(1+1j,1j,-1j),(1j,-1j,1),(-1,1+1j,1+1j)],[(1+1j,-1+1j,-1),(-1-1j,1,-1-1j),(1j,-1j,-1j),(1-1j,1,0),(1+1j,-1,1-1j),(-1j,1-1j,1)]][seed=='3d2']
   r=np.zeros((3,*self.shape))
   for k,h in zip(K,rows):
    a=np.cross(k,h)/2;phase=sum(k[i]*self.x[i] for i in range(3));r+=2*np.real(a[:,None,None,None]*np.exp(1j*phase))
  return 2*self.proj(self.ft(r))
 def diag(self,u,nu):
  A=self.ip(self.l*u,self.l*u);Z=self.ip(u,self.l*u)/2;n=self.raw(u);F=self.proj(n);g=F-n;P=self.ip(self.l*u,F);Y=P-nu*A;omega=self.curl(u);b=self.proj(-self.adv(omega,omega))/np.sqrt(2*Z*A);h=self.ip(u,b)
  return [Z,Y,A,P,h,b,g]
 def advop(self,u,v,nu):return -self.adv(u,v)-nu*self.l*v
 def adjop(self,u,v,nu):return self.adv(u,v)-nu*self.l*v
 def step(self,v,u0,um,u1,dt,nu):
  A=lambda u,x:self.advop(u,x,nu)
  k1=A(u0,v);k2=A(um,v+dt*k1/2);k3=A(um,v+dt*k2/2);k4=A(u1,v+dt*k3)
  return v+dt*(k1+2*k2+2*k3+k4)/6
 def adjstep(self,q,u0,um,u1,dt,nu):
  A=lambda u,x:self.adjop(u,x,nu)
  qv=q.copy();q1=dt*q/6;q2=dt*q/3;q3=dt*q/3;q4=dt*q/6
  z=A(u1,q4);qv+=z;q3+=dt*z
  z=A(um,q3);qv+=z;q2+=dt*z/2
  z=A(um,q2);qv+=z;q1+=dt*z/2
  qv+=A(u0,q1);return qv
 def tri(self,B,f=None,weights=None):
  K=self.kh;J=self.J;a=B[:,self.mask].T[self.Kidx];pair=lambda x,y:np.sum(x*y,axis=-1)
  out=np.zeros(len(J),complex);qv=np.zeros_like(a);src=np.zeros(len(J),complex)
  if f is not None:c=f[:,self.mask].T[self.Kidx]
  for i in range(3):
   p,q,r=np.roll(J,i,axis=1).T
   fac=-1j*(pair(K[r],K[r])-pair(K[q],K[q]));k=K[q];term=fac*pair(a[p],k);g=pair(a[q],a[r]);out+=term*g
   if f is not None:src+=fac*pair(c[p],k)*g+term*(pair(c[q],a[r])+pair(a[q],c[r]))
   if weights is not None:
    np.add.at(qv,p,(weights*fac*g)[:,None]*k)
    np.add.at(qv,q,(weights*term)[:,None]*a[r])
    np.add.at(qv,r,(weights*term)[:,None]*a[q])
  if weights is None:return out,src
  F=np.zeros_like(B);flat=np.zeros((len(self.K),3),complex);flat[self.Kidx]=qv.conj();F[:,self.mask]=flat.T
  return out,src,self.proj(F)
def evolve(N,dt,T,nu,seed='plus',shift=0):
 g=Grid(N,shift);u=g.initial(seed);X=np.stack([u,u*0]);xs=[X.copy()];d0=g.rhs(X,nu);dr=[d0.copy()]
 for i in range(round(T/dt)):
  p=g.rhs(X+dt*d0/2,nu);q=g.rhs(X+dt*p/2,nu);r=g.rhs(X+dt*q,nu);X=X+dt*(d0+2*p+2*q+r)/6;xs.append(X.copy());d0=g.rhs(X,nu);dr.append(d0.copy())
 xs=np.array(xs);dr=np.array(dr);di=[g.diag(X[0],nu) for X in xs]
 return g,xs,dr,di
def run(N,dt,shift,nu=.01,T=.25,seed='3d',masked=True):
 start=time.monotonic();g,xx,der,di=evolve(N,dt,T,nu,seed,shift)
 u=xx[:,0];w=xx[:,1];B=np.array([g.proj(v) for v in w]);grav=np.array([d[-1] for d in di]);gp=np.array([g.inv(v) for v in grav]);nn=len(u);tt=dt*np.arange(nn);R=di[0][0];q=.025;d=.15;V=1.5;Lg=1+np.log(d/q)
 wg=np.ones(nn)*dt;wg[[0,-1]]*=.5
 # actual Hermite midpoint u using exact endpoint RHS; same passive propagator and transpose
 um=(u[:-1]+u[1:])/2+(dt/8)*(der[:-1,0]-der[1:,0])
 forward=lambda v,i:g.step(v,u[i],um[i],u[i+1],dt,nu)
 back=lambda v,i:g.adjstep(v,u[i],um[i],u[i+1],dt,nu)
 def source_windows(n):
  if not masked:
   if n==0:return {}
   a,b=0,n
  else:
   a=max(0,n-round(d/dt));b=n-round(q/dt)
   if b<=a:return {}
  return {r:dt*(.5 if r in (a,b) else 1.) for r in range(a,b+1)}
 def srcmask(n,r):
  if not masked:return np.ones(g.shape,bool)
  age=(n-r)*dt
  return np.sqrt(np.sum(gp[r]**2,axis=0))>V/(Lg*age)
 def recW(n,lo,hi):
  a=max(tt[n],lo);b=hi;lam=nu*g.sig
  return np.exp(-lam*(a-tt[n]))*(-np.expm1(-lam*max(0,b-a)))/lam
 def ftmask(a):return g.ft(a)
 def weightfun(low,high):
  x=np.zeros(nn);a,b=round(low/dt),round(high/dt);x[a:b+1]=dt;x[[a,b]]*=.5;return x
 Dweight=weightfun(0,.125);Dw=weightfun(.125,T)
 # all nodes verified positive front; half endpoint shared disjoint quadrature conventions
 Z=np.array([v[0] for v in di]);Y=np.array([v[1] for v in di]);assert np.min(Y)>0 and np.min(np.diff(Z))>0
 wp=[];Omega=[];fs=[];rawfs=[];triI=np.zeros(len(g.J));rawTriI=np.zeros(len(g.J));absI=0;rawAbsI=0;ph=[];phraw=[];Fs=[]
 max_passive=0;max_transpose=0;cycle_work_def=0.;cycle_deriv_def=0.;raw_source_def=0.;energy_integral=0.
 for n in range(nn):
  ww=np.zeros_like(u[0]);aw=source_windows(n)
  if aw:
   for r in range(min(aw),n+1):
    if r in aw:ww+=aw[r]*g.ft(srcmask(n,r)*gp[r])
    if r<n:ww=forward(ww,r)
  wp.append(ww)
  wpg=g.inv(ww);om=(np.sqrt(np.sum(wpg**2,axis=0))>V) if masked else np.ones(g.shape,bool);Omega.append(om);vel=om*wpg
  grads=[g.inv(1j*g.k[x]*B[n]) for x in range(3)]
  f=-g.proj(g.ft(sum(vel[x]*grads[x] for x in range(3))));fs.append(f)
  raw=-g.proj(g.adv(w[n],B[n]));rawfs.append(raw)
  tri,sx=g.tri(B[n],f);v=(g.l>1)*B[n];fr=(g.l>1)*f;nv=g.proj(-g.adv(v,v));dp=g.ip(g.l*fr,nv)+g.ip(g.l*v,g.proj(-g.adv(fr,v)-g.adv(v,fr)));cycle_work_def=max(cycle_work_def,abs(tri.sum().real-g.ip(g.l*v,nv)));cycle_deriv_def=max(cycle_deriv_def,abs(sx.sum().real-dp));l=w[n]-B[n];z=u[n]-w[n];ee=g.proj(g.ft(np.array([np.sum(g.inv(1j*k*u[n])*g.inv(l),axis=0) for k in g.k]))-g.adv(z,B[n]));total=g.proj(der[n,1])+nu*g.l*B[n];raw_source_def=max(raw_source_def,np.sqrt(g.ip(total-raw-ee,total-raw-ee)));energy_integral+=wg[n]*di[n][0];W=recW(n,0,.125);triI+=wg[n]*W*sx.real;absI+=wg[n]*sum(W*abs(sx));_,sr=g.tri(B[n],raw);rawTriI+=wg[n]*W*sr.real;rawAbsI+=wg[n]*sum(W*abs(sr))
  # actual wave gradients, no heat masking in numerator
  grad=[1j*k*B[n] for k in g.k];G=np.array([[g.ip(x,y) for y in grad] for x in grad]);rhs=np.array([g.ip(x,f) for x in grad])
  best=f-sum(v*x for v,x in zip(np.linalg.pinv(G)@rhs,grad));ph.append(best)
  # f# is neutral to LB
 if not masked:max_passive=max(np.sqrt(g.ip(a-b,a-b)) for a,b in zip(wp,w))
 rawGroup=np.array([rawTriI[g.sig==v].sum() for v in g.rates]);rawPositive=np.maximum(rawGroup,0).sum();group=np.array([triI[g.sig==v].sum() for v in g.rates]);selector=np.isin(g.sig,g.rates[group>0]);positive=np.maximum(group,0).sum();chi=positive/absI if absI else 0
 XiR=np.zeros((nn,3,*g.shape));XiD=np.zeros_like(XiR);rho=0.;rhoDir=0.;rhoFull=0.;direct_def=0.;grad_orth=0.;tri_def=0.;source_heat=0.;source_heat_cont=0.;source_full=0.;raw_cost=0.;raw_square=0.;raw_square_rhs=0.;raw_square_max=0.;raw_selected=0.;square_pos=0;square_neg=0;square_min=0.;square_max=0.;squareD=0.;squareAll=0.;sqLeftD=0.;sqRightD=0.;sqLeft=0.;sqRight=0.;V_B=0;V_D=0;rawCosts=0.;tri_energy=0.
 positive_groups=int(np.sum(group>0));mask_frac=[];omega_frac=[]
 for n in range(nn):
  f=fs[n];best=ph[n];b=B[n];W=recW(n,0,.125);_,sx,Psi=g.tri(b,f,weights=W*selector/R)
  rr=g.ip(f,Psi);rho+=wg[n]*rr;raw_selected+=wg[n]*g.ip(rawfs[n],Psi);tri_def=max(tri_def,abs(rr-np.sum(W*selector*sx.real)/R));grad_orth=max(grad_orth,max(abs(g.ip(1j*k*b,Psi)) for k in g.k));
  A=g.ip(g.l*b,g.l*b);high=(g.l>1)*b;V_B+=wg[n]*nu*A/R;V_D+=Dweight[n]*nu*g.ip(g.l*high,g.l*high)/R
  p=g.ip(best,best);rem=best-2*nu*g.l*b;ls=p-g.ip(rem,rem);rs=4*nu*(g.ip(f,g.l*b)-nu*A)
  squareAll=max(squareAll,abs(ls-rs));square_pos+=int(rs>0);square_neg+=int(rs<0);square_min=min(square_min,rs);square_max=max(square_max,rs);sqLeft+=wg[n]*ls;sqRight+=wg[n]*rs;sqLeftD+=Dweight[n]*ls;sqRightD+=Dweight[n]*rs
  gg=[1j*k*b for k in g.k];G=np.array([[g.ip(x,y) for y in gg] for x in gg]);rv=rawfs[n];rhsr=np.array([g.ip(x,rv) for x in gg]);rb=rv-sum(v*x for v,x in zip(np.linalg.pinv(G)@rhsr,gg));rleft=g.ip(rb,rb)-g.ip(rb-2*nu*g.l*b,rb-2*nu*g.l*b);rright=4*nu*(g.ip(rv,g.l*b)-nu*A);raw_square+=wg[n]*rleft;raw_square_rhs+=wg[n]*rright;raw_square_max=max(raw_square_max,abs(rleft-rright));raw_cost+=wg[n]*g.ip(rb,rb);source_full+=wg[n]*p;omega=min(1.,np.max(nu*g.sig*W));source_heat+=wg[n]*omega*p;source_heat_cont+=Dweight[n]*p
  # actual adjoint after output mask Ω, then source mask — exact discrete Fubini
  L=np.array([-Omega[n].astype(float)*np.sum(g.inv(1j*k*b)*g.inv(Psi),axis=0) for k in g.k]);qv=g.ft(L);aw=source_windows(n);omega_frac.append(float(Omega[n].mean()))
  if aw:
   for r in reversed(range(min(aw),n+1)):
    if r in aw:
     mask=srcmask(n,r);XiR[r]+=wg[n]*aw[r]/wg[r]*mask*g.inv(qv);mask_frac.append(float(mask.mean()))
    if r>min(aw):qv=back(qv,r-1)
  # direct adjoint receivers on complement, same drift, same g
  if Dw[n]>0:
   Z,Y,A,P,h,bt,gg=di[n];ell=Y/(R*h);qv=bt.copy();aw=source_windows(n);s_dir=0.;unmasked=0.
   for r in reversed(range(n+1)):
    age=(n-r)*dt;K=qv-np.exp(-nu*age*g.l)*bt;Kp=g.inv(K)
    ru=dt*(.5 if r in (0,n) else 1.) if n else 0.
    unmasked+=ru*g.ip(grav[r],K)
    if r in aw:
     mask=srcmask(n,r);val=float(np.mean(np.sum(gp[r]*mask*Kp,axis=0)));s_dir+=aw[r]*val;XiD[r]+=Dw[n]*ell*aw[r]/wg[r]*mask*Kp
    if r>0:qv=back(qv,r-1)
   old=g.ip(u[0],qv);direct_def=max(direct_def,abs(h-old-unmasked));rhoFull+=Dw[n]*ell*unmasked;rhoDir+=Dw[n]*ell*s_dir
   # random fixed actual u/w test for transpose at one step
   if n>0:
    max_transpose=max(max_transpose,abs(g.ip(forward(u[n-1],n-1),bt)-g.ip(u[n-1],back(bt,n-1))))
 # assemble both duals, no independent maxima, shared same pressure
 pr=0;pd=0;norms=np.zeros(4);norms_full=np.zeros(4);unproj_norms=np.zeros(4);g_l32=[];g_l1=[];full_l3=[];full_linf=[];raw_l3=[];raw_linf=[];row_l3=[];row_linf=[];joint_def=0.;fullcross=0.
 for n in range(nn):
  r=XiR[n];d0=XiD[n];pr+=wg[n]*np.mean(np.sum(gp[n]*r,axis=0));pd+=wg[n]*np.mean(np.sum(gp[n]*d0,axis=0))
  # projected on gradient after assembling masked test, retained spectral domain; pressure work exactly unchanged
  rf=g.ft(r);df=g.ft(d0);rf=rf-g.proj(rf);df=df-g.proj(df);jf=rf+df
  r2=g.ip(rf,rf);d2=g.ip(df,df);cross=g.ip(rf,df);j2=g.ip(jf,jf);norms+=wg[n]*np.array([r2,d2,2*cross,j2]);joint_def=max(joint_def,abs(j2-r2-d2-2*cross))
  Jp=g.inv(jf);row_l3.append(np.mean(np.sum(Jp**2,axis=0)**1.5)**(1/3));row_linf.append(np.sqrt(np.sum(Jp**2,axis=0)).max())
  rf0=fftn(r,axes=(-3,-2,-1),norm='forward');df0=fftn(d0,axes=(-3,-2,-1),norm='forward');rf0-=g.proj(rf0);df0-=g.proj(df0);jf0=rf0+df0;J0=g.inv(jf0);full_l3.append(np.mean(np.sum(J0**2,axis=0)**1.5)**(1/3));full_linf.append(np.sqrt(np.sum(J0**2,axis=0)).max());raw_l3.append(np.mean(np.sum((r+d0)**2,axis=0)**1.5)**(1/3));raw_linf.append(np.sqrt(np.sum((r+d0)**2,axis=0)).max());g_l32.append(np.mean(np.sum(gp[n]**2,axis=0)**.75)**(2/3));g_l1.append(np.mean(np.sqrt(np.sum(gp[n]**2,axis=0))));norms_full+=wg[n]*np.array([g.ip(rf0,rf0),g.ip(df0,df0),2*g.ip(rf0,df0),g.ip(jf0,jf0)]);unproj_norms+=wg[n]*np.array([np.mean(np.sum(r*r,axis=0)),np.mean(np.sum(d0*d0,axis=0)),2*np.mean(np.sum(r*d0,axis=0)),np.mean(np.sum((r+d0)**2,axis=0))]);fullcross=max(fullcross,abs(g.ip(grav[n],jf)-np.mean(np.sum(gp[n]*(r+d0),axis=0))))
 # direct Duhamel kernel is not an interval certificate, selectors are genuine signed sigma group
 return dict(N=N,dt=dt,shift=shift,masked=masked,shape=g.shape,nu=nu,seed=seed,R=R,terminalZ=di[-1][0],minY=min(v[1] for v in di),nodes=nn,triangles=len(g.J),rates=len(g.rates),source_masks=[q,d,V],receiver=[[0,.125],[.125,T]],front_y=[float(Dweight@np.array([v[1] for v in di])/R),float(Dw@np.array([v[1] for v in di])/R)],phase_positive=float(positive/R),raw_Sstar_phase_positive=float(rawPositive/R),raw_Sstar_abs=float(rawAbsI/R),raw_Sstar_chi=float(rawPositive/rawAbsI) if rawAbsI else 0.,raw_Sstar_on_selected=float(raw_selected),raw_Sstar_cost=float(raw_cost),raw_Sstar_square=[float(raw_square),float(raw_square_rhs)],raw_Sstar_square_def=float(raw_square_max),phase_abs=float(absI/R),positive_groups=positive_groups,chi=float(chi),renew_forward=float(rho),renew_adjoint=float(pr),direct_forward=float(rhoDir),direct_adjoint=float(pd),direct_unmasked=float(rhoFull),direct_reconstruction_error=float(direct_def),renew_error=float(abs(rho-pr)),direct_error=float(abs(rhoDir-pd)),shared=float(pr+pd),joint_norm2=norms.tolist(),joint_norm2_full_grid=norms_full.tolist(),joint_norm2_unprojected=unproj_norms.tolist(),joint_square_def=float(joint_def),projection_work_error=float(fullcross),max_proj_joint_L3=max(row_l3),max_full_grid_proj_L3=max(full_l3),max_raw_joint_L3=max(raw_l3),full_grid_proj_L2tLinf=float(np.sqrt(wg@np.square(full_linf))),raw_joint_L2tLinf=float(np.sqrt(wg@np.square(raw_linf))),pressure_L1tL32=float(wg@np.array(g_l32)),pressure_L2tL1=float(np.sqrt(wg@np.square(g_l1))),proj_joint_L2tLinf=float(np.sqrt(wg@np.square(row_linf))),square_pointwise=float(squareAll),square_positive_nodes=square_pos,square_negative_nodes=square_neg,square_min=square_min,square_max=square_max,cycle_work_def=cycle_work_def,cycle_deriv_def=cycle_deriv_def,raw_source_def=raw_source_def,energy_trap_def=float(g.ip(u[-1],u[-1])/2-g.ip(u[0],u[0])/2+2*nu*energy_integral),square_integral=[float(sqLeft),float(sqRight)],square_D=[float(sqLeftD),float(sqRightD)],p_sharp=float(source_full),p_heat_finite=float(source_heat),p_heat_continuum_weight=float(source_heat_cont),V_D=float(V_D),V_B=float(V_B),W_partial=float(chi**2*source_full/(nu**2*(1+V_D)**2)),Wheat_finite_partial=float(chi**2*source_heat/(nu**2*(1+V_D)**2)),Wheat_continuum_weight_partial=float(chi**2*source_heat_cont/(nu**2*(1+V_D)**2)),mask_mean=float(np.mean(mask_frac)),Omega_mean=float(np.mean(omega_frac)),tri_Riesz_def=float(tri_def),rigid_orth=float(grad_orth),transpose_def=float(max_transpose),unmasked_w_reconstruction=float(max_passive),elapsed=time.monotonic()-start)

if __name__=='__main__':
 for N,dt,shift,masked in [(2,.025,0,True),(2,.0125,0,True),(3,.0125,0,True),(3,.00625,0,True),(4,.00625,0,True),(3,.0125,.37,True),(3,.0125,0,False),(3,.00625,0,False)]:
  print(json.dumps(run(N,dt,shift,masked=masked)),flush=True)
