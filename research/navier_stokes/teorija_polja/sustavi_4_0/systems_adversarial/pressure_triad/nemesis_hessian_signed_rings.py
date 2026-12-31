# Same-history unmasked fully signed Hessian dual/ring audit.
# Periodic mean-normalized Galerkin controls only; incomplete first record; REFINE.
# Relative scale uses observed Z(T)/nu**2 solely as a finite diagnostic, not terminal R_n.
# Both direct age bounds retained; full signed renewal has no high cut or positive sigma selector.
import numpy as np
from itertools import product
from scipy.fft import fftn,ifftn
import hashlib,json,time
class Grid:
 def __init__(self,N,shift=0):
  self.N=N;self.M=4*N+1;self.shape=(self.M,)*3;self.x=np.meshgrid(*[2*np.pi*np.arange(self.M)/self.M+shift]*3,indexing='ij')
  k=np.fft.fftfreq(self.M,1/self.M);self.k=np.array(np.meshgrid(k,k,k,indexing='ij'));self.l=np.sum(self.k**2,axis=0);self.inv_l=np.divide(1,self.l,out=np.zeros_like(self.l),where=self.l>0);self.mask=np.max(np.abs(self.k),axis=0)<=N;self.idx=np.nonzero(self.mask)
  K=self.k[:,self.mask].T.astype(int);self.K=K;self.mode={tuple(k):i for i,k in enumerate(K)}
  self.Kidx=np.flatnonzero((K*K).sum(1)>0);K=K[self.Kidx];self.kh=K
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
def run_ring(N,dt,shift,nu=.01,T=.25,seed='3d',q=.025,d=.15):
 start=time.monotonic();G,xx,der,di=evolve(N,dt,T,nu,seed,shift)
 u=xx[:,0];w=xx[:,1];B=np.array([G.proj(v) for v in w]);grav=np.array([d[-1] for d in di]);nn=len(u);tt=dt*np.arange(nn);R0=di[0][0];R=di[-1][0]
 wg=np.ones(nn)*dt;wg[[0,-1]]*=.5
 um=(u[:-1]+u[1:])/2+(dt/8)*(der[:-1,0]-der[1:,0])
 forward=lambda v,i:G.step(v,u[i],um[i],u[i+1],dt,nu)
 back=lambda v,i:G.adjstep(v,u[i],um[i],u[i+1],dt,nu)
 def weights(a,b):
  if b<=a:return {}
  return {r:dt*(.5 if r in (a,b) else 1.) for r in range(a,b+1)}
 def weightfun(low,high):
  x=np.zeros(nn);a,b=round(low/dt),round(high/dt);x[a:b+1]=dt;x[[a,b]]*=.5;return x
 Dweight=weightfun(0,.125);Dw=weightfun(.125,T)
 XiR=np.zeros_like(u);XiD=XiR.copy();XiDcomp=XiR.copy();rho=0.;rhoRaw=0.;rhoD=0.;rhoDfull=0.;adjerr=0.;cycle_err=0.;cycle_deriv_err=0.;werr=0.;wrec=np.zeros_like(u[0])
 # independent direct full signed DP(HB)[Hf], no selector and no high cutoff
 for n in range(nn):
  if n:
   wrec=forward(wrec+dt*grav[n-1]/2,n-1)+dt*grav[n]/2
  werr=max(werr,np.sqrt(G.ip(wrec-w[n],wrec-w[n])))
  a=max(tt[n],0.);b=.125;lam=nu*G.sig
  W=np.exp(-lam*(a-tt[n]))*(-np.expm1(-lam*max(0,b-a)))/lam
  # reconstructed forward pressure-source and actual pressure RK4 w separately
  f=-G.proj(G.adv(wrec,B[n]));fraw=-G.proj(G.adv(w[n],B[n]))
  tri,sx,Psi=G.tri(B[n],f,weights=W/R0);rr=G.ip(f,Psi);rho+=wg[n]*rr;rhoRaw+=wg[n]*G.ip(fraw,Psi)
  nv=G.proj(-G.adv(B[n],B[n]));DP=G.ip(G.l*f,nv)+G.ip(G.l*B[n],-G.proj(G.adv(f,B[n])+G.adv(B[n],f)))
  cycle_err=max(cycle_err,abs(tri.sum().real-G.ip(G.l*B[n],nv)));cycle_deriv_err=max(cycle_deriv_err,abs(sx.sum().real-DP));adjerr=max(adjerr,abs(rr-np.sum(W*sx.real)/R0))
  L=np.array([-np.sum(G.inv(1j*k*B[n])*G.inv(Psi),axis=0) for k in G.k]);z=G.ft(L)
  aw=weights(0,n)
  if aw:
   for r in reversed(range(n+1)):
    XiR[r]+=wg[n]*aw[r]/wg[r]*z
    if r>0:z=back(z,r-1)
  if Dw[n]>0:
   Z,Y,A,P,h,bt,gg=di[n];ell=Y/(R0*h);z=bt.copy()
   aw=weights(max(0,n-round(d/dt)),n-round(q/dt))
   for r in reversed(range(n+1)):
    hh=np.exp(-nu*(n-r)*dt*G.l)*bt
    if r in aw:
     fac=Dw[n]*ell*aw[r];XiD[r]+=fac/wg[r]*z;XiDcomp[r]+=fac/wg[r]*(z-hh)
     rhoD+=fac*G.ip(grav[r],z);rhoDfull+=fac*G.ip(grav[r],z-hh)
    if r>0:z=back(z,r-1)
 # Fourier Hessian from same pressure g; W=M(Xi); compare heat-comp and uncorrected; signed rings.
 kk=G.k[:,None]*G.k[None,:];inv=G.inv_l
 def Hess(X):return -1j*kk*np.sum(G.k*X,axis=0)*inv**2
 def chi(x):
  z=np.clip(x-1,0,1);out=np.ones_like(z);out[z>=1]=0;mid=(z>0)&(z<1);zz=z[mid];a=np.exp(-1/zz);b=np.exp(-1/(1-zz));out[mid]=b/(a+b);return out
 scale=R/nu**2
 # choose explicit fixed dyadic m range wide enough for all nonzero modes
 ms=list(range(-27,1));ks=[2.**m*scale for m in range(-27,2)]
 filters=np.array([chi(np.sqrt(G.l)/b)-chi(np.sqrt(G.l)/a) for a,b in zip(ks,ks[1:])])
 absms=list(range(-3,4));absks=[2.**m for m in range(-3,5)]
 af=np.array([chi(np.sqrt(G.l)/b)-chi(np.sqrt(G.l)/a) for a,b in zip(absks,absks[1:])])
 tails=[0,.125,.1875];tws=[weightfun(t,T) for t in tails]
 sums=np.zeros((len(tails),3,3));rings=np.zeros((len(tails),3,len(ms)));arings=np.zeros((len(tails),3,len(absms)));phase_work=np.zeros(nn);maxD=0.;maxheat=0.;maxclosure=0.;maxP=0.;maxSpatial=0.;Pdot=np.zeros(nn);Wnorms=[];Hnorms=[]
 for n in range(nn):
  p=1j*np.sum(G.k*grav[n],axis=0)*inv;H=-kk*p
  Hnorms.append(float(np.sqrt(np.sum(np.abs(H)**2))))
  maxP=max(maxP,np.sqrt(G.ip(-1j*G.k*p-grav[n],-1j*G.k*p-grav[n])))
  components=[XiR[n],XiD[n],XiR[n]+XiD[n]]
  maxheat=max(maxheat,np.max(np.abs(Hess(XiD[n])-Hess(XiDcomp[n]))))
  wj=Hess(components[-1]);Wnorms.append(float(np.sqrt(np.sum(np.abs(wj)**2))))
  for z,X in enumerate(components):
   hess=Hess(X);mode=np.sum((np.conj(H)*hess).real,axis=(0,1));work=G.ip(H,hess);direct=G.ip(grav[n],X)
   maxD=max(maxD,abs(work-direct));maxSpatial=max(maxSpatial,abs(work-float(np.mean(np.sum(G.inv(H)*G.inv(hess),axis=(0,1))))))
   rv=np.sum(filters*mode,axis=(1,2,3));av=np.sum(af*mode,axis=(1,2,3))
   maxclosure=max(maxclosure,abs(rv.sum()-work),abs(av.sum()-work))
   for m,wt in enumerate(tws):
    rings[m,z]+=wt[n]*rv;arings[m,z]+=wt[n]*av;sums[m,z]+=wt[n]*np.array([work,direct,rv.sum()])
 def compact(A,ls):return [{str(i):float(x) for i,x in zip(ls,y) if abs(x)>1e-20} for y in A]
 return dict(N=N,dt=dt,shift=shift,nu=nu,R0=R0,R_end=R,scale=scale,kmax=np.sqrt(G.l[G.mask]).max(),nodes=nn,triangles=len(G.J),sigma_levels=len(G.rates),source_age_direct=[q,d],D=[[0,.125]],Dprime=[[.125,T]],tail_starts=tails,work=sums.tolist(),rings=[compact(z,ms) for z in rings],absolute_rings=[compact(z,absms) for z in arings],source_work_forward=[rho,rhoD],source_work_raw_replay=rhoRaw,direct_comp_work=rhoDfull,forward_vs_adjoint=[abs(rho-sums[0,0,1]),abs(rhoD-sums[0,1,1])],w_reconstruction=werr,triad_work_def=cycle_err,triad_deriv_def=cycle_deriv_err,triad_Riesz_def=adjerr,Hessian_D_def=maxD,heat_null_def=maxheat,pressure_reconstruction=maxP,ring_closure=maxclosure,spatial_parseval=maxSpatial,Hnorm_max=max(Hnorms),Wnorm_max=max(Wnorms),elapsed=time.monotonic()-start)


def appendix_audit():
 import numpy as np
 rng=np.random.default_rng(20270101)
 maxerrs=np.zeros(6);works=[]
 for n in (15,23):
  k=np.array(np.meshgrid(*([np.fft.fftfreq(n,1/n)]*3),indexing='ij'));l=np.sum(k*k,axis=0);inv=np.divide(1,l,out=np.zeros_like(l),where=l>0);kk=k[:,None]*k[None,:]
  fft=lambda x:np.fft.fftn(x,axes=(-3,-2,-1),norm='forward')
  pp=lambda x:np.fft.ifftn(x,axes=(-3,-2,-1),norm='forward').real
  dot=lambda a,b:np.vdot(a,b).real
  proj=lambda x:x-k*inv*np.sum(k*x,axis=0)
  M=lambda X:-1j*kk*np.sum(k*X,axis=0)*inv**2
  for j in range(7):
   u=pp(proj(fft(rng.normal(size=(3,n,n,n)))*(l<=16)))
   p=-np.sum(kk*fft(u[:,None]*u[None,:]),axis=(0,1))*inv
   H=-kk*p;g=-1j*k*p
   T=fft(rng.normal(size=(3,3,n,n,n)))*(l<=25)
   X=np.sum(1j*k[None]*T,axis=1)
   XT=np.sum(1j*k[:,None]*T,axis=0)
   V=np.exp(-.05*l)*proj(fft(rng.normal(size=(3,n,n,n))))
   W=kk*np.sum(kk*T,axis=(0,1))*inv**2
   err1=np.max(np.abs(W-M(X+V)));err2=np.max(np.abs(W-M(XT+V)))
   err3=np.max(np.abs(np.sum(k*V,axis=0)))
   z=dot(H,T);works.append(z)
   err4=max(abs(z-dot(H,W)),abs(z-dot(g,X+V)),abs(z-dot(g,XT+V)))
   # disjoint smooth radial arbitrary multiplier, no frequency reassignment
   f=np.exp(-.08*l)-np.exp(-.2*l);vals=[dot(H,f*T),dot(H,f*W),dot(g,f*(X+V)),dot(g,f*(XT+V))]
   err5=max(vals)-min(vals);err6=abs(dot(H,W)-np.mean(np.sum(pp(H)*pp(W),axis=(0,1))))
   maxerrs=np.maximum(maxerrs,[err1,err2,err3,err4,err5,err6])
 return dict(kind='independent_appendix_D',seed=20270101,grids=[15,23],repeats_each=7,max_errors=dict(zip(['symbol_row','symbol_column','solenoidal','signed_work','filtered_work','parseval'],maxerrs.tolist())),signed_min=min(works),signed_max=max(works))


def appendix_attachment():
 import numpy as np
 rng = np.random.default_rng(20261231)
 def check(n):
     k = np.array(np.meshgrid(*([np.fft.fftfreq(n,1/n)]*3), indexing="ij"))
     k2 = (k*k).sum(0)
     d = np.maximum(1,k2)
     kk = k[:,None]*k[None,:]
     axes = (-3,-2,-1)
     def ft(x): return np.fft.fftn(x,axes=axes)
     def iv(x): return np.fft.ifftn(x,axes=axes).real
     def rand(*shape):
         return ft(rng.normal(size=(*shape,n,n,n)))*(k2<=9)
     def sol(v): return v-k*(k*v).sum(0)/d
     u = iv(sol(rand(3)))
     p = -(kk*ft(u[:,None]*u[None,:])).sum((0,1))/d
     H = iv(-kk*p)
     g = iv(-1j*k*p)
     T = rand(3,3)
     W = kk*(kk*T).sum((0,1))/d**2
     X = (1j*k[None,:]*T).sum(1)+np.exp(-.09*k2)*sol(rand(3))
     W2 = -1j*kk*(k*X).sum(0)/d**2
     err = np.max(np.abs(iv(W-W2)))
     vals = []
     for m in (1., ((k2>=2)&(k2<=6)).astype(float)):
         vals.append([np.sum(H*iv(m*T))/n**3, np.sum(H*iv(m*W))/n**3,
                      np.sum(g*iv(m*X))/n**3])
     return max(err,np.max(np.ptp(vals,axis=1))), vals[0][0]
 out = [check(n) for n in (19,25) for repeat in range(5)]
 
 assert max(x[0] for x in out) < 1.e-11
 return dict(kind='attachment_appendix_D_reproduction', seed=20261231, grids=[19,25], repeats_each=5, max_error=max(x[0] for x in out), signed_min=min(x[1] for x in out), signed_max=max(x[1] for x in out))

if __name__=='__main__':
 print(json.dumps(appendix_attachment()),flush=True)
 print(json.dumps(appendix_audit()),flush=True)
 for args in [(3,.0125,0),(3,.00625,0),(4,.00625,0),(3,.0125,.37)]:
  print(json.dumps(run_ring(*args)),flush=True)
