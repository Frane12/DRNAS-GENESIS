"""Troosni finite spectral controller: bounded-resource adaptive verification, periodic 2π box.
Any finite conjugate-symmetric solenoidal Fourier input; no claim of continuum certification.
"""
import numpy as np, json, sys, time
from scipy import fft
from pathlib import Path
from functools import lru_cache
EPS=1e-30
class Grid:
 def __init__(self,K):
  self.K=tuple(map(int,K)); K=self.K
  self.shape=tuple(2*j+1 for j in K); self.pad=tuple(fft.next_fast_len(4*j+1) for j in K)
  self.idx=np.ix_(*[np.arange(-j,j+1)%n for j,n in zip(K,self.pad)])
  self.k=np.array(np.broadcast_arrays(*[np.arange(-j,j+1).reshape([1]*i+[-1]+[1]*(2-i)) for i,j in enumerate(K)]))
  self.q=np.sum(self.k*self.k,axis=0)
  self.kf=np.array(np.broadcast_arrays(*[np.rint(fft.fftfreq(n)*n).reshape([1]*i+[-1]+[1]*(2-i)) for i,n in enumerate(self.pad)]))
  self.qf=np.sum(self.kf*self.kf,axis=0)
  self.outbits=sum(((np.abs(self.kf[i])>K[i]).astype(np.int8)<<i) for i in range(3))
  self.tailbits=sum(((np.abs(self.k[i])>.8*K[i]).astype(np.int8)<<i) for i in range(3))
 def project(self,h,k,q):
  dot=np.sum(k*h,axis=0);long=np.divide(dot,q,out=np.zeros_like(dot),where=q>0)
  return h-k*long
 def phys(self,a):
  p=np.zeros((3,*self.pad),complex);p[(slice(None),)+self.idx]=a
  return fft.ifftn(p,axes=(1,2,3),norm='forward',workers=1).real
 def rhs(self,a,nu,full=False):
  u=self.phys(a);wh=1j*np.cross(self.k,a,axisa=0,axisb=0,axisc=0);w=self.phys(wh)
  f=fft.fftn(np.cross(u,w,axisa=0,axisb=0,axisc=0),axes=(1,2,3),norm='forward',workers=1)
  f=self.project(f,self.kf,self.qf)
  # outside is exact quadratic RHS of the current trigonometric polynomial (>4K grid)
  R=f[(slice(None),)+self.idx]-nu*self.q*a
  if full:
   f[(slice(None),)+self.idx]=R
   return R,f
  return R
 def mags(self,a):
  g=np.sum(abs(a)**2,axis=0);return [.5*float(g.sum()),.5*float((self.q*g).sum()),.5*float((self.q**2*g).sum())]
 def hnorm(self,a):return float(np.sqrt(np.sum((1+self.q)*np.sum(abs(a)**2,axis=0))))
 def diagnostic(self,a,nu):
  R,f=self.rhs(a,nu,True);E,Z,P=self.mags(a)
  pm=self.q**2*np.sum(abs(a)**2,axis=0);tm=2*P
  r2=(1+self.qf)*np.sum(abs(f)**2,axis=0);rt=float(r2.sum())
  tails=np.array([pm[self.tailbits==j].sum()/max(tm,EPS) for j in range(8)])
  # guard near stationary states: characteristic scale max(||R||_H1, ||u||_H1*||u||_H1*0.05)
  scale=max(np.sqrt(rt),.05*self.hnorm(a)**2,EPS)
  rsectors=np.array([r2[self.outbits==j].sum()/scale**2 for j in range(8)])
  # spatial derivative tensor of full velocity (all k directions; cross terms retained)
  G=np.einsum('ixyz,jxyz,xyz->ij',self.k,self.k,np.sum(abs(a)**2,axis=0),optimize=True)
  fullproj=float(np.sqrt(r2[self.outbits!=0].sum()))
  OUT=np.einsum('ixyz,jxyz,xyz->ij',self.kf,self.kf,np.sum(abs(f)**2,axis=0)*(self.outbits!=0),optimize=True)
  TAIL=np.einsum('ixyz,jxyz,xyz->ij',self.k,self.k,self.q*np.sum(abs(a)**2,axis=0)*(self.tailbits!=0),optimize=True)
  return dict(E=E,Z=Z,P=P,tail=float(tails[1:].sum()),out=float(np.sqrt(rsectors[1:].sum())),tail_sectors=tails.tolist(),out_sectors_squared=rsectors.tolist(),full_projection_h1=fullproj,spatial_tensor=G.tolist(),out_tensor=OUT.tolist(),tail_tensor=TAIL.tolist(),rhs_H1=float(np.sqrt(rt)),stage_power_error=float(abs(np.vdot(a,R).real+2*nu*Z)))
@lru_cache(maxsize=5)
def grid(K):return Grid(K)
def embed(a,K,nK):
 b=np.zeros((3,*[2*x+1 for x in nK]),complex)
 b[(slice(None),)+tuple(slice(n-o,n+o+1) for o,n in zip(K,nK))]=a
 return b
def rk4(g,a,h,nu):
 k1=g.rhs(a,nu);v2=a+h/2*k1;k2=g.rhs(v2,nu);v3=a+h/2*k2;k3=g.rhs(v3,nu);v4=a+h*k3;k4=g.rhs(v4,nu)
 b=a+h/6*(k1+2*k2+2*k3+k4)
 p=[np.vdot(v,k).real for v,k in zip((a,v2,v3,v4),(k1,k2,k3,k4))]
 E0=g.mags(a)[0];E1=g.mags(b)[0]
 stages=[abs(pj+2*nu*g.mags(v)[1]) for pj,v in zip(p,(a,v2,v3,v4))]
 work=h*(p[0]+2*p[1]+2*p[2]+p[3])/6
 return b,float(E1-E0-work),float(max(stages))
def axes(diag,tol_tail,tol_out):
 score=np.zeros(3);why=[]
 for key,tol,threshold in [('tail_sectors',tol_tail,tol_tail),('out_sectors_squared',tol_out,tol_out**2)]:
  arr=np.array(diag[key]);v=float(arr[1:].sum())
  if v>threshold:
   why.append(key)
   for j in range(1,8):
    for i in range(3):
     if j&(1<<i):score[i]+=arr[j]/max(v,EPS)
 if not why:return [],why
 return [i for i in range(3) if score[i]>=.20*max(score)],why

def slab(g,a,b,h,nu):
 """Hermite reconstruction. 7-point Gauss integrates degree-12 squared residual exactly (roundoff aside)."""
 f0=g.rhs(a,nu);f1=g.rhs(b,nu)
 coeff=[a,h*f0,3*(b-a)-h*(2*f0+f1),2*(a-b)+h*(f0+f1)]
 ctrl=[a,a+h*f0/3,b-h*f1/3,b]
 Amax=max(float(np.sum(np.sqrt(np.sum(abs(p)**2,axis=0)))) for p in ctrl)
 x,w=np.polynomial.legendre.leggauss(7);total=np.zeros(3);sectors=np.zeros(8);meanmax=0.
 q=g.qf; nz=q>0; inv=np.divide(1.,q,out=np.zeros_like(q,dtype=float),where=nz)
 for xi,wi in zip((x+1)/2,w/2):
  u=coeff[0]+xi*(coeff[1]+xi*(coeff[2]+xi*coeff[3]))
  ut=(coeff[1]+xi*(2*coeff[2]+3*xi*coeff[3]))/h
  _,f=g.rhs(u,nu,True);f=-f;f[(slice(None),)+g.idx]+=ut
  v=np.sum(abs(f)**2,axis=0);total+=wi*np.array([v.sum(),((1+q)*v).sum(),(inv*v).sum()])
  sectors+=wi*np.array([((1+q)*v)[g.outbits==j].sum() for j in range(8)])
  meanmax=max(meanmax,float(np.sqrt(v[0,0,0])))
 total*=h;sectors*=h
 # two different Cauchy bounds for integral X^-1 residual, both valid in exact arithmetic
 rbound=min(np.sqrt(h*total[0]*float(inv.sum())),np.sqrt(h*total[2]*np.count_nonzero(nz)))
 return dict(L2_sq=float(total[0]),H1_sq=float(total[1]),Xminus1_upper=float(rbound),Amax=Amax,mean_residual_max=meanmax,H1_residual_sectors_sq=sectors.tolist())

def run(a,K,T,nu,cap=14,dt=.04,tt=.000001,et=2e-8,st=.035,rt=.045,adapt=True,initial_x_bound=0.):
 K=tuple(K);g=grid(K);orig=a; a=g.project(a,g.k,g.q);q=g.q
 initproj=float(np.sum(np.divide(np.sqrt(np.sum(abs(a-orig)**2,axis=0)),np.sqrt(q),out=np.zeros_like(q,dtype=float),where=q>0)))
 initial_x_bound+=initproj
 t=0.;h=dt;rows=[];rejects=[];lift_error=0.;e0,z0,_=g.mags(a);accepted=0
 status='PASS';reason='finite horizon'; log_xbound=float(np.log(initial_x_bound)) if initial_x_bound>0 else -np.inf; certificate_possible=initial_x_bound<nu/2
 while t<T-1e-12:
  if accepted+len(rejects)>500:status='REFINE_LIMIT';reason='step budget';break
  di=g.diagnostic(a,nu)
  ax,why=axes(di,st,rt) if adapt else ([],[])
  if ax:
   nK=list(K)
   for i in ax:nK[i]=min(cap,max(K[i]+2,int(np.ceil(K[i]*1.35))))
   if nK==list(K):status='REFINE_LIMIT';reason='spatial cutoff cap';break
   rejects.append(dict(t=t,kind='space',old=list(K),new=nK,axes=ax,reason=why,tail=di['tail'],out=di['out']))
   a=embed(a,K,nK);K=tuple(nK);g=grid(K);lift_error=max(lift_error,abs(g.mags(a)[0]-di['E']));continue
  h=min(h,T-t)
  if h<1e-7:status='REFINE_LIMIT';reason='time floor';break
  if adapt:
   q,_,_=rk4(g,a,h,nu);b,r1,s1=rk4(g,a,h/2,nu);b,r2,s2=rk4(g,b,h/2,nu)
   err=g.hnorm(b-q)/(15*max(g.hnorm(b),EPS))
   er=abs(r1+r2)/max(di['E'],EPS)
   en=g.mags(b)[0]
   if not np.isfinite(err+er+en) or err>tt or er>et or en>di['E']+et*max(di['E'],EPS):
    rejects.append(dict(t=t,kind='time',h=h,embedded_error=err,energy_defect=er,energy_jump=en-di['E']))
    h*=.5;continue
   de=g.diagnostic(b,nu)
   ax,why=axes(de,st,rt)
   if ax:
    nK=list(K)
    for i in ax:nK[i]=min(cap,max(K[i]+2,int(np.ceil(K[i]*1.35))))
    if nK==list(K):status='REFINE_LIMIT';reason='spatial endpoint cap';break
    rejects.append(dict(t=t,kind='endpoint_space',old=list(K),new=nK,axes=ax,reason=why,tail=de['tail'],out=de['out']))
    a=embed(a,K,nK);K=tuple(nK);g=grid(K);lift_error=max(lift_error,abs(g.mags(a)[0]-di['E']));continue
  else:
   b,r1,s1=rk4(g,a,h,nu);r2=s2=0.;err=0.;er=abs(r1)/max(di['E'],EPS);de=g.diagnostic(b,nu)
  sl=slab(g,a,b,h,nu) if adapt else None
  if sl is not None:
   sq=np.asarray(sl['H1_residual_sectors_sq'])
   denom=max(di['rhs_H1'],de['rhs_H1'],.05*g.hnorm(a)**2,EPS)
   slab_out=float(np.sqrt(sq[1:].sum()/h)/denom);slab_time=float(np.sqrt(h*sq[0])/max(g.hnorm(a),g.hnorm(b),EPS))
   sl['spatial_relative']=slab_out;sl['projected_time_defect']=slab_time
   if slab_out>rt:
    pseudo=dict(tail_sectors=[0.]*8,out_sectors_squared=(sq/(h*denom**2)).tolist())
    ax,_=axes(pseudo,st,rt);nK=list(K)
    for i in ax:nK[i]=min(cap,max(K[i]+2,int(np.ceil(K[i]*1.35))))
    if nK==list(K):status='REFINE_LIMIT';reason='space-time slab projection cap';break
    rejects.append(dict(t=t,kind='slab_space',old=list(K),new=nK,axes=ax,reason=['full_H1_residual'],slab_out=slab_out))
    a=embed(a,K,nK);K=tuple(nK);g=grid(K);lift_error=max(lift_error,abs(g.mags(a)[0]-di['E']));continue
   if slab_time>30*tt:
    rejects.append(dict(t=t,kind='slab_time',h=h,projected_H1_defect=slab_time))
    h*=.5;continue
   # Exact-interval arithmetic would be needed to certify the numerical values.
   Rb=sl['Xminus1_upper']; log_xbound=float(4*h*sl['Amax']**2/nu+np.logaddexp(log_xbound, np.log(max(Rb,EPS))))
   certificate_possible=certificate_possible and log_xbound<np.log(nu/2) and sl['mean_residual_max']<1e-12
   sl['log_Xminus1_error_bound']=log_xbound
  t+=h;a=b;accepted+=1
  rows.append(dict(slab=sl,t=t,K=list(K),dof=3*int(np.prod(g.shape)),independent_real_dof_fixed_mean=2*(int(np.prod(g.shape))-1),h=h,embedded_error=err,energy_defect=er,stage_power_error=max(s1,s2),**{k:v for k,v in de.items() if k!='stage_power_error'}))
  if adapt and err<tt/40 and er<et/40:h=min(dt,h*1.35)
 return dict(status=status,reason=reason,T=t,K=list(K),accepted=accepted,rejects=rejects,rows=rows,E0=e0,Z0=z0,final_E=g.mags(a)[0],final_Z=g.mags(a)[1],lift_error=lift_error,wiener_candidate=bool(certificate_possible and status=="PASS") if adapt else None,initial_x_error_bound=initial_x_bound,initial_projection_error=initproj),a
def modes(K,items):
 g=grid(tuple(K));a=np.zeros((3,*g.shape),complex)
 for k,v in items:
  idx=tuple(np.array(k)+K);a[(slice(None),)+idx]=v
  a[(slice(None),)+tuple(-np.array(k)+K)]=np.conj(v)
 return g.project(a,g.k,g.q)
def normalize(a,K,E):
 g=grid(tuple(K));return a*np.sqrt(E/g.mags(a)[0])
def initial(name):
 if name=='ABC':
  K=(2,2,2);a=modes(K,[((1,0,0),[0,-.5j,.5]),((0,1,0),[.5,0,-.5j]),((0,0,1),[-.5j,.5,0])]);return a,K,.2,.08,.08
 if name=='shear':
  K=(3,3,2);a=modes(K,[((0,1,0),[-.5j,0,0]),((1,1,0),[0,0,.5]),((2,-1,0),[0,0,.2])]);return normalize(a,K,2.),K,.25,.005,.08
 if name=='oblique':
  K=(5,4,3);a=modes(K,[((3,1,1),[.7,.1j,.5]),((1,-3,1),[.6j,.7,.2]),((2,2,2),[.4,.4j,.7]),((3,-2,1),[.1,.2j,.7])]);return normalize(a,K,1.),K,.15,.003,.06
 if name=='small':
  K=(3,3,3);rng=np.random.default_rng(42);ks=[tuple(x) for x in rng.integers(-2,3,(18,3)) if np.any(x)];a=modes(K,[(k,rng.normal(size=3)+1j*rng.normal(size=3)) for k in ks]);return normalize(a,K,1e-5),K,.18,.2,.08
 if name=='random':
  K=(3,3,3);rng=np.random.default_rng(42);ks=[tuple(x) for x in rng.integers(-2,3,(18,3)) if np.any(x)];a=modes(K,[(k,rng.normal(size=3)+1j*rng.normal(size=3)) for k in ks]);return normalize(a,K,1.),K,.18,.005,.08
 if name=='K5':
  z=np.load(Path(__file__).with_name('opt09.npz'));K=(7,7,7);a=modes(K,[(tuple(k),v) for k,v in zip(z['modes'].T,z['a'].T) if np.max(abs(k))<=5 and np.any(v)]);return a,K,.20,.0001,.04
 if name=='impulse':
  # Finite Fourier input approximation of a smooth oblique Gaussian Leray jump.
  K=(9,9,9);g=grid(K);sigma=.48;d=np.array([.228,.622,.749]);x=np.array([.68,5.602,.266]);d/=np.linalg.norm(d)
  a=d[:,None,None,None]*np.exp(-.5*sigma**2*g.q)[None]*np.exp(-1j*np.einsum('i,ixyz->xyz',x,g.k))[None]
  a[:,K[0],K[1],K[2]]=0 # zero mean jump control, explicitly remove uniform mode
  a=g.project(a,g.k,g.q);return normalize(a,K,1.5),K,.05,.002,.025
 raise ValueError(name)
def main(name,cap=14):
 a,K,T,nu,dt=initial(name);start=time.time();res,b=run(a,K,T,nu,dt=dt,cap=cap)
 print(name,res['status'],res['T'],res['K'],'step',res['accepted'],'reject',len(res['rejects']),'seconds',round(time.time()-start,2),flush=True)
 # reference independently runs from SAME initial Fourier data, finer fixed grid and dt.
 if res['status']=='PASS' and cap<=14:
  R=tuple(int(x)+2 for x in res['K']);a0=embed(a,K,R)
  ref,c=run(a0,R,T,nu,dt=min(.01,dt/4),adapt=False)
  bb=embed(b,res['K'],R);g=grid(R);res['reference']=dict(K=list(R),T=ref['T'],Z=ref['final_Z'],E=ref['final_E'],relative_H1=g.hnorm(bb-c)/max(g.hnorm(c),EPS),relative_L2=float(np.linalg.norm(bb-c)/max(np.linalg.norm(c),EPS)),reference_steps=ref['accepted'])
  if name=='ABC':res['exact_rel_H1']=g.hnorm(bb-embed(a*np.exp(-nu*T),K,R))/g.hnorm(embed(a*np.exp(-nu*T),K,R))
 res['name']=name;res['nu']=nu;res['initial_K']=list(K);q=grid(tuple(K)).q;res['initial_Xminus1']=float(np.sum(np.divide(np.sqrt(np.sum(abs(a)**2,axis=0)),np.sqrt(q),out=np.zeros_like(q,dtype=float),where=q>0)));res['initial_support_scope']='all supplied finite Fourier coefficients (Gaussian is a finite projected input)'
 res['cap']=cap; json.dump(res,open(name+('' if cap==14 else f'_cap{cap}')+'.json','w'),indent=2); print('FINISHED',name,res.get('reference'),flush=True)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 14)
