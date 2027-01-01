"""Actual signed phase-current ledger, all 3 velocity components, 3 harmonic
axes, each of 2 transverse axes. Evolved full NS, never reset or fit dynamics.
H=mean cos(Y)*Im(conj(f)*dY f); M=mean cos(Y)^2*|f|^2; beta=H/M only when M>0.
"""
from jojo_disjoint import *
def run(N,dt,T,nu,eps,out):
 n=np.array(N);lens=np.sqrt([3.,2.,6.]);kn=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(x,1/x)) for x in n],indexing='ij'));k=kn*lens[:,None,None,None];q=np.sum(k*k,0);mask=np.all(abs(kn)<=((n-1)//3)[:,None,None,None],axis=0)
 a=ic('pre_oblique',n,eps,1.,k,q,mask,4)
 phase=np.array(np.meshgrid(*[2*np.pi*np.arange(h)/h for h in n],indexing='ij'))
 def rv(x):return np.fft.ifftn(x,axes=(-2,-1),norm='forward')
 def p1(x,d):return np.take(x,1,axis=d+1)
 axes=[tuple(l for l in range(3) if l!=d) for d in range(3)]
 def obs(a):
  R=physics.rhs(a,k,q,mask,nu);u=physics.inv(a);A=physics.inv(1j*a[:,None]*k[None]);adv=np.array([-physics.fft(u[h]*A[:,h])*mask for h in range(3)]);qq=physics.fft(np.einsum('ij...,ji...->...',A,A))*mask;qq[0,0,0]=0
  pressure=-1j*k*qq/np.where(q,q,1);visc=-nu*q*a;res=R-adv.sum(0)-pressure-visc
  H=np.zeros((3,3,2));M=H.copy();rate=np.zeros((2,7,3,3,2));shear=np.zeros((2,3,3,2))
  for d,lst in enumerate(axes):
   fhat=p1(a,d);f=rv(fhat)
   # x-mean shear of each harmonic as a subterm of advection along d, NOT an additional term.
   Umean=np.mean(u[d],axis=d);sh_hat=np.fft.fftn(-1j*lens[d]*Umean*f,axes=(-2,-1),norm='forward')*p1(mask[None],d)
   sources=[p1(x,d) for x in (*adv,pressure,visc,res)]
   # seventh channel is zero, reserved for explicit future mask motion; all six physical terms already accounted.
   sources.append(np.zeros_like(fhat))
   for j,l in enumerate(lst):
    freq=p1(kn[l][None],d);cs=np.cos(p1(phase[l][None],d));fy=rv(1j*freq*fhat)
    H[:,d,j]=np.mean(cs*np.imag(np.conj(f)*fy),axis=(-2,-1))
    M[:,d,j]=np.mean(cs*cs*abs(f)**2,axis=(-2,-1))
    def deriv(h):
     ft=rv(h);fyt=rv(1j*freq*h)
     dh=np.mean(cs*np.imag(np.conj(ft)*fy+np.conj(f)*fyt),axis=(-2,-1));dm=2*np.mean(cs*cs*np.real(np.conj(f)*ft),axis=(-2,-1));return np.array([dh,dm])
    for h,v in enumerate(sources):rate[:,h,:,d,j]=deriv(v)
    shear[:,:,d,j]=deriv(sh_hat)
  s=np.array([H,M]);w=1j*physics.cross(k,a);z=float(np.sum(abs(w)**2)/2);zh=float(np.sum(abs(w[:,q>=16])**2)/2)
  return R,s,rate,shear,z,zh,float(np.sqrt(np.sum(abs(res)**2)))
 R,s,rate,shr,z,zh,res=obs(a);s0=s.copy();cum=np.zeros_like(rate);cumsh=np.zeros_like(shr);rows=[];mx=0.;mr=0.
 for i in range(round(T/dt)+1):
  mx=max(mx,float(np.max(abs(s-s0-cum.sum(1)))));mr=max(mr,res)
  rows.append(dict(t=i*dt,state=s.tolist(),rates=rate.tolist(),cumulative=cum.tolist(),mean_shear=shr.tolist(),cum_mean_shear=cumsh.tolist(),Z=z,Zhigh=zh,retained_residual=res))
  if i==round(T/dt):break
  b=obs(a+dt*R/2);c=obs(a+dt*b[0]/2);d=obs(a+dt*c[0]);cum+=dt*(rate+2*b[2]+2*c[2]+d[2])/6;cumsh+=dt*(shr+2*b[3]+2*c[3]+d[3])/6
  mr=max(mr,b[6],c[6],d[6]);a=physics.project(a+dt*(R+2*b[0]+2*c[0]+d[0])/6,k,q,mask);R,s,rate,shr,z,zh,res=obs(a)
  if i%100==99:print(i*dt,mx,mr,flush=True)
 x=dict(N=N,dt=dt,T=T,nu=nu,eps=eps,axes=axes,columns=['adv_X','adv_Y','adv_Z','pressure','viscosity','projection_residual','zero_reserved'],max_closure=mx,max_residual=mr,rows=rows)
 Path(out).write_text(json.dumps(x,separators=(',',':'),allow_nan=False));print('DONE',mx,mr,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs=3,default=[12,128,12]);p.add_argument('--dt',type=float,default=.02);p.add_argument('--T',type=float,default=5);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--out',required=True);a=p.parse_args();run(a.N,a.dt,a.T,a.nu,a.eps,a.out)
