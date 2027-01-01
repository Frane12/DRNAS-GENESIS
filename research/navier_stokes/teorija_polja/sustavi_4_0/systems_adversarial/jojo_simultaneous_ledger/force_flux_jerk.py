"""Instantaneous all-axis force flux and material jerk audit on native 3DNS.
Exact dealiased quadratic pressure and time pressure; all local zone terms.
"""
from jojo_disjoint import *
from scipy.fft import fftn,ifftn
def audit(a,R,k,q,mask,n,L,lens,nu,t):
 m=4*L+3;freq=[np.rint(np.fft.fftfreq(h,1/h)) for h in m];Kn=np.array(np.meshgrid(*freq,indexing='ij'));K=Kn*lens[:,None,None,None];Q=np.sum(K*K,0);idx=np.ix_(*[np.rint(np.fft.fftfreq(x,1/x)).astype(int)%y for x,y in zip(n,m)]);axes=(-3,-2,-1)
 def pad(a):
  x=np.zeros(a.shape[:-3]+tuple(m),complex);x[(...,)+idx]=a;return x
 def inv(x):return ifftn(x,axes=axes,norm='forward').real
 def fft(x):return fftn(x,axes=axes,norm='forward')
 def grad(x):return inv(1j*x[:,None]*K[None])
 def mv(A,u):return np.einsum('ij...,j...->i...',A,u)
 def dot(u,v):return np.sum(u*v,0)
 U=pad(a);Ut=pad(R);u=inv(U);ut=inv(Ut);A=grad(U);At=grad(Ut)
 ph=fft(np.einsum('ij...,ji...->...',A,A))/np.where(Q,Q,1);ph[0,0,0]=0;p=inv(ph);qphys=np.einsum('ij...,ji...->...',A,A);S=(A+A.swapaxes(0,1))/2
 pht=2*fft(np.einsum('ij...,ji...->...',A,At))/np.where(Q,Q,1);pht[0,0,0]=0;pt=inv(pht)
 Fp=-1j*K*ph;Fv=-nu*Q*U;fp=inv(Fp);fv=inv(Fv);gfp=grad(Fp);gfv=grad(Fv)
 adv=mv(A,u);acc=ut+adv;r=acc-fp-fv
 # Native tangent RHS independently from exact quadratic derivative.
 advt=mv(At,u)+mv(A,ut);Rt=physics.project(-fft(advt)[(...,)+idx],k,q,mask)-nu*q*R
 act=inv(pad(Rt))+advt;fpt=inv(-1j*K*pht);fvt=inv(-nu*Q*Ut);rt=act-fpt-fvt
 # Derivatives of full products on the padded grid. Each product has support ≤2L.
 aJ=act+mv(grad(fft(acc)),u);jp=fpt+mv(gfp,u);jv=fvt+mv(gfv,u);jr=rt+mv(grad(fft(r)),u)
 phase=np.array(np.meshgrid(*[2*np.pi*np.arange(h)/h for h in m],indexing='ij'))
 zones=[]
 for sig in [(0,0,0)]+[(a,b,c) for a in [-1,1] for b in [-1,1] for c in [-1,1]]:
  if sig==(0,0,0):W=np.ones(tuple(m));gW=np.zeros_like(u);lapW=np.zeros_like(W)
  else:
   fs=[(1+s*np.cos(phase[l]))/2 for l,s in enumerate(sig)];W=np.prod(fs,0)
   gW=np.array([-sig[l]*lens[l]*np.sin(phase[l])/2*fs[(l+1)%3]*fs[(l+2)%3] for l in range(3)])
   lapW=sum(-sig[l]*lens[l]**2*np.cos(phase[l])/2*fs[(l+1)%3]*fs[(l+2)%3] for l in range(3))
  avg=lambda a:np.mean(a,axis=(-3,-2,-1))
  cross=avg(W*dot(fp,fv));cross_flux=avg(p*dot(fv,gW));Cactual=avg(W*(fp[:,None]*fv[None,:]+fv[:,None]*fp[None,:]));Cbulk=-2*nu*avg(W*qphys*S);Cboundary=4*nu*avg(S*dot(gW,-fp))+2*nu*avg(p*S*lapW)+avg(p*(gW[:,None]*fv[None,:]+fv[:,None]*gW[None,:]));Cpred=Cbulk+Cboundary;Fpressure=avg(W*fp);Fpressureflux=avg(p*gW);Fvisc=avg(W*fv);Fviscflux=-nu*avg(mv(A,gW))
  pw=avg(W*u*fp);pflux=avg(p*u*gW);pinternal=avg(W*p*np.array([A[l,l] for l in range(3)]))
  vw=avg(W*u*fv);vflux=nu*avg(lapW*u*u/2);vdiss=-nu*avg(W*np.sum(A*A,axis=1))
  B=avg(W*(.5*dot(u,u)+p));Bt=avg(W*(dot(u,ut)+pt));Bflux=avg((.5*dot(u,u)+p)*dot(u,gW));Bvis=avg(W*dot(u,fv));Bpr=avg(W*pt);Br=avg(W*dot(u,r))
  # Weighted Eulerian B budget: D_t B = p_t+u·Fv+u·r.
  force=np.array([fp,fv,r]);jerk=np.array([jp,jv,jr])
  gram=lambda x:np.array([avg(x[i,:,None]*x[j,None,:]*W) for i in range(3) for j in range(3)]).reshape(3,3,3,3)
  zones.append(dict(Cactual=Cactual.tolist(),Cbulk=Cbulk.tolist(),Cboundary=Cboundary.tolist(),Cerror=float(np.max(abs(Cactual-Cpred))),pressure_force_flux_error=float(np.max(abs(Fpressure-Fpressureflux))),visc_force_flux_error=float(np.max(abs(Fvisc-Fviscflux))),signs=sig,force_gram=gram(force).tolist(),jerk_gram=gram(jerk).tolist(),pressure_work=pw.tolist(),pressure_flux=pflux.tolist(),pressure_internal=pinternal.tolist(),visc_work=vw.tolist(),visc_flux=vflux.tolist(),visc_diss=vdiss.tolist(),cross=float(cross),cross_flux=float(cross_flux),bernoulli=[float(v) for v in [B,Bt,Bflux,Bpr,Bvis,Br]],force_error=float(np.max(abs(acc-fp-fv-r))),jerk_error=float(np.max(abs(aJ-jp-jv-jr))),cross_error=float(abs(cross-cross_flux)),pressure_error=float(np.max(abs(pw-pflux-pinternal))),visc_error=float(np.max(abs(vw-vflux-vdiss))),B_error=float(abs(Bt-Bflux-Bpr-Bvis-Br))))
 w=1j*physics.cross(k,a);edge=mask&np.any(abs(k/lens[:,None,None,None])>=.8*L[:,None,None,None],axis=0);z=float(np.sum(abs(w)**2)/2)
 out=dict(t=t,Z=z,Zhigh=float(np.sum(abs(w[:,q>=16])**2)/2),tail=float(np.sum(abs(w[:,edge])**2)/(2*z)),zones=zones,rms_res=float(np.sqrt(np.mean(dot(r,r)))),rms_jerk_res=float(np.sqrt(np.mean(dot(jr,jr)))))
 print('audit',t,'tail',out['tail'],'err',[max(z[k] for z in zones) for k in ['cross_error','pressure_error','visc_error','B_error','jerk_error','Cerror','pressure_force_flux_error','visc_force_flux_error']],flush=True);return out
def run(N,dt,T,nu,eps,out,times):
 n=np.array(N);lens=np.sqrt([3.,2.,6.]);kn=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(x,1/x)) for x in n],indexing='ij'));k=kn*lens[:,None,None,None];q=np.sum(k*k,0);L=(n-1)//3;mask=np.all(abs(kn)<=L[:,None,None,None],axis=0)
 a=ic('pre_oblique',n,eps,1.,k,q,mask,4);wanted={round(t/dt) for t in times};res=[]
 def f(a):return physics.rhs(a,k,q,mask,nu)
 R=f(a)
 for i in range(round(T/dt)+1):
  if i in wanted:
   res.append(audit(a,R,k,q,mask,n,L,lens,nu,i*dt));Path(out).write_text(json.dumps(res,separators=(',',':'),allow_nan=False))
  if i==round(T/dt):break
  b=f(a+dt*R/2);c=f(a+dt*b/2);d=f(a+dt*c);a=physics.project(a+dt*(R+2*b+2*c+d)/6,k,q,mask);R=f(a)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs=3,default=[12,128,12]);p.add_argument('--dt',type=float,default=.02);p.add_argument('--T',type=float,default=4.8);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--times',type=float,nargs='+',default=[0,1.52,2.06,2.32,3.0,3.88,4.68,4.8]);p.add_argument('--out',required=True);a=p.parse_args();run(a.N,a.dt,a.T,a.nu,a.eps,a.out,a.times)
