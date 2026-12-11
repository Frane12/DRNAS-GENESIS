import numpy as np
from scipy.fft import fftn, ifftn
from scipy.ndimage import map_coordinates
import sys,time,json
N=int(sys.argv[1]); dt=float(sys.argv[2]); nu=float(sys.argv[3]); case=sys.argv[4]; T=float(sys.argv[5]) if len(sys.argv)>5 else .8
k1=np.fft.fftfreq(N,1/N); k=np.array(np.meshgrid(k1,k1,k1,indexing='ij')); k2=np.sum(k*k,axis=0); ik2=np.divide(1.,k2,out=np.zeros_like(k2),where=k2!=0); mask=np.all(np.abs(k)<N/3,axis=0)
def fft(x): return fftn(x,axes=(-3,-2,-1),workers=2)
def ifft(x): return ifftn(x,axes=(-3,-2,-1),workers=2).real
rng=np.random.default_rng(413); U=np.zeros((3,N,N,N),complex)
for i in range(-3,4):
 for j in range(-3,4):
  for l in range(-3,4):
   kk=np.array([i,j,l]); norm=np.linalg.norm(kk)
   if norm==0 or norm>3.1 or tuple(kk)<(0,0,0): continue
   v=rng.normal(size=3)+1j*rng.normal(size=3); v-=kk*np.dot(kk,v)/norm**2; v*=np.exp(-.4*norm**2)
   U[:,i%N,j%N,l%N]=v; U[:,-i%N,-j%N,-l%N]=v.conj()
if case=='tg':
 x,y,z=np.meshgrid(*(np.arange(N)*2*np.pi/N,)*3,indexing='ij'); base=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),0*x]); U*=.25/np.sqrt(np.sum(abs(U)**2)); U+=fft(base)/N**3
U*=N**3/np.sqrt(np.sum(abs(U)**2)); U*=mask
rng=np.random.default_rng(1415); M0=96; scales=np.array([.12,.35,.8]); M=M0*len(scales); centers=rng.uniform(0,2*np.pi,(M,3)); directions=rng.normal(size=(M,3)); directions/=np.linalg.norm(directions,axis=1)[:,None]; r0=directions*np.repeat(scales,M0)[:,None]; X=np.stack([centers-r0/2,centers,centers+r0/2]); F=np.tile(np.eye(3),(M,1,1)); B=np.zeros((M,14)); glob=0.
def interp(field,X):
 shape=field.shape[:-3]; coords=(X.reshape(-1,3)*N/(2*np.pi)).T
 z=np.stack([map_coordinates(f,coords,order=3,mode='grid-wrap',prefilter=True) for f in field.reshape((-1,N,N,N))],axis=-1)
 return z.reshape(X.shape[:-1]+shape)
def calc(U,X,F,full=False):
 u=ifft(U); A=ifft(1j*U[:,None]*k[None,:]); adv=np.einsum('ijxyz,jxyz->ixyz',A,u,optimize=False); advh=fft(adv)*mask; long=k*(np.sum(k*advh,axis=0)*ik2); visc=-nu*k2*U; rhs=-advh+long+visc
 up=interp(u,X); Am=interp(A,X[1]); pp=interp(ifft(-long),X[[0,2]]); vp=interp(ifft(visc),X[[0,2]])
 r=X[2]-X[0]; du=up[2]-up[0]; dp=pp[1]-pp[0]; dv=vp[1]-vp[0]; l2=np.sum(r*r,axis=1); e=.5*np.sum(du*du,axis=1); q=e/l2; sig=np.sum(r*du,axis=1)/l2
 P=-np.sum(du*dp,axis=1); V=np.sum(du*dv,axis=1); qp=P/l2; qv=V/l2; qg=-2*sig*q; sg=2*q-2*sig**2; sp=-np.sum(r*dp,axis=1)/l2; sv=np.sum(r*dv,axis=1)/l2
 W=1/(1+(l2/.35**2)**2); Wprime=-4*W*(1-W); br=np.column_stack([P,V,qp,qv,qg,sg,sp,sv,W*(P+V),e*Wprime*sig,P/np.maximum(e,1e-300),V/np.maximum(e,1e-300),-2*sig,np.abs(2*sig)]); fd=Am@F; diss=nu*np.sum(k2*abs(U)**2)/N**6
 if full:
  rlin=(F@r0[:,:,None])[:,:,0]; dulin=(Am@rlin[:,:,None])[:,:,0]; re=np.linalg.norm(rlin-r,axis=1)/np.sqrt(l2); ue=np.linalg.norm(dulin-du,axis=1)/(np.linalg.norm(du,axis=1)+1e-14)
  return dict(e=e,q=q,sig=sig,gate=W*e,l=np.sqrt(l2),P=P,V=V,qp=qp,qv=qv,qg=qg,sg=sg,sp=sp,sv=sv,re=re,ue=ue,det=np.linalg.det(F),E=.5*np.sum(abs(U)**2)/N**6,div=np.sqrt(np.sum(abs(np.sum(k*U,axis=0))**2))/N**3,tail=np.sum(abs(U[:,np.sqrt(k2)>=6])**2)/np.sum(abs(U)**2))
 return rhs,up,fd,br,diss


# Smooth, nested partition of the discrete periodic Hessian Green kernel.
RADS=np.array([.6,1.2,2.4]); ij=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
xx=np.fft.fftfreq(N)*2*np.pi; rho=np.sqrt(sum(z*z for z in np.meshgrid(xx,xx,xx,indexing='ij')))
def cutoff(R):
    z=np.clip((rho/R-.8)/.4,0,1); return 1-z*z*(3-2*z)
chi=[cutoff(R) for R in RADS]; windows=[chi[0],chi[1]-chi[0],chi[2]-chi[1],1-chi[2]]
K=np.array([ifft(-k[i]*k[j]*ik2) for i,j in ij]); KH=np.array([fft(K*w) for w in windows]);
z,w=np.polynomial.legendre.leggauss(6); z=(z+1)/2; w=w/2

def pressure_parts(U,X):
    A=ifft(1j*U[:,None]*k[None,:]); g=fft(np.einsum('ijxyz,jixyz->xyz',A,A))*mask; g[0,0,0]=0
    r=X[2]-X[0]; l=np.linalg.norm(r,axis=1); n=r/l[:,None]; pts=X[0][None,:,:]+z[:,None,None]*r[None,:,:]
    u=interp(ifft(U),X[[0,2]]); v=u[1]-u[0]; L=np.cross(r,v)
    Hs=[]; Ps=[]; Js=[]
    for kh in KH:
        h=np.einsum('i,ijc->jc',w,interp(ifft(kh*g),pts)); H=np.zeros((len(r),3,3))
        for c,(i,j) in enumerate(ij): H[:,i,j]=H[:,j,i]=h[:,c]
        Hr=np.einsum('mij,mj->mi',H,r); Ps.append(-np.sum(r*Hr,axis=1)/l**2); Js.append(-2*np.sum(L*np.cross(r,Hr),axis=1)); Hs.append(H)
    pp=interp(ifft(1j*k*g*ik2),X[[0,2]]); dp=pp[1]-pp[0]
    return dict(shell_p=np.stack(Ps,axis=-1),shell_j=np.stack(Js,axis=-1),direct_p=-np.sum(r*dp,axis=1)/l**2,direct_j=-2*np.sum(L*np.cross(r,dp),axis=1),grad_g_l1=float(np.mean(abs(ifft(g)))),Hsum=np.sum(Hs,axis=0))

from pathlib import Path
out=Path(__file__).parent
nstep=round(T/dt); dt=T/nstep; tstart=time.time(); hist=[]; budgets=[]; times=[]; gd=[]
def snap(t):
 now=calc(U,X,F,True); now.update(pressure_parts(U,X)); hist.append(now); budgets.append(B.copy()); times.append(t); gd.append(glob)
 if round(t/dt)%max(1,nstep//8)==0: print(f'{case} N={N} t={t:.3f} E={now["E"]:.7f} max_q={now["q"].max():.5g} min_l={now["l"].min():.5g} sec={time.time()-tstart:.1f}',flush=True)
snap(0.)
for j in range(nstep):
 a=calc(U,X,F); b=calc(U+dt/2*a[0],X+dt/2*a[1],F+dt/2*a[2]); c=calc(U+dt/2*b[0],X+dt/2*b[1],F+dt/2*b[2]); d=calc(U+dt*c[0],X+dt*c[1],F+dt*c[2]); U+=dt/6*(a[0]+2*b[0]+2*c[0]+d[0]); X+=dt/6*(a[1]+2*b[1]+2*c[1]+d[1]); F+=dt/6*(a[2]+2*b[2]+2*c[2]+d[2]); B+=dt/6*(a[3]+2*b[3]+2*c[3]+d[3]); glob+=dt/6*(a[4]+2*b[4]+2*c[4]+d[4]);
 if (j+1)%max(1,round(.05/dt))==0 or j+1==nstep: snap((j+1)*dt)
np.savez_compressed(out/f'radius_{case}_{N}_{dt:.5f}_{nu:.3f}.npz',t=np.array(times),B=np.array(budgets),global_diss=np.array(gd),**{key:np.stack([h[key] for h in hist]) for key in hist[0]})
print('DONE',flush=True)
