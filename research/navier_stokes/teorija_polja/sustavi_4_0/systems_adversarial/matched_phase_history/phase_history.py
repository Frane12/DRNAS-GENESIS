"""Matched modal spectra and full retarded vorticity response on same RK4 stages.
The velocity uses the unmodified CORE Stage. Extra records never feed back into u.
"""
import os,sys,json,time,argparse,hashlib
from pathlib import Path
for x in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[x]='1'
import numpy as np
from scipy import fft
R=Path(os.environ['DRNAS_REPO']);H=R/'runtime/core/integration/fluid3d/handover';sys.path.insert(0,str(H));sys.path.insert(0,str(R/'runtime/core/integration'))
from evolve import dns,initial,write,sha,WORST,need
from fluid3d.simultaneous.flow import Mesh,Stage,sym,mv
from particles import gather
from pressure import zones

NAMES=['inherited','initial_stretch','pressure_history','viscous_history','Galerkin_history','vorticity_residual']
def nrm(g,a):return float(np.sqrt(np.sum(g.weight*np.sum(abs(a)**2,axis=0))))
def phase(g,a,seed):
 if seed==-1:return a.copy()
 # nonconstant scalar phase on each Fourier mode; preserve Hermitian relation incl kz=0.
 # phase jitter around reverse velocity, strong initial adverse stretching without exact sign reversal.
 ref=Mesh([32]*3,g.lens);rng=np.random.default_rng(seed);theta=rng.uniform(-.75,.75,len(ref.q));map_mode={tuple(k):i for i,k in enumerate(ref.modes.T)}
 for i,k in enumerate(ref.modes.T):
  if k[2]==0:
   j=map_mode[tuple(-k)]
   if i==j:theta[i]=0.
   elif i>j:theta[i]=-theta[j]
 full=np.array([theta[map_mode[tuple(k)]] if tuple(k) in map_mode else 0. for k in g.modes.T])
 return -a*np.exp(1j*full)
def prod(g,a):s=Stage(g,a,1e-4);return float(np.mean(np.sum(s.omega*s.stretch,axis=0)))
def initial_pair(g):
 ic=WORST/'ic/opt09.npz';a,meta=dns.load_ic(ic,g);cand=[(i,prod(g,phase(g,a,i))) for i in range(12)];seed=min(cand,key=lambda q:q[1])[0];return a,phase(g,a,seed),meta,dict(seed=seed,P_original=prod(g,a),candidates=cand,modal_error=float(np.max(abs(np.sum(abs(a)**2,0)-np.sum(abs(phase(g,a,seed))**2,0)))),ic=sha(ic))
def adv(g,vel,c):
 p=g.real(c);out=np.zeros_like(c)
 for i in range(3):out-=1j*g.k[i]*g.hat(p*vel[i])
 return out

def sources(g,gp,s,kfull,iq):
 a=s.a;w=s.w;S=sym(s.A);wt=g.curl(s.R);s0=g.hat(mv(S,s.omega));
 # L_K(s_K) from differentiated actual discrete RHS, not from H itself.
 st=g.hat(mv(sym(g.gradient(s.R)),s.omega)+mv(S,g.real(wt)))
 total=st-adv(g,s.u,s0)+s.nu*g.q*s0
 # full q at all 2K modes; full H from Poisson on >4K grid; then project cubic product.
 A=gp.gradient(a);wf=gp.real(w);q=np.einsum('ij...,ji...->...',A,A);qh=fft.rfftn(q,axes=(-3,-2,-1),norm='forward');Hp=np.zeros_like(wf)
 for i in range(3):
  for j in range(3):Hp[i]-=fft.irfftn(-kfull[i]*kfull[j]*iq*qh,s=gp.shape,axes=(-3,-2,-1),norm='forward')*wf[j]
 P=gp.hat(Hp)
 # Full viscous mixing −2ν Σ(∂_iS)(∂_iω), quadratic projection exact at native dealias.
 sh=sym(1j*a[:,None]*g.k);vv=np.zeros_like(s.omega)
 for i in range(3):vv+=mv(g.real(1j*sh*g.k[i]),g.real(1j*w*g.k[i]))
 V=-2*s.nu*g.hat(vv);rem=total-P-V
 rw=wt-(s0+adv(g,s.u,w)-s.nu*g.q*w)
 return s0,P,V,rem,rw

def gram(g,comp):
 # cross channels include both directions; G_ab = 1/2 sym<ω_a⊗ω_b>.
 B=np.einsum('aim,bjm,m->abij',comp,comp.conj(),g.weight,optimize=True).real
 return (B+B.swapaxes(-1,-2))/4

def local(mu,c):
 B=np.einsum('zp,aip,bjp->zabij',mu,c,c,optimize=True)
 return (B+B.swapaxes(-1,-2))/4

def run(N,which,T,dt,sample,nu,out):
 g=Mesh([N]*3,[1.]*3);a,b,meta,pair=initial_pair(g);u=a if which=='grow' else b
 gp=Mesh([4*int(g.K.max())+3]*3,g.lens,limit=g.K);k0=[np.fft.fftfreq(n,1/n) for n in gp.shape];k0[-1]=np.fft.rfftfreq(gp.shape[-1],1/gp.shape[-1]);kfull=np.meshgrid(*k0,indexing='ij',sparse=True);q=sum(x*x for x in kfull);iq=np.divide(1.,q,out=np.zeros_like(q),where=q>0)
 s=Stage(g,u,nu);w=s.w;s0=g.hat(s.stretch);z=np.zeros((9,*w.shape),complex);z[0]=w;z[1]=s0
 # z0 inherited passive w, z1 initial s, z2/3/4 transported source integrals,
 # z5/6/7 their second integrals, z8 direct projected vorticity residual.
 _,x0=initial(g,u,np.array(meta['marker']),9);x=x0.copy();mu=zones(np.prod(np.cos((x0[1:]-x0[0])/2)**8,axis=1))[0]*(2.4**3/np.prod(g.period))/len(x0[1:]);t=0.;rows=[];begin=time.time();i=0
 def rhs(a,z,x):
  s=Stage(g,a,nu);s0,P,V,rem,rw=sources(g,gp,s,kfull,iq);r=adv(g,s.u,z)-nu*g.q*z;r[2]+=P;r[3]+=V;r[4]+=rem;r[5]+=z[2];r[6]+=z[3];r[7]+=z[4];r[8]+=rw
  px=x.T/g.period[:,None]*np.array(g.shape)[:,None]
  from scipy.ndimage import map_coordinates
  vel=np.array([map_coordinates(c,px,order=3,mode='grid-wrap',prefilter=True) for c in s.u]).T
  return s,r,vel,(s0,P,V,rem,rw)
 while True:
  s=Stage(g,u,nu)
  if t>=i*sample-1e-10 or t>=T-1e-10:
   i+=1;comp=np.stack([z[0],t*z[1],z[5],z[6],z[7],z[8]]);G=gram(g,comp);actual=gram(g,s.w[None])[0,0];err=s.w-comp.sum(0);sr=g.hat(s.stretch);serr=sr-z[1:5].sum(0);interp=gather(g,x[1:],6);cp=np.array([[interp(v) for v in g.real(c)] for c in comp]);wp=np.array([interp(v) for v in s.omega]);J=local(mu,cp);Jw=local(mu,wp[None])[:,0,0];Pplus=float(np.mean(np.sum(s.omega*s.stretch,0)));f=gram(g,comp[1:]).sum((0,1));classes=[]
   for kap in (4,8):
    bits=np.sum((np.abs(g.k)>=kap)*np.array([1,2,4])[:,None],0);sectors=[gram(g,comp*(bits==b)) for b in range(8)];classes.append(dict(kap=kap,Gram=np.array(sectors).tolist(),closure=float(np.max(abs(np.array(sectors).sum(0)-G)))))
   row=dict(t=t,E=float(np.trace(s.masses[0],axis1=-2,axis2=-1).sum()),Z=float(np.trace(actual)),P=Pplus,tail=float(np.sum(g.weight*g.edge*np.sum(abs(s.w)**2,0))/(2*np.trace(actual))),global_Gram=G.tolist(),actual_G=actual.tolist(),fresh_G=f.tolist(),zones=J.tolist(),zone_actual=Jw.tolist(),zone_closure=float(np.max(abs(J.sum((1,2))-Jw))),w_rel=nrm(g,err)/max(nrm(g,s.w),1e-30),s_rel=nrm(g,serr)/max(nrm(g,sr),1e-30),spectral=classes)
   rows.append(row);write(out,dict(N=N,which=which,dt=dt,T=T,sample=sample,nu=nu,pair=pair,channels=NAMES,rows=rows));print(N,which,t,row['Z'],row['w_rel'],row['s_rel'],time.time()-begin,flush=True)
  if t>=T-1e-10:break
  s,r1,p1,_=rhs(u,z,x);speed=float(np.max(np.sum(abs(s.u)*(g.K*g.lens)[:,None,None,None],axis=0)));h=min(dt,.45/max(speed,1e-12),.6/(nu*max(g.q)),T-t,i*sample-t)
  b,r2,p2,_=rhs(u+h*s.R/2,z+h*r1/2,x+h*p1/2);c,r3,p3,_=rhs(u+h*b.R/2,z+h*r2/2,x+h*p2/2);d,r4,p4,_=rhs(u+h*c.R,z+h*r3,x+h*p3);u=g.project(u+h*(s.R+2*b.R+2*c.R+d.R)/6);z+=h*(r1+2*r2+2*r3+r4)/6;x=(x+h*(p1+2*p2+2*p3+p4)/6)%g.period;t+=h
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,required=True);p.add_argument('--which',choices=['grow','brake'],required=True);p.add_argument('--T',type=float,default=.3);p.add_argument('--dt',type=float,default=.005);p.add_argument('--sample',type=float,default=.05);p.add_argument('--nu',type=float,default=1e-4);p.add_argument('--out',type=Path,required=True);run(**vars(p.parse_args()))
