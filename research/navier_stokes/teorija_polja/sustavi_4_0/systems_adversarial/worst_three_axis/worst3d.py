"""Finite 3DNS adversarial search, native CORE Mesh/Stage. Optimizes initial
data only; all replays unforced, unmodified full 3D Galerkin NS.
Periodic domain: finite evidence, not R3 regularity certificate."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[v]='1'
import numpy as np
from pathlib import Path
import json,time,argparse,sys
def integration_root():
 if os.environ.get('DRNAS_INTEGRATION'):return os.environ['DRNAS_INTEGRATION']
 if os.environ.get('DRNAS_REPO'):return str(Path(os.environ['DRNAS_REPO'])/'runtime/core/integration')
 p=Path(__file__).resolve().parent
 for r in (p,*p.parents):
  if (r/'runtime/core/integration/fluid3d/simultaneous/flow.py').exists():return str(r/'runtime/core/integration')
 return str(p)
sys.path.insert(0,integration_root())
from fluid3d.simultaneous.flow import Mesh,Stage,sym,cross,mv
def inner(g,a,b):return float(np.sum(g.weight*np.real(np.sum(a.conj()*b,axis=0))))
def moments(g,a):
 E=inner(g,a,a)/2;Z=inner(g,g.q*a,a)/2
 return E,Z
def P_value(g,s):return inner(g,g.q*s.a,s.N)
def P_grad(g,s):
 ell=g.real(g.q*s.a)
 return g.project(g.q*s.N+g.hat(cross(s.omega,ell))+g.curl(g.hat(cross(ell,s.u))))
def shell_retract(g,a,target,shells):
 a=g.project(a);v=np.sum(abs(a)**2,axis=0)*g.weight
 current=np.bincount(shells,weights=v,minlength=len(target))
 factors=np.sqrt(np.divide(target,current,out=np.zeros_like(target),where=current>0))
 return a*factors[shells]
def shell_tangent(g,a,z,target,shells):
 z=g.project(z);v=np.sum(np.real(a.conj()*z),axis=0)*g.weight
 coeff=np.divide(np.bincount(shells,weights=v,minlength=len(target)),target,out=np.zeros_like(target),where=target>0)
 return (z-a*coeff[shells])*(target[shells]>0)
def covariance(g,a):
 w=g.curl(a);G=np.einsum('ik,jk,k->ij',w,w.conj(),g.weight).real
 V=np.einsum('ik,jk,k->ij',a,a.conj(),g.weight).real
 W=(g.k*(g.weight*np.sum(abs(a)**2,axis=0)))@g.k.T
 norm=lambda B:np.linalg.eigvalsh(B)/np.trace(B)
 return {'vorticity_eig':norm(G).tolist(),'velocity_eig':norm(V).tolist(),'gradient_axes_eig':norm(W).tolist(),'G':G.tolist(),'V':V.tolist(),'W':W.tolist()}
def save_ic(path,g,a,meta):
 path=Path(path);tmp=path.with_name(path.name+'.tmp.npz');np.savez_compressed(tmp,modes=g.modes,a=a,lens=g.lens,meta=json.dumps(meta,separators=(',',':')));tmp.replace(path)
def load_ic(path,g):
 d=np.load(path);assert np.max(abs(d['lens']-g.lens))<1e-12
 data=d['a'];src={tuple(m):i for i,m in enumerate(d['modes'].T)};a=np.zeros((3,g.q.size),complex)
 for j,m in enumerate(g.modes.T):
  k=src.get(tuple(m))
  if k is not None:a[:,j]=data[:,k]
 omitted=np.sum(abs(data)**2)-np.sum(abs(a)**2)
 if omitted>1e-10:raise ValueError('initial retained velocity modes missing')
 return g.project(a),json.loads(str(d['meta']))
def optimize(out,N,K,seeds,iters,nu):
 out=Path(out);out.mkdir(parents=True,exist_ok=True);g=Mesh([N]*3,[1.,1.,1.]);assert K<=g.K.min()
 shells=np.rint(g.q).astype(int);counts=np.bincount(shells,weights=g.weight)
 # Fix all shell energies exactly instead of exchanging E,Z across seeds.
 target=counts*np.exp(-shells.max()*0-np.arange(len(counts))/(K*K/3))
 target[(np.arange(len(target))<1)|(np.arange(len(target))>K*K)]=0
 target/=target.sum() # sum target = 2E=1
 results=[];begin=time.time()
 for seed in range(seeds):
  rng=np.random.default_rng(20270101+seed);a=shell_retract(g,g.hat(rng.normal(size=(3,*g.shape))),target,shells)
  ainit=a.copy();s=Stage(g,a,nu);p0=P_value(g,s);hist=[p0];grad_error=None
  for i in range(iters):
   s=Stage(g,a,nu);p=P_value(g,s);z=shell_tangent(g,a,P_grad(g,s),target,shells)
   gradnorm=np.sqrt(inner(g,z,z))
   if gradnorm<1e-12:break
   z/=gradnorm
   if i==0:
    h=1e-6;fd=(P_value(g,Stage(g,shell_retract(g,a+h*z,target,shells),nu))-P_value(g,Stage(g,shell_retract(g,a-h*z,target,shells),nu)))/(2*h)
    grad_error=abs(fd-gradnorm)/max(1.,gradnorm)
   # monotone projected line search; all optimizer steps are preparation only.
   step=.35
   for trial in range(18):
    b=shell_retract(g,a+step*z,target,shells);val=P_value(g,Stage(g,b,nu))
    if val>p+1e-4*step*gradnorm:break
    step*=.5
   else:break
   a=b;hist.append(val)
  E,Z=moments(g,a);C=covariance(g,a);m=min(C['vorticity_eig'][0],C['velocity_eig'][0],C['gradient_axes_eig'][0])
  V=nu*inner(g,g.q*a,g.q*a)
  meta=dict(kind='optimized_shell',seed=seed,K=K,E=E,Z=Z,P_initial=p0,P=hist[-1],visc=V,min_three_axis=m,cov=C,iterations=len(hist)-1,gradient_relative_error=grad_error,history=hist)
  save_ic(out/f'opt{seed:02}.npz',g,a,meta)
  base=dict(kind='random_shell',seed=seed,K=K,E=E,Z=Z,P=p0,cov=covariance(g,ainit))
  save_ic(out/f'random{seed:02}.npz',g,ainit,base)
  results.append(meta);print('seed',seed,'P',p0,'->',hist[-1],'Z',Z,'axes',m,'grad error',grad_error,'elapsed',round(time.time()-begin,1),flush=True)
  (out/'optimization.json').write_text(json.dumps(results,separators=(',',':'),allow_nan=False))
 # Cyclic shear fields, all 3 components and all spatial axes, full divergence-free.
 for beta in (0.,1.,2.,3.,4.):
  X,Y,Z=g.phase
  for phase_id,phase in enumerate((0.,np.pi/2)):
   u=np.array([np.sin(Y+beta*np.sin(Z)),np.sin(Z+beta*np.sin(X+phase)),np.sin(X+beta*np.sin(Y-phase))])
   a=g.project(g.hat(u));a[:,g.q==0]=0;a/=np.sqrt(inner(g,a,a))
   E,Z0=moments(g,a);s=Stage(g,a,nu)
   name=f'tri{beta:g}_p{phase_id}'
   save_ic(out/(name+'.npz'),g,a,dict(kind='cyclic_shear',beta=beta,phase=phase,E=E,Z=Z0,P=P_value(g,s),cov=covariance(g,a)))
 # Taylor–Green and ABC controls: same initial E (different spectra).
 X,Y,Z=g.phase
 for name,u in [('TG',np.array([np.sin(X)*np.cos(Y)*np.cos(Z),-np.cos(X)*np.sin(Y)*np.cos(Z),np.zeros_like(X)])),('ABC',np.array([np.sin(Z)+np.cos(Y),np.sin(X)+np.cos(Z),np.sin(Y)+np.cos(X)]))]:
  a=g.project(g.hat(u));a/=np.sqrt(inner(g,a,a));E,Z0=moments(g,a);save_ic(out/(name+'.npz'),g,a,dict(kind=name,E=E,Z=Z0,P=P_value(g,Stage(g,a,nu)),cov=covariance(g,a)))
def rk(g,s,x,h,track):
 v=lambda a,b:g.point(a,b[:,None])[:,0]
 if track:v1=v(s.a,x)
 b0=s.a+h*s.R/2;b=Stage(g,b0,s.nu)
 if track:x2=x+h*v1/2;v2=v(b0,x2)
 c0=s.a+h*b.R/2;c=Stage(g,c0,s.nu)
 if track:x3=x+h*v2/2;v3=v(c0,x3)
 d0=s.a+h*c.R;d=Stage(g,d0,s.nu)
 if track:x4=x+h*v3;v4=v(d0,x4)
 new=g.project(s.a+h*(s.R+2*b.R+2*c.R+d.R)/6)
 if track:x=(x+h*(v1+2*v2+2*v3+v4)/6)%g.period
 rates=np.array([P_value(g,s),P_value(g,b),P_value(g,c),P_value(g,d)])
 Zs=np.array([moments(g,j.a)[1] for j in (s,b,c,d)])
 D=np.array([s.nu*inner(g,g.q*j.a,g.q*j.a) for j in (s,b,c,d)])
 integrals=h*np.array([Zs,rates,D])@np.array([1.,2.,2.,1.])/6
 return new,x,integrals
def diagnostics(g,s,t,x,ledger,E0,Z0,track,pressure=False):
 a=s.a;E,Z=moments(g,a);P=P_value(g,s);D=s.nu*inner(g,g.q*a,g.q*a)
 W=s.w;G=np.einsum('ik,jk,k->ij',W,W.conj(),g.weight).real/2;WR=g.curl(s.R);Gdot=sym(np.einsum('ik,jk,k->ij',W,WR.conj(),g.weight).real)
 # projected nonlinear force all components: transport and stretching, plus explicit projection.
 # Native grid exact for inner products against retained modes.
 A=s.A;B=s.B;stretch=s.stretch;tr=-mv(B,s.u)
 sh=g.hat(stretch);th=g.hat(tr);vh=-s.nu*g.q*W;pr=g.curl(s.N)-sh-th
 tens=lambda F:sym(np.einsum('ik,jk,k->ij',W,F.conj(),g.weight).real)
 parts=np.stack([tens(th),tens(sh),tens(vh),tens(pr)])
 e=abs(W)**2*g.weight;tail=float(np.sum(e[:,g.edge])/max(np.sum(e),1e-300))
 w2=np.sum(s.omega**2,axis=0);peak_idx=np.unravel_index(w2.argmax(),g.shape);peak=np.array(peak_idx)*g.period/g.shape
 row=dict(t=t,E=E,Z=Z,P=P,D=D,rate=P-D,tail=tail,omega_max=float(np.sqrt(w2.max())),peak=peak.tolist(),G=G.tolist(),directional_rate=Gdot.tolist(),directional_parts=parts.tolist(),tensor_closure=float(np.max(abs(Gdot-parts.sum(0)))),Zrate_error=abs(float(np.trace(Gdot))-(P-D)),energy_identity=abs(inner(g,a,s.R)+2*s.nu*Z),E_defect=E-E0+2*s.nu*ledger[0],Z_defect=Z-Z0-ledger[1]+ledger[2],ledger=ledger.tolist())
 if track:
  w=g.point(W,x[:,None])[:,0];M=g.point((1j*a[:,None]*g.k).reshape(9,-1),x[:,None])[:,0].reshape(3,3);ss=sym(M)
  row.update(marker=x.tolist(),marker_m=float(w@w),marker_P=float(w@ss@w),marker_q=float(np.trace(M@M)),marker_omega=w.tolist())
 if pressure:
  gp=Mesh(4*g.K+3,g.lens,limit=g.K);g2=Mesh(gp.shape,g.lens,limit=2*g.K)
  Ap=gp.gradient(a);S=sym(Ap);wp=gp.real(W);q=np.einsum('ij...,ji...->...',Ap,Ap);qh=g2.hat(q);H=g2.real(-g2.k[:,None]*g2.k*g2.invq*qh)
  pressure_tensor=-np.mean(wp[:,None]*H*wp[None,:],axis=(-3,-2,-1))
  stretch_tensor=np.mean(mv(S,wp)[:,None]*mv(S,wp)[None,:],axis=(-3,-2,-1))
  lapS=sym(gp.gradient(-g.q*a));lapw=gp.real(-g.q*W)
  visc=s.nu*np.mean(2*np.sum(lapw*mv(S,wp),axis=0)+np.sum(wp*mv(lapS,wp),axis=0))
  dp_exact=s.derivatives[1] + s.nu*2*inner(g,g.q*a,g.q*s.R) # P'=Z'' + D'
  pred=float(pressure_tensor.sum()+np.trace(stretch_tensor)+visc)
  row.update(dp=float(dp_exact),dp_pressure=pressure_tensor.tolist(),dp_geometry=float(np.trace(stretch_tensor)),dp_visc=float(visc),dp_projection=float(dp_exact-pred),pressure_trace_error=float(np.max(abs(np.trace(H,axis1=0,axis2=1)+q))))
 return row
def run(ic,N,nu,T,dt,cfl,sample,out,track=False,pressure=False,stop_tail=None,pressure_stride=1):
 lens=np.load(ic)['lens'];g=Mesh([N]*3,lens);a,meta=load_ic(ic,g);E0,Z0=moments(g,a);s=Stage(g,a,nu);A=s.A;prod=np.sum(s.omega*mv(A,s.omega),axis=0);idx=np.unravel_index(prod.argmax(),g.shape);x=np.array(meta.get('marker',np.array(idx)*g.period/g.shape),float)%g.period
 rows=[];ledger=np.zeros(3);t=0.;last=-sample;steps=0;begin=time.time();peak=(-1,None);next_diag=0.
 def save():Path(out).write_text(json.dumps(dict(ic=Path(ic).name,N=N,lens=g.lens.tolist(),nu=nu,T=T,dt=dt,cfl=cfl,sample=sample,pressure_stride=pressure_stride,meta=meta,rows=rows,steps=steps,elapsed=time.time()-begin,termination=termination),separators=(',',':'),allow_nan=False))
 termination='time horizon'
 while True:
  s=Stage(g,a,nu);Z=moments(g,a)[1]
  if Z>peak[0]:peak=(Z,t)
  take=t>=next_diag-1e-10 or t>=T-1e-10
  if take:
   r=diagnostics(g,s,t,x,ledger,E0,Z0,track,pressure and (len(rows)%pressure_stride==0 or t>=T-1e-10));rows.append(r);next_diag+=sample
   if stop_tail is not None and r['tail']>stop_tail:termination='spectral edge warning';break
   save()
   if steps%100==0 or t>=T-1e-10: print(Path(ic).stem,N,nu,'t',round(t,4),'Z/Z0',Z/Z0,'tail',r['tail'],'elapsed',round(time.time()-begin,1),flush=True)
  if t>=T-1e-10:break
  speed=float(np.max(np.sum(abs(s.u)*(g.K*g.lens)[:,None,None,None],axis=0)))
  h=min(dt,cfl/max(speed,1e-12),.6/(nu*max(g.q)),T-t,next_diag-t)
  if h<1e-11:raise RuntimeError('step underflow')
  a,x,incr=rk(g,s,x,h,track);ledger+=incr;t+=h;steps+=1
  if not np.all(np.isfinite(a)):termination='nonfinite';break
 save();print('DONE',Path(ic).stem,N,nu,'peak ratio',peak[0]/Z0,'at',peak[1],'end',rows[-1]['t'],'reason',termination,'elapsed',time.time()-begin,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();subp=p.add_subparsers(dest='cmd',required=True)
 q=subp.add_parser('opt');q.add_argument('--out',required=True);q.add_argument('--N',type=int,default=24);q.add_argument('--K',type=int,default=5);q.add_argument('--seeds',type=int,default=12);q.add_argument('--iters',type=int,default=60);q.add_argument('--nu',type=float,default=1e-4)
 q=subp.add_parser('run');q.add_argument('--ic',required=True);q.add_argument('--N',type=int,required=True);q.add_argument('--nu',type=float,default=1e-4);q.add_argument('--T',type=float,default=2.);q.add_argument('--dt',type=float,default=.02);q.add_argument('--cfl',type=float,default=.55);q.add_argument('--sample',type=float,default=.05);q.add_argument('--out',required=True);q.add_argument('--track',action='store_true');q.add_argument('--pressure',action='store_true');q.add_argument('--stop-tail',type=float);q.add_argument('--pressure-stride',type=int,default=1)
 a=vars(p.parse_args());cmd=a.pop('cmd');(optimize if cmd=='opt' else run)(**a)
