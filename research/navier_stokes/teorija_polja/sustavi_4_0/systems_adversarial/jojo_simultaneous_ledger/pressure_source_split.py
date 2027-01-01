"""Simultaneous CORE 0.42.0: deformation/rotation split of full Poisson force.
Diagnostic split, not extra forces. Native Stage RK4, padded quadratic sources."""
import os,sys,json,argparse
for e in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[e]='1'
import numpy as np
from scipy import fft
from pathlib import Path
REPO=Path(os.environ.get('DRNAS_REPO','/tmp/drnas_pressure'))
sys.path.insert(0,str(REPO/'runtime/core/integration'))
from fluid3d.simultaneous.flow import Mesh,Stage,sym,cross,mv
def audit(g,a,R,nu,t):
 m=4*g.K+3;gp=Mesh(m,g.lens,limit=g.K)
 assert np.array_equal(gp.modes,g.modes)
 axes=(-3,-2,-1)
 f=lambda x:fft.rfftn(x,axes=axes,norm='forward')
 inv=lambda x:fft.irfftn(x,s=tuple(m),axes=axes,norm='forward')
 k0=[np.fft.fftfreq(int(n),1/int(n)) for n in m];k0[-1]=np.fft.rfftfreq(int(m[-1]),1/int(m[-1]))
 k=np.array(np.meshgrid(*k0,indexing='ij'))*g.lens[:,None,None,None];q=np.sum(k*k,0);iq=np.divide(1.,q,out=np.zeros_like(q),where=q>0)
 u=gp.real(a);ut=gp.real(R);A=gp.gradient(a);At=gp.gradient(R);S=sym(A);St=sym(At);w=gp.real(gp.curl(a));wt=gp.real(gp.curl(R))
 qs=np.sum(S*S,axis=(0,1));qr=np.sum(w*w,axis=0)/2;qt0=np.sum(2*S*St,axis=(0,1));qt1=np.sum(w*wt,axis=0)
 direct=np.einsum('ij...,ji...->...',A,A)
 signed=np.stack([qs,-qr]);h=f(signed);p=h*iq;F=-1j*k[None]*p[:,None];ft=-1j*k[None]*f(np.stack([qt0,-qt1]))[:,None]*iq
 f0=inv(F);fr=f0.sum(0);directF=inv(-1j*k*f(direct)*iq)
 # All component force/jerk Grams on the same spatial grid.
 # J contains cubic terms: sampled quadrature; identity is pointwise exact.
 grad=inv(1j*F[:,:,None]*k[None,None])
 J=inv(ft)+np.einsum('sij...,j...->si...',grad,u)
 Jtotal=inv(-1j*k*f(2*np.einsum('ij...,ji...->...',A,At))*iq)+mv(inv(k[:,None]*k*f(direct)*iq),u)
 # Pressure source shape and material budget.
 qhat=f(signed);gradq=inv(1j*qhat[:,None]*k);lapq=inv(-q*qhat)
 Lq=np.stack([qt0,-qt1])+np.einsum('si...,i...->s...',gradq,u)-nu*lapq
 H=inv(-k[:,None]*k*f(direct)*iq)
 Fv=gp.real(-nu*gp.q*a);acc=ut+mv(A,u);res=acc-fr-Fv
 # Full Galerkin residual derivative and actual source PDE.
 rh=f(res);Ar=inv(1j*rh[:,None]*k);wr=inv(1j*cross(k,rh))
 # ∂l S and ∂l ω in exact retained spectral space.
 dS=[sym(gp.gradient(1j*gp.k[l]*a)) for l in range(3)]
 dw=[gp.gradient(gp.curl(a))[:,l] for l in range(3)]
 ts3=np.einsum('ij...,jk...,ki...->...',S,S,S);prod=np.einsum('i...,ij...,j...->...',w,S,w)
 Lpred=np.stack([-2*ts3-.5*prod-2*np.sum(S*H,axis=(0,1))-2*nu*sum(np.sum(x*x,axis=(0,1)) for x in dS)+2*np.sum(S*sym(Ar),axis=(0,1)),
                -prod+nu*sum(np.sum(x*x,axis=0) for x in dw)-np.sum(w*wr,axis=0)])
 phase=gp.phase
 def ledger(W):
  avg=lambda x:np.mean(x,axis=axes)
  gram=lambda x:np.array([[avg(W*x[i,:,None]*x[j,None,:]) for j in range(2)] for i in range(2)])
  G=gram(f0);GJ=gram(J);crossT=G[0,1]+G[1,0];total=avg(W*fr[:,None]*fr[None,:])
  powers=avg(W*f0*u[None]);Q=avg(W*signed);qvar=avg(W*(signed-np.mean(signed,axis=axes,keepdims=True))**2)
  n=np.trace(G[0,0]);r=np.trace(G[1,1]);cr=np.trace(crossT);den=n+r
  return dict(gram=G.tolist(),jerk=GJ.tolist(),cross=crossT.tolist(),total=total.tolist(),work=powers.tolist(),q_means=Q.tolist(),q_variance=qvar.tolist(),eta=float(np.trace(total)/den) if den else None,opposing_corr=float(-cr/(2*np.sqrt(n*r))) if n*r else None,closure=float(np.max(abs(total-G.sum(axis=(0,1))))))
 zones=[ledger(np.ones(m))]
 for signs in [(a,b,c) for a in [-1,1] for b in [-1,1] for c in [-1,1]]:
  z=ledger(np.prod([(1+s*np.cos(p))/2 for s,p in zip(signs,phase)],axis=0));z['signs']=signs;zones.append(z)
 return dict(t=t,Z=float(np.sum(g.weight*g.q*np.sum(abs(a)**2,axis=0))/2),tail=float(np.sum(g.weight[g.edge]*g.q[g.edge]*np.sum(abs(a[:,g.edge])**2,axis=0))/max(np.sum(g.weight*g.q*np.sum(abs(a)**2,axis=0)),1e-300)),
  source_closure=float(np.max(abs(signed.sum(0)-direct))),force_closure=float(np.max(abs(fr-directF))),jerk_closure=float(np.max(abs(J.sum(0)-Jtotal))),Lq_error=np.max(abs(Lq-Lpred),axis=(1,2,3)).tolist(),rms_res=float(np.sqrt(np.mean(np.sum(res*res,axis=0)))),zones=zones)
def run(N,dt,T,eps,nu,out):
 g=Mesh(N,np.sqrt([3.,2.,6.]));X,Y,Z=g.phase;u=np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X+4*np.sin(Y))]);a=g.project(g.hat(u));a[:,g.q==0]=0
 wanted={round(t/dt) for t in (0,1.52,2.06,2.32,3.0,3.88,4.68,4.8) if t<=T};rows=[]
 for i in range(round(T/dt)+1):
  R=Stage(g,a,nu).R
  if i in wanted:
   x=audit(g,a,R,nu,i*dt);rows.append(x);Path(out).write_text(json.dumps(dict(N=N,dt=dt,eps=eps,nu=nu,rows=rows),separators=(',',':'),allow_nan=False));z=x['zones'][0];G=np.array(z['gram']);print(N,eps,i*dt,'eta',z['eta'],'corr',z['opposing_corr'],'rms',[np.sqrt(np.trace(G[j,j])) for j in range(2)],'total',np.sqrt(np.trace(z['total'])),'errors',x['source_closure'],x['force_closure'],x['jerk_closure'],x['Lq_error'],flush=True)
  if i==round(T/dt):break
  b=Stage(g,a+dt*R/2,nu).R;c=Stage(g,a+dt*b/2,nu).R;d=Stage(g,a+dt*c,nu).R;a=g.project(a+dt*(R+2*b+2*c+d)/6)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs=3,default=[12,128,12]);p.add_argument('--dt',type=float,default=.02);p.add_argument('--T',type=float,default=4.8);p.add_argument('--eps',type=float,default=.002);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--out',required=True);a=p.parse_args();run(a.N,a.dt,a.T,a.eps,a.nu,a.out)
