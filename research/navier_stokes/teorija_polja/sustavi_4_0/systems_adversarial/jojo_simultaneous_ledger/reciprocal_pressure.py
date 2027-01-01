"""One native full 3DNS path: moving Eulerian core/environment, signed reciprocal
pressure-source feedback, kinetic/enstrophy ledgers, terminal path attribution.
No modification of the actual dynamics; every diagnostic comes from its state."""
import os,sys,json,argparse
for e in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[e]='1'
import numpy as np
from scipy import fft
from pathlib import Path
REPO=Path(os.environ.get('DRNAS_REPO','/tmp/root_reciprocal'))
sys.path.insert(0,str(REPO/'runtime/core/integration'))
from fluid3d.simultaneous.flow import Mesh,Stage,sym,cross,mv
T0=2.32;T1=4.68
NAMES=['transport','nonpressure','moving_mask','core_H','environment_H']
def audit(g,a,R,marker,vc,nu,z0,t,detail=True):
 # Oversampled quadratic/cubic fields; smooth masks remain diagnostic quadrature.
 m=6*g.K+3;gp=Mesh(m,g.lens,limit=g.K);axes=(-3,-2,-1)
 f=lambda x:fft.rfftn(x,axes=axes,norm='forward')
 inv=lambda x:fft.irfftn(x,s=tuple(m),axes=axes,norm='forward')
 k0=[np.fft.fftfreq(int(n),1/int(n)) for n in m];k0[-1]=np.fft.rfftfreq(int(m[-1]),1/int(m[-1]))
 k=np.array(np.meshgrid(*k0,indexing='ij'))*g.lens[:,None,None,None];K2=np.sum(k*k,0);iq=np.divide(1.,K2,out=np.zeros_like(K2),where=K2>0);symb=-k[:,None]*k[None,:]*iq
 weight=np.ones(K2.shape);weight[:,:,1:]=2
 avg=lambda x:np.mean(x,axis=axes)
 u=gp.real(a);ut=gp.real(R);A=gp.gradient(a);At=gp.gradient(R);S=sym(A);w=gp.real(gp.curl(a));wt=gp.real(gp.curl(R));B=gp.gradient(gp.curl(a));q=np.einsum('ij...,ji...->...',A,A);qt=2*np.einsum('ij...,ji...->...',A,At)
 qs=np.sum(S*S,axis=(0,1));qr=np.sum(w*w,axis=0)/2;P=np.einsum('i...,ij...,j...->...',w,S,w)
 # Actual global Z and exact native temporal derivative.
 z=.5*np.sum(g.weight*g.q*np.sum(abs(a)**2,axis=0));zp=np.sum(g.weight*g.q*np.real(np.sum(np.conj(a)*R,axis=0)))
 rho=.2+.4*z0/(z0+z);rhop=-.4*z0*zp/(z0+z)**2
 dx=gp.phase/g.lens[:,None,None,None]-marker[:,None,None,None];dx-=g.period[:,None,None,None]*np.rint(dx/g.period[:,None,None,None]);dist=np.sqrt(np.sum(dx*dx,0));n=np.divide(dx,dist,out=np.zeros_like(dx),where=dist>0)
 s=dist/rho;y=np.clip(s-1,0,1);mu=1-10*y**3+15*y**4-6*y**5;der=-30*y*y*(1-y)**2;der2=-60*y*(1-y)*(1-2*y)
 gradmu_analytic=der*n/rho;lapmu_analytic=der2/rho**2+np.divide(2*der,rho*dist,out=np.zeros_like(dist),where=dist>0)
 # Exact discrete integration-by-parts of sampled mask: spectral derivatives,
 # record differences to continuum formula as a diagnostic quadrature error.
 muh=f(mu);gradmu=inv(1j*k*muh);lapmu=inv(-K2*muh);mask_grad_error=float(np.sqrt(avg(np.sum((gradmu-gradmu_analytic)**2,axis=0))));mask_lap_error=float(np.sqrt(avg((lapmu-lapmu_analytic)**2)))
 mut=der*(-np.sum(vc[:,None,None,None]*n,axis=0)/rho-s*rhop/rho)
 mcore=mut+np.sum(u*gradmu,axis=0)
 M=np.stack([mu,1-mu]);Mt=np.stack([mut,-mut]);Dm=np.stack([mcore,-mcore]);Gr=np.stack([gradmu,-gradmu]);Lm=np.stack([lapmu,-lapmu])
 qh=f(M*q);H=inv(symb[None]*qh[:,None,None]);p=inv(qh*iq).sum(0);fp=inv(-1j*k*f(q)*iq)
 fv=gp.real(-nu*g.q*a);res=ut+mv(A,u)-fp-fv;rh=f(res);Ar=inv(1j*rh[:,None]*k);wr=inv(1j*cross(k,rh))
 LapS=sym(gp.gradient(-g.q*a));Lapw=gp.real(-g.q*gp.curl(a))
 trS3=np.einsum('ij...,jk...,ki...->...',S,S,S)
 N=-2*trS3-1.5*P+nu*(2*np.sum(S*LapS,axis=(0,1))-np.sum(w*Lapw,axis=0))+2*np.sum(S*sym(Ar),axis=(0,1))-np.sum(w*wr,axis=0)
 gradq=inv(1j*k*f(q));advq=np.sum(u*gradq,axis=0);SH=np.einsum('ij...,bij...->b...',S,H)
 # ∂t q_A = transport + N + moving-mask + pressure-mediated core+environment.
 terms=np.stack([-M*advq-q*np.sum(Gr*u,axis=1), M*N,q*Dm,-2*M*SH[0],-2*M*SH[1]],axis=1)
 qdot=M*qt+Mt*q;err=np.max(abs(terms.sum(1)-qdot))
 termh=f(terms);directh=f(qdot)
 # Exact discrete Fourier pairing: pressure response to source q_A on receiving χ_C.
 W=w[:,None]*w[None,:];Wt=wt[:,None]*w[None,:]+w[:,None]*wt[None,:]
 rec=f(M[:,None,None]*W);rect=f(Mt[:,None,None]*W+M[:,None,None]*Wt)
 def pair(rec,h):
  # output receiver × source × (optional channels) × i × j
  return -np.einsum('rijxyz,ijxyz,s...xyz,xyz->rs...ij',rec.conj(),symb,h,weight,optimize=True).real
 Rmat=pair(rec,qh);source=pair(rec,termh);receiver=pair(rect,qh);direct=pair(rec,directh)+receiver
 Rerr=np.max(abs(direct-(source.sum(2)+receiver)))
 e=np.sum(u*u,axis=0)/2;zz=np.sum(w*w,axis=0)/2
 energy=np.array([avg(M*e),avg(Mt*e+M*np.sum(u*ut,axis=0))]).T
 eb=np.stack([avg(Dm*e),avg(p*np.sum(Gr*u,axis=1)),nu*avg(Lm*e),-nu*avg(M*np.sum(A*A,axis=(0,1))),avg(M*np.sum(u*res,axis=0))],axis=1)
 enst=np.array([avg(M*zz),avg(Mt*zz+M*np.sum(w*wt,axis=0))]).T
 zb=np.stack([avg(Dm*zz),avg(M*P),nu*avg(Lm*zz),-nu*avg(M*np.sum(B*B,axis=(0,1))),avg(M*np.sum(w*wr,axis=0))],axis=1)
 # independent complete pressure contraction, trace and source split
 Htot=inv(symb*f(q));direct_total=-avg(W*Htot);power=np.sum(Rmat);diagonal_power=np.trace(Rmat.sum((0,1)))
 row=dict(t=t,Z=float(z),rho=float(rho),rhop=float(rhop),marker=marker.tolist(),
   qdot_error=float(err),Rdot_error=float(Rerr),Rsum_error=float(np.max(abs(direct_total-Rmat.sum((0,1))))),
   pressure_trace_error=float(np.max(abs(np.trace(Htot,axis1=0,axis2=1)+q))),
   qsplit_error=float(np.max(abs(q-(qs-qr)))),residual_norm=float(np.sqrt(avg(np.sum(res*res,axis=0)))),
   energy=energy.tolist(),energy_terms=eb.tolist(),energy_error=float(np.max(abs(energy[:,1]-eb.sum(1)))),
   enstrophy=enst.tolist(),enstrophy_terms=zb.tolist(),enstrophy_error=float(np.max(abs(enst[:,1]-zb.sum(1)))),
   R=Rmat.tolist(),R_source_dot=source.tolist(),R_receiver_dot=receiver.tolist(),R_direct_dot=direct.tolist(),
   mask_grad_error=mask_grad_error,mask_lap_error=mask_lap_error,pressure_total=float(power),diagonal_only_pressure=float(diagonal_power),q_means=avg(M*q).tolist(),m_sum=float(np.max(abs(Dm.sum(0)))))
 if min(abs(t-x) for x in (0.,2.32,4.68))<1e-10:
  # Objective tensor pressure response = -sym(omega ⊗ H omega); trace equals sum of componentwise ledger.
  def obj(rh,sh):
   b=-np.einsum('rikxyz,jkxyz,s...xyz,xyz->rs...ij',rh.conj(),symb,sh,weight,optimize=True).real
   return (b+b.swapaxes(-1,-2))/2
  ob=obj(rec,qh);osd=obj(rec,termh);ord=obj(rect,qh);od=obj(rec,directh)+ord
  row['objective']={'R':ob.tolist(),'R_source_dot':osd.tolist(),'R_receiver_dot':ord.tolist(),'R_direct_dot':od.tolist(),'full_trace_error':float(np.max(abs(np.trace(ob,axis1=-2,axis2=-1)-Rmat.sum((-1,-2))))),'source_trace_error':float(np.max(abs(np.trace(osd,axis1=-2,axis2=-1)-source.sum((-1,-2))))),'derivative_error':float(np.max(abs(od-osd.sum(2)-ord)))}
  phihat=np.sum(symb[None]*rec,axis=(1,2))
  phi=inv(phihat);dphi=inv(1j*k[None]*phihat[:,None])
  gpB=inv(1j*k[None]*qh[:,None]*iq);Ap=np.array([mv(A,v) for v in gpB])
  fb=[]
  for ir,ia,ib in [(0,1,0),(1,0,1)]:
   direct=float(np.sum(source[ir,ia,3+ib]))
   interface=float(-2*avg(phi[ir]*np.sum(Ap[ib]*Gr[ia],axis=0)))
   sensitivity=float(-2*avg(M[ia]*np.sum(Ap[ib]*dphi[ir],axis=0)))
   gradprod=inv(1j*k*f(M[ia]*phi[ir]))
   flux=float(-2*avg(np.sum(Ap[ib]*gradprod,axis=0)))
   fb.append(dict(receiver=ir,source_zone=ia,pressure_origin=ib,direct=direct,interface=interface,sensitivity=sensitivity,full_flux=flux,flux_error=direct-flux,product_rule_error=flux-interface-sensitivity))
  row['feedback_flux']=fb
 return row,qh,termh,rec,symb,weight
def run(N,dt,T,nu,eps,out,stride):
 g=Mesh(N,np.sqrt([3.,2.,6.]));X,Y,Z=g.phase;a=g.project(g.hat(np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X+4*np.sin(Y))])));a[:,g.q==0]=0
 z0=.5*np.sum(g.weight*g.q*np.sum(abs(a)**2,axis=0));marker=np.array([0.,0.,np.pi])/g.lens;rows=[];last=None;integral=None;old=None;path=None
 keynodes={round(t/dt) for t in (0,1.52,2.06,T0,3.88,T1,4.8) if t<=T}
 i0=round(T0/dt);i1=round(T1/dt)
 for i in range(round(T/dt)+1):
  R=Stage(g,a,nu).R;v=g.point(a,marker[:,None])[:,0]
  take=i in keynodes or (i0<=i<=i1 and (i-i0)%stride==0)
  if take:
   row,qh,termh,rec,symb,weight=audit(g,a,R,marker,v,nu,z0,i*dt);rows.append(row)
   if i==i0:old=qh.copy();integral=np.zeros_like(termh);last=(i,termh.copy())
   elif i0<i<=i1 and last is not None:
    integral+=(i-last[0])*dt*(termh+last[1])/2;last=(i,termh.copy())
   if i==i1 and integral is not None:
    def pair(src):return -np.einsum('rijxyz,ijxyz,s...xyz,xyz->rs...ij',rec.conj(),symb,src,weight,optimize=True).real
    oldR=pair(old);intR=pair(integral);actual=pair(qh);defect=qh-old-integral.sum(1)
    path=dict(start=T0,end=T1,method='Eulerian source-rate path integral; not counterfactual or transported attribution',
      old=oldR.tolist(),integrated=intR.tolist(),actual=actual.tolist(),defect=pair(defect).tolist(),
      qhat_defect_relative=float(np.linalg.norm(defect)/max(np.linalg.norm(qh),1e-300)),
      pressure_defect=float(np.max(abs(actual-oldR-intR.sum(2)))))
   Path(out).write_text(json.dumps(dict(N=N,dt=dt,T=T,nu=nu,eps=eps,stride=stride,names=NAMES,rows=rows,path=path),separators=(',',':'),allow_nan=False))
   if i in keynodes:print(N,dt,i*dt,'Z',row['Z'],'Pfeedback C→E→C',np.sum(np.array(row['R_source_dot'])[0,1,3]),'E→C→E',np.sum(np.array(row['R_source_dot'])[1,0,4]),'qerr',row['qdot_error'],'Rerr',row['Rdot_error'],'energy',row['energy_error'],flush=True)
  if i==round(T/dt):break
  b0=a+dt*R/2;p2=marker+dt*v/2;b=Stage(g,b0,nu).R;v2=g.point(b0,p2[:,None])[:,0]
  c0=a+dt*b/2;p3=marker+dt*v2/2;c=Stage(g,c0,nu).R;v3=g.point(c0,p3[:,None])[:,0]
  d0=a+dt*c;p4=marker+dt*v3;d=Stage(g,d0,nu).R;v4=g.point(d0,p4[:,None])[:,0]
  a=g.project(a+dt*(R+2*b+2*c+d)/6);marker=(marker+dt*(v+2*v2+2*v3+v4)/6)%g.period
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs=3,default=[12,128,12]);p.add_argument('--dt',type=float,default=.02);p.add_argument('--T',type=float,default=4.8);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--stride',type=int,default=4);p.add_argument('--out',required=True);a=p.parse_args();run(a.N,a.dt,a.T,a.nu,a.eps,a.out,a.stride)
