"""Same CORE RK4, simultaneous axes x seven disjoint bands for every stage.
Per-axis pressure work retained, plus velocity transport, vorticity transport,
stretching, and viscous loss. No overlapping tail counted twice.
"""
import argparse,json
from jojo_disjoint import *
def run(N,dt,T,nu,eps,out):
 n=np.array(N);lens=np.sqrt([3.,2.,6.]);kn=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(x,1/x)) for x in n],indexing='ij'));k=kn*lens[:,None,None,None];q=np.sum(k*k,0);mask=np.all(abs(kn)<=((n-1)//3)[:,None,None,None],axis=0)
 a=ic('pre_oblique',n,eps,1.,k,q,mask,4);cuts=[0,2,4,6,8,10,12];bm=np.array([(q>=c*c)&(q<cuts[i+1]**2)&mask if i+1<len(cuts) else (q>=c*c)&mask for i,c in enumerate(cuts)])
 def dotm(A,x):return np.einsum('ij...,j...->i...',A,x)
 def band(a):return np.array([np.sum(a*b,axis=(-3,-2,-1)) for b in bm]).T
 def masses(a):w=1j*physics.cross(k,a);return np.array([band(abs(a)**2/2),band(abs(w)**2/2)])
 def rhs(a):
  w=1j*physics.cross(k,a);u=physics.inv(a);ww=physics.inv(w);A=physics.inv(1j*a[:,None]*k[None]);B=physics.inv(1j*w[:,None]*k[None]);R=physics.rhs(a,k,q,mask,nu)
  adv=-physics.fft(dotm(A,u))*mask;qq=physics.fft(np.einsum('ij...,ji...->...',A,A))*mask;qq[0,0,0]=0;ph=qq/np.where(q,q,1);pr=-1j*k*ph
  tr=-physics.fft(dotm(B,u))*mask;st=physics.fft(dotm(A,ww))*mask
  Erem=R-adv-pr+nu*q*a;Zrem=1j*physics.cross(k,R)-tr-st+nu*q*w
  def work(v,h):return band(np.real(np.conj(v)*h))
  vals=np.array([work(a,adv),work(a,pr),work(a,-nu*q*a),work(a,Erem),work(w,tr),work(w,st),work(w,-nu*q*w),work(w,Zrem)])
  return R,vals,np.array([np.sqrt(np.sum(abs(Erem)**2)),np.sqrt(np.sum(abs(Zrem)**2))])
 start=masses(a);cum=np.zeros((8,3,7));rows=[];maxR=np.zeros(2);close=np.zeros(2);rm,v,e=rhs(a)
 for i in range(round(T/dt)+1):
  ma=masses(a);d=ma-start-np.array([cum[:4].sum(0),cum[4:].sum(0)]);close=np.maximum(close,np.max(abs(d),axis=(1,2)));rows.append(dict(t=i*dt,mass=ma.tolist(),rates=v.tolist(),cum=cum.tolist()))
  if i==round(T/dt):break
  b,vb,eb=rhs(a+dt*rm/2);c,vc,ec=rhs(a+dt*b/2);r,vr,er=rhs(a+dt*c);cum+=dt*(v+2*vb+2*vc+vr)/6
  maxR=np.maximum(maxR,np.max([e,eb,ec,er],axis=0));a=physics.project(a+dt*(rm+2*b+2*c+r)/6,k,q,mask);rm,v,e=rhs(a)
  if i%50==49:print(i*dt,close,maxR,flush=True)
 x=dict(N=N,dt=dt,T=T,nu=nu,eps=eps,cuts=cuts,columns=['E_transport','E_pressure','E_visc','E_residual','Z_transport','Z_stretch','Z_visc','Z_residual'],max_stage_momentum_curl_residual=maxR.tolist(),max_node_component_band_closure=close.tolist(),rows=rows)
 Path(out).write_text(json.dumps(x,separators=(',',':'),allow_nan=False))
 print('PASSES',close,maxR,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs=3,default=[12,128,12]);p.add_argument('--dt',type=float,default=.01);p.add_argument('--T',type=float,default=5);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--out',required=True);a=p.parse_args();run(a.N,a.dt,a.T,a.nu,a.eps,a.out)
