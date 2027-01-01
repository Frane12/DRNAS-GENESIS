"""One native 3DNS path; passive scalar return h is driven, not fed into u.
h birth before/after first recross, then transported without reset. Same RK4
substates. The Eulerian no-transport record is a separate attribution.
Periodic Galerkin test, not R3 certificate."""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[name]='1'
import numpy as np
from scipy import fft
import argparse,json,time
from pathlib import Path
import sys
def integration_root():
 explicit=os.environ.get('DRNAS_INTEGRATION')
 if explicit:return explicit
 if os.environ.get('DRNAS_REPO'):return str(Path(os.environ['DRNAS_REPO'])/'runtime/core/integration')
 p=Path(__file__).resolve().parent
 for q in (p,*p.parents):
  if (q/'runtime/core/integration/fluid3d/simultaneous/flow.py').is_file():return str(q/'runtime/core/integration')
 return str(p)
sys.path.insert(0,integration_root())
from fluid3d.simultaneous.flow import Mesh,Stage,sym,cross
AX=(-3,-2,-1)
T0=2.32; T1=4.68
class Diagnostic:
 def __init__(self,g,nu,z0,pad,hm):
  self.g=g;self.nu=nu;self.z0=z0
  shape=pad*g.K+3
  self.gp=Mesh(shape,g.lens,limit=g.K);self.gh=Mesh(shape,g.lens,limit=hm*g.K)
  self.shape=tuple(shape);self.x=self.gp.phase/g.lens[:,None,None,None]
  kk=[np.fft.fftfreq(int(n),1/int(n)) for n in shape];kk[-1]=np.fft.rfftfreq(int(shape[-1]),1/int(shape[-1]))
  self.k=np.array(np.meshgrid(*kk,indexing='ij'))*g.lens[:,None,None,None]
  q=np.sum(self.k*self.k,0);self.invq=np.divide(1.,q,out=np.zeros_like(q),where=q>0)
  c=self.gh.k;self.hs=-c[:,None]*c[None,:]*self.gh.invq
 def f(self,x): return fft.rfftn(x,axes=AX,norm='forward')
 def inv(self,x): return fft.irfftn(x,s=self.shape,axes=AX,norm='forward')
 def stage(self,s,x,h,birth,t,diag=False):
  g=self.g;gp=self.gp;gh=self.gh;u=gp.real(s.a);A=gp.gradient(s.a);S=sym(A)
  q=np.einsum('ij...,ji...->...',A,A)
  Z=.5*np.sum(g.weight*g.q*np.sum(abs(s.a)**2,axis=0))
  rho=.2+.4*self.z0/(self.z0+Z)
  dx=self.x-x[:,None,None,None];dx-=g.period[:,None,None,None]*np.rint(dx/g.period[:,None,None,None])
  r=np.sqrt(np.sum(dx*dx,0));y=np.clip(r/rho-1,0,1);mu=1-10*y**3+15*y**4-6*y**5
  cqh=self.f(mu*q);SH=np.zeros(self.shape)
  for i in range(3):
   for j in range(i,3):
    H=self.inv(-self.k[i]*self.k[j]*self.invq*cqh)
    SH+=(1 if i==j else 2)*S[i,j]*H
  f=-2*(1-mu)*SH;fh=gh.hat(f);src=np.zeros_like(h);src[birth]=fh
  # two independent birth groups plus the untransported Eulerian comparator
  src[2]=fh
  adv=np.zeros_like(h)
  # divergence form, q includes exact zero mode; product is dealiased for hm<=2,pad>=5
  for i in (0,1):
   if np.any(h[i]):
    hh=gh.real(h[i]);adv[i]=-1j*np.sum(gh.k*gh.hat(u*hh),0)
  dh=src+adv;dh[:2]-=self.nu*gh.q*h[:2]
  # independent rates of passive scalar L2 and mean
  inner=lambda a,b: np.sum(gh.weight*np.real(a.conj()*b),axis=-1)
  hn=h[0]+h[1];ff=src[0]+src[1];ad=adv[0]+adv[1]
  rates=np.array([inner(hn,ff),-self.nu*np.sum(gh.weight*gh.q*abs(hn)**2),inner(hn,ad),fh[0].real])
  if not diag:return dh,rates,None
  # the marker and all signed components of actual directional pressure
  v=g.point(s.a,x[:,None])[:,0];G=1j*s.a[:,None]*g.k
  a=g.point(G.reshape(9,-1),x[:,None])[:,0].reshape(3,3)
  da=g.point((1j*s.R[:,None]*g.k+G*(1j*(v@g.k))).reshape(9,-1),x[:,None])[:,0].reshape(3,3)
  curl=lambda B:np.array([B[2,1]-B[1,2],B[0,2]-B[2,0],B[1,0]-B[0,1]])
  w=curl(a);dw=curl(da);m=float(w@w);ss=sym(a);P=float(w@ss@w);qm=float(np.trace(a@a))
  wnu=g.point(-self.nu*g.q*g.curl(s.a),x[:,None])[:,0]
  J=np.cross(w,dw);Js=np.cross(w,ss@w);Jv=np.cross(w,wnu);Jr=J-Js-Jv
  # actual full q environment resolved in scalar cutoff; no second receiver mask in h
  env=gh.hat((1-mu)*q)
  sources=np.stack([h[0],h[1],hn,h[2],env])
  dhs=np.stack([dh[0],dh[1],dh[0]+dh[1],dh[2]])
  def hpoint(hh):
   return gh.point((self.hs*hh).reshape(9,-1),x[:,None])[:,0].reshape(3,3)
  hs=np.stack([hpoint(hh) for hh in sources])
  dks=np.stack([hpoint(d+1j*(v@gh.k)*hh) for hh,d in zip(sources,dhs)])
  gparts=-w[:,None]*hs*w[None,:];gg=gparts.sum((1,2));gsrc=-np.einsum('i,aij,j->a',w,dks,w)
  gamp=2*(w@dw)*gg[:4]/m if m else np.zeros(4)
  def rot(j):return -2*np.array([j@np.cross(w,K@w) for K in hs[:4]])/m if m else np.zeros(4)
  grot=rot(J);gs=rot(Js);gv=rot(Jv);gr=rot(Jr)
  gdot=-2*np.einsum('i,aij,j->a',dw,hs[:4],w)+gsrc
  # discrete zone response from same source coefficients, all nine components
  wg=gp.real(s.w);zone=np.zeros((5,3,3))
  for i in range(3):
   for j in range(i,3):
    hh=gh.real(self.hs[i,j]*sources)
    val=-np.mean(hh*(mu*wg[i]*wg[j]),axis=AX)
    zone[:,i,j]=zone[:,j,i]=val
  edge=np.any(abs(gh.modes)>=.8*gh.K[:,None],axis=0)
  tail=float(np.sum(gh.weight[edge]*abs(hn[edge])**2)/max(np.sum(gh.weight*abs(hn)**2),1e-300))
  source_tail=float(np.sum(gh.weight[edge]*abs(fh[edge])**2)/max(np.sum(gh.weight*abs(fh)**2),1e-300))
  total_norm=float(np.sum(gh.weight*abs(hn)**2)/2)
  row=dict(t=t,Z=float(Z),P=P,q=qm,m=m,marker=x.tolist(),
    J=J.tolist(),Jstretch=Js.tolist(),Jvisc=Jv.tolist(),Jprojection=Jr.tolist(),
    G=gg.tolist(),Gcomponents=gparts.tolist(),zone=zone.sum((1,2)).tolist(),zone_components=zone.tolist(),
    Gdot=gdot.tolist(),Gsource=gsrc.tolist(),Gamplitude=gamp.tolist(),Grotation=grot.tolist(),
    Grot_stretch=gs.tolist(),Grot_visc=gv.tolist(),Grot_projection=gr.tolist(),
    rotation_closure=float(max(abs(grot-gs-gv-gr))),derivative_closure=float(max(abs(gdot-gsrc-gamp-grot))),
    norm=total_norm,old_norm=float(np.sum(gh.weight*abs(h[0])**2)/2),new_norm=float(np.sum(gh.weight*abs(h[1])**2)/2),old_new_cross=float(inner(h[0],h[1])),Hessians=hs.tolist(),mean=float(hn[0].real),rates=rates.tolist(),tail=tail,source_tail=source_tail)
  return dh,rates,row

def run(N,dt,T,nu,eps,pad,hm,out,sample,late_dt=None,late_from=8.4,checkpoint=None):
 g=Mesh(N,np.sqrt([3.,2.,6.]));X,Y,Z=g.phase;a=g.project(g.hat(np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X+4*np.sin(Y))])));a[:,g.q==0]=0
 z0=.5*np.sum(g.weight*g.q*np.sum(abs(a)**2,axis=0));x=np.array([0.,0.,np.pi])/g.lens
 diag=Diagnostic(g,nu,z0,pad,hm);h=np.zeros((3,diag.gh.q.size),complex);integ=np.zeros(4);rows=[];start=time.time()
 base_dt=dt
 switch=min(T,late_from) if late_dt else T
 if abs(round(switch/base_dt)*base_dt-switch)>1e-10:raise ValueError('late switch must be native base dt node')
 times=list(np.linspace(0,switch,round(switch/base_dt)+1))
 if switch<T:
  if abs(round((T-switch)/late_dt)*late_dt-(T-switch))>1e-10:raise ValueError('late dt must hit endpoint')
  times+=list(np.linspace(switch,T,round((T-switch)/late_dt)+1)[1:])
 idxT=len(times)-1
 for z in (T0,T1):
  if z<=T and min(abs(np.array(times)-z))>1e-10:raise ValueError('time grid must hit both birth boundaries')
 key=[t for t in (2.32,4.68,6.36,6.4,6.5,7,8,8.5,8.7,8.8) if t<=T]

 def save():Path(out).write_text(json.dumps(dict(N=N,dt=base_dt,late_dt=late_dt,late_from=late_from if late_dt else None,T=T,nu=nu,eps=eps,pad=pad,hm=hm,sample=sample,rows=rows,elapsed=time.time()-start),separators=(',',':'),allow_nan=False))
 for i in range(idxT+1):
  t=times[i];dt=(times[i+1]-t) if i<idxT else base_dt;s=Stage(g,a,nu);v=g.point(a,x[:,None])[:,0]
  active=t>=T0-1e-10;atkey=any(abs(t-k)<1e-10 for k in key);rel=(t-T0)/(base_dt*sample)
  take=active and (atkey or abs(rel-round(rel))<1e-9 or i==idxT)
  if active:
   birth=int(t>=T1-1e-10)
   hh1,r1,row=diag.stage(s,x,h,birth,t,take)
   if take:
    row['scalar_energy_defect']=row['norm']-float(integ[:3].sum())
    row['scalar_mean_defect']=row['mean']-float(integ[3]);row['integrated_rates']=integ.tolist()
    relative=abs(row['scalar_energy_defect'])/max(row['norm'],1e-300)
    row['scalar_budget_relative']=relative;row['status_hint']='FAIL' if relative>.02 or row['tail']>.95 else ('REFINE' if row['tail']>.01 else 'scalar_control_only');rows.append(row)
    if atkey or i==idxT:
     print(N,pad,hm,dt,round(t,4),'P',row['P'],'q',row['q'],'Z',row['Z'],'G',row['G'],'zone',row['zone'],'tail',row['tail'],'energy defect',row['scalar_energy_defect'],'elapsed',round(time.time()-start,1),flush=True);save()
  if checkpoint and atkey:np.savez_compressed(checkpoint,a=a,x=x,h=h,integ=integ,t=t)
  if i==idxT:break
  a2=a+dt*s.R/2;x2=x+dt*v/2;s2=Stage(g,a2,nu);v2=g.point(a2,x2[:,None])[:,0]
  a3=a+dt*s2.R/2;x3=x+dt*v2/2;s3=Stage(g,a3,nu);v3=g.point(a3,x3[:,None])[:,0]
  a4=a+dt*s3.R;x4=x+dt*v3;s4=Stage(g,a4,nu);v4=g.point(a4,x4[:,None])[:,0]
  if active:
   hh2,r2,_=diag.stage(s2,x2,h+dt*hh1/2,birth,t+dt/2)
   hh3,r3,_=diag.stage(s3,x3,h+dt*hh2/2,birth,t+dt/2)
   hh4,r4,_=diag.stage(s4,x4,h+dt*hh3,birth,t+dt)
   h+=dt*(hh1+2*hh2+2*hh3+hh4)/6;integ+=dt*(r1+2*r2+2*r3+r4)/6
  a=g.project(a+dt*(s.R+2*s2.R+2*s3.R+s4.R)/6)
  x=(x+dt*(v+2*v2+2*v3+v4)/6)%g.period
 save()
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',nargs=3,type=int,required=True);p.add_argument('--dt',type=float,default=.02);p.add_argument('--T',type=float,default=8.8);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--pad',type=int,default=5);p.add_argument('--hm',type=int,default=1);p.add_argument('--sample',type=int,default=4);p.add_argument('--out',required=True);p.add_argument('--late-dt',type=float);p.add_argument('--late-from',type=float,default=8.4);p.add_argument('--checkpoint');args=p.parse_args();run(**vars(args))
