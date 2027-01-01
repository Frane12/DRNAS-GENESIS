"""One native 3DNS path, pressure Hessian partitioned by physical source distance.
The same Hessian is reconstructed at a moving peak and a fixed material label.
Periodic domain: trace of each neutralized far contribution is its mean source."""
import os,sys,json,argparse
for e in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[e]='1'
import numpy as np
from scipy import fft
from pathlib import Path
REPO=Path(os.environ.get('DRNAS_REPO','/tmp/root_reciprocal'))
sys.path.insert(0,str(REPO/'runtime/core/integration'))
from fluid3d.simultaneous.flow import Mesh,Stage,sym
RADII=np.array([.15,.30,.60])
QUAD=np.array([int(x) for x in os.environ.get("DRNAS_QUAD_MIN","65,129,49").split(",")]);assert QUAD.shape==(3,) and np.all(QUAD%2==1)
def reconstruct(g,a,x,wvec,qs,qr,gp,k,q,xx):
 # periodic Euclidean physical distance in the orthogonal frame
 dx=xx-x[:,None,None,None];dx-=g.period[:,None,None,None]*np.rint(dx/g.period[:,None,None,None])
 r=np.sqrt(np.sum(dx*dx,0))
 near=[]
 for R in RADII:
  z=np.clip((r-R)/R,0,1)
  # C^2 quintic smooth cutoff, exactly 1 inside R, 0 outside 2R
  near.append(1-10*z**3+15*z**4-6*z**5)
 masks=np.array([near[0],near[1]-near[0],near[2]-near[1],1-near[2]])
 werr=float(np.max(abs(masks.sum(0)-1)));assert werr<1e-14 and masks.min()>-1e-12
 K=np.sqrt(q);iq=np.divide(1.,q,out=np.zeros_like(q),where=q>0)
 # Odd padded shape: all positive kz modes have partners, kz=0 only once.
 weight=np.ones(q.shape);weight[:,:,1:]=2
 expo=np.exp(1j*np.einsum('i...,i->...',k,x))*weight
 symbol=-k[:,None]*k[None,:]*iq
 def H(source):
  h=fft.rfftn(source,axes=(-3,-2,-1),norm='forward')
  return np.sum(symbol*(h*expo).real,axis=(-3,-2,-1))
 def val(M):
  P=float(-wvec@M@wvec);trace=float(np.trace(M));iso=-float(wvec@wvec)*trace/3
  return dict(H=M.tolist(),P=P,trace=trace,iso=iso,dev=P-iso)
 full=H(qs-qr);hs=[];errs=[]
 Apoint=g.point((1j*a[:,None,:]*g.k[None,:,:]).reshape(9,-1),x[:,None])[:,0].reshape(3,3)
 trace_direct=-float(np.trace(Apoint@Apoint))
 for i,W in enumerate(masks):
  sd=H(W*qs);sr=H(-W*qr);direct=H(W*(qs-qr));errs.append(float(np.max(abs(sd+sr-direct))))
  z=dict(radius_band=i,source_means=[float(np.mean(W*qs)),float(-np.mean(W*qr))],D=val(sd),R=val(sr),total=val(direct));hs.append(z)
 return dict(x=x.tolist(),omega=wvec.tolist(),omega2=float(wvec@wvec),full=val(full),bands=hs,
   closure=float(np.max(abs(full-sum(np.array(z['total']['H']) for z in hs)))),
   branch_error=max(errs),partition=werr,full_trace_error=float(abs(np.trace(full)-trace_direct)))
def audit(g,a,marker,t,nu):
 global RADII
 gp=Mesh(np.maximum(4*g.K+3,QUAD),g.lens,limit=g.K)
 A=gp.gradient(a);S=sym(A);w=gp.real(gp.curl(a));qs=np.sum(S*S,axis=(0,1));qr=np.sum(w*w,axis=0)/2;xx=gp.phase/g.lens[:,None,None,None]
 idx=np.unravel_index(np.argmax(np.sum(w*w,axis=0)),w.shape[1:]);x=xx[(slice(None),)+idx];wv=w[(slice(None),)+idx]
 mw=g.point(g.curl(a),marker[:,None])[:,0]
 freq=[np.fft.fftfreq(n,1/n) for n in gp.shape];freq[-1]=np.fft.rfftfreq(gp.shape[-1],1/gp.shape[-1]);k=np.array(np.meshgrid(*freq,indexing='ij'))*g.lens[:,None,None,None];q=np.sum(k*k,0)
 z=float(np.sum(g.weight*g.q*np.sum(abs(a)**2,axis=0))/2);tail=float(np.sum(g.weight[g.edge]*g.q[g.edge]*np.sum(abs(a[:,g.edge])**2,axis=0))/(2*z))
 pk=reconstruct(g,a,x,wv,qs,qr,gp,k,q,xx) if os.environ.get('DRNAS_MARKER_ONLY')!='1' else {'x':x.tolist(),'omega2':float(wv@wv),'pressure_not_sampled':True}
 mat=reconstruct(g,a,marker,mw,qs,qr,gp,k,q,xx)
 v=g.point(a,marker[:,None])[:,0]
 G=1j*a[:,None,:]*g.k[None,:,:]
 A=g.point(G.reshape(9,-1),marker[:,None])[:,0].reshape(3,3)
 S=sym(A); w=mw
 At=g.point((1j*Stage(g,a,nu).R[:,None,:]*g.k[None,:,:]).reshape(9,-1),marker[:,None])[:,0].reshape(3,3)
 Ad=g.point((G*(1j*(v@g.k))).reshape(9,-1),marker[:,None])[:,0].reshape(3,3)
 VA=g.point((-nu*g.q*G).reshape(9,-1),marker[:,None])[:,0].reshape(3,3)
 H=np.array(mat['full']['H']); DA=At+Ad; EA=DA+A@A+H-VA
 cur=lambda B:np.array([B[2,1]-B[1,2],B[0,2]-B[2,0],B[1,0]-B[0,1]])
 Dw=cur(DA); visc=2*cur(VA)@S@w+w@sym(VA)@w
 proj=2*cur(EA)@S@w+w@sym(EA)@w
 geom=float((S@w)@(S@w)); actual=float(2*Dw@S@w+w@sym(DA)@w)
 P=float(w@S@w); qloc=float(np.trace(A@A)); m=float(w@w); mdot=float(2*w@Dw); qdot=float(2*np.trace(A@DA))
 b=dict(P=P,q=qloc,omega2=m,D_P=actual,geometry=geom,pressure=mat['full']['P'],viscosity=float(visc),projection=float(proj),closure=float(actual-geom-mat['full']['P']-visc-proj),projection_gradient=float(np.linalg.norm(EA)),A=A.tolist(),grad_material=DA.tolist(),VA=VA.tolist(),EA=EA.tolist(),
     qdot=qdot,q_cubic=float(-2*np.trace(S@S@S)),q_P=-1.5*P,q_pressure=float(-2*np.sum(S*H)),q_visc=float(2*np.trace(A@VA)),q_proj=float(2*np.trace(A@EA)),mdot=mdot,m_P=2*P,m_visc=float(2*w@cur(VA)),m_proj=float(2*w@cur(EA)),iso=m*qloc/3,iso_dot=(mdot*qloc+m*qdot)/3,iso_dot_m=mdot*qloc/3,iso_dot_q=m*qdot/3)
 widths={}
 if abs(t-4.68)<1e-10:
  old=RADII.copy()
  for fac in [.75,1.25]:
   RADII=old*fac;widths[str(fac)]=reconstruct(g,a,marker,mw,qs,qr,gp,k,q,xx)
  RADII=old
 return dict(t=t,Z=z,tail=tail,peak=pk,material=mat,budget=b,widths=widths)
def run(N,dt,T,nu,eps,out):
 g=Mesh(N,np.sqrt([3.,2.,6.]));X,Y,Z=g.phase;a=g.project(g.hat(np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X+4*np.sin(Y))])));a[:,g.q==0]=0
 marker=np.array([0.,0.,np.pi])/g.lens
 wanted={round(t/dt) for t in [float(t) for t in os.environ.get("DRNAS_AUDIT_TIMES","0,2.06,2.32,4.68").split(",")] if t<=T};rows=[]
 for i in range(round(T/dt)+1):
  R=Stage(g,a,nu).R;v=g.point(a,marker[:,None])[:,0]
  if i in wanted:
   x=audit(g,a,marker,i*dt,nu);rows.append(x);Path(out).write_text(json.dumps(dict(N=N,dt=dt,T=T,nu=nu,eps=eps,radii=RADII.tolist(),initial_marker_phase=[0,0,float(np.pi)],quadrature_min=QUAD.tolist(),rows=rows),separators=(',',':'),allow_nan=False))
   print(N,i*dt,'Z',x['Z'],'P',x['budget']['P'],'D_P',x['budget']['D_P'],'q',x['budget']['q'],'iso_dot',x['budget']['iso_dot'],'tail',x['tail'],flush=True)
  if i==round(T/dt):break
  b0=a+dt*R/2;p2=marker+dt*v/2;b=Stage(g,b0,nu).R;v2=g.point(b0,p2[:,None])[:,0]
  c0=a+dt*b/2;p3=marker+dt*v2/2;c=Stage(g,c0,nu).R;v3=g.point(c0,p3[:,None])[:,0]
  d0=a+dt*c;p4=marker+dt*v3;d=Stage(g,d0,nu).R;v4=g.point(d0,p4[:,None])[:,0]
  a=g.project(a+dt*(R+2*b+2*c+d)/6);marker=(marker+dt*(v+2*v2+2*v3+v4)/6)%g.period
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs=3,default=[12,128,12]);p.add_argument('--dt',type=float,default=.02);p.add_argument('--T',type=float,default=4.8);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--out',required=True);a=p.parse_args();run(a.N,a.dt,a.T,a.nu,a.eps,a.out)
