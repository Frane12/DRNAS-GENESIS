"""Independent native marker replay: actual second material derivative,
full quadratic pressure, viscosity and explicit projection defect. Does not
modify the fluid path. Companion to transported_return.py."""
import os
for e in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[e]='1'
import numpy as np
from pathlib import Path
import json,argparse,time,sys
def integration_root():
 explicit=os.environ.get('DRNAS_INTEGRATION')
 if explicit:return explicit
 if os.environ.get('DRNAS_REPO'):return str(Path(os.environ['DRNAS_REPO'])/'runtime/core/integration')
 p=Path(__file__).resolve().parent
 for q in (p,*p.parents):
  if (q/'runtime/core/integration/fluid3d/simultaneous/flow.py').is_file():return str(q/'runtime/core/integration')
 return str(p)
sys.path.insert(0,integration_root())
from fluid3d.simultaneous.flow import Mesh,Stage,sym
def audit(g,gp,g2,s,x,v,t):
 pt=lambda f:g.point(f,x[:,None])[:,0]
 k=g.k;w0=s.w;wt0=g.curl(s.R);wtt0=g.curl(s.tangent)
 w=pt(w0);A=pt((1j*s.a[:,None]*k).reshape(9,-1)).reshape(3,3);S=sym(A)
 u1=pt(s.R)+A@v
 gradw=pt((1j*w0[:,None]*k).reshape(9,-1)).reshape(3,3)
 dw=pt(wt0+1j*(v@k)*w0)
 ddw=pt(wtt0+2j*(v@k)*wt0+(-(v@k)**2+1j*(u1@k))*w0)
 lapw=pt(-g.q*w0);dLapw=pt(-g.q*(wt0+1j*(v@k)*w0))
 lapS=sym(pt((-g.q*1j*s.a[:,None]*k).reshape(9,-1)).reshape(3,3))
 V=s.nu*(lapS@w+S@lapw+dLapw)
 AA=gp.gradient(s.a);q=np.einsum('ij...,ji...->...',AA,AA);qh=g2.hat(q)
 H=g2.point((-g2.k[:,None]*g2.k*g2.invq*qh).reshape(9,-1),x[:,None])[:,0].reshape(3,3)
 residual=ddw+H@w-V
 J=np.cross(w,dw);DJ=np.cross(w,ddw)
 jp=-np.cross(w,H@w);jv=np.cross(w,V);jr=np.cross(w,residual)
 scores=2*np.array([J@jp,J@jv,J@jr]);direct=2*J@DJ
 # all nine pressure contributions, torque irrelevant to isotropic H
 m=float(w@w);P=float(w@S@w);qmark=float(np.trace(A@A))
 grot=-2*J@np.cross(w,H@w)/m if m else 0
 return dict(t=t,w=w.tolist(),dw=dw.tolist(),ddw=ddw.tolist(),J=J.tolist(),DJ=DJ.tolist(),P=P,q=qmark,m=m,
  H=H.tolist(),V=V.tolist(),projection=residual.tolist(),torques=[jp.tolist(),jv.tolist(),jr.tolist()],scores=scores.tolist(),score_direct=float(direct),J2=float(J@J),
  Htrace_error=float(abs(np.trace(H)+qmark)),torque_closure=float(max(abs(DJ-jp-jv-jr))),score_closure=float(abs(direct-scores.sum())),pressure_rotation=float(grot),
  score_pressure_bridge=float(abs(scores[0]-m*grot)),first_vorticity_residual=float(np.linalg.norm(dw-S@w-s.nu*lapw)))
def run(N,dt,T,nu,eps,out,sample):
 g=Mesh(N,np.sqrt([3.,2.,6.]));gp=Mesh(4*g.K+3,g.lens,limit=g.K);g2=Mesh(gp.shape,g.lens,limit=2*g.K)
 X,Y,Z=g.phase;a=g.project(g.hat(np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X+4*np.sin(Y))])));a[:,g.q==0]=0
 x=np.array([0.,0.,np.pi])/g.lens;rows=[];begin=time.time();i0=round(2.32/dt);iT=round(T/dt)
 key={round(t/dt) for t in (2.32,4.68,6.36,6.4,6.5,7,8,8.5,8.7,8.8) if t<=T}
 for i in range(iT+1):
  s=Stage(g,a,nu);v=g.point(a,x[:,None])[:,0]
  if i>=i0 and ((i-i0)%sample==0 or i in key or i==iT):
   row=audit(g,gp,g2,s,x,v,i*dt);rows.append(row)
   if i in key or i==iT:
    print(N,i*dt,'m',row['m'],'P',row['P'],'q',row['q'],'score',row['scores'],'Htrace',row['Htrace_error'],'elapsed',time.time()-begin,flush=True)
    Path(out).write_text(json.dumps(dict(N=N,dt=dt,T=T,nu=nu,eps=eps,rows=rows),separators=(',',':'),allow_nan=False))
  if i==iT:break
  b0=a+dt*s.R/2;p2=x+dt*v/2;b=Stage(g,b0,nu);v2=g.point(b0,p2[:,None])[:,0]
  c0=a+dt*b.R/2;p3=x+dt*v2/2;c=Stage(g,c0,nu);v3=g.point(c0,p3[:,None])[:,0]
  d0=a+dt*c.R;p4=x+dt*v3;d=Stage(g,d0,nu);v4=g.point(d0,p4[:,None])[:,0]
  a=g.project(a+dt*(s.R+2*b.R+2*c.R+d.R)/6);x=(x+dt*(v+2*v2+2*v3+v4)/6)%g.period
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',nargs=3,type=int,required=True);p.add_argument('--dt',type=float,default=.02);p.add_argument('--T',type=float,default=8.8);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--sample',type=int,default=4);p.add_argument('--out',required=True);run(**vars(p.parse_args()))
