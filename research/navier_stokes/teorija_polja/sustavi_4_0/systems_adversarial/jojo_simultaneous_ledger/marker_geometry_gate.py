"""Objective directional q-cubic gate on same native material marker.
The trace-free transverse tensor is embedded in R³, no eigenvectors or
chosen azimuthal basis. No artificial trajectory reset."""
import os,sys,json,argparse
for e in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[e]='1'
import numpy as np
from pathlib import Path
REPO=Path(os.environ.get('DRNAS_REPO','/tmp/root_reciprocal'))
sys.path.insert(0,str(REPO/'runtime/core/integration'))
from fluid3d.simultaneous.flow import Mesh,Stage,sym
def audit(g,a,R,x,v,t):
 G=1j*a[:,None,:]*g.k[None,:,:]
 A=g.point(G.reshape(9,-1),x[:,None])[:,0].reshape(3,3)
 DA=g.point((1j*R[:,None,:]*g.k[None,:,:]+G*(1j*(v@g.k))).reshape(9,-1),x[:,None])[:,0].reshape(3,3)
 cur=lambda B:np.array([B[2,1]-B[1,2],B[0,2]-B[2,0],B[1,0]-B[0,1]])
 S=sym(A);w=cur(A);dw=cur(DA);m=float(w@w);P=float(w@S@w);q=float(np.trace(A@A));md=float(2*w@dw);qd=float(2*np.trace(A@DA));E=float(.5*np.sum(g.weight*np.sum(abs(a)**2,axis=0)));Z=float(.5*np.sum(g.weight*g.q*np.sum(abs(a)**2,axis=0)))
 if m>1e-14:
  e=w/np.sqrt(m);J=np.eye(3)-np.outer(e,e);alpha=float(P/m);b=J@S@e;B=J@S@J+alpha/2*J;bb=float(b@b);Bnorm=float(max(abs(np.linalg.eigvalsh(B))))
  terms=[3*alpha*q,-6*alpha**3,-9*alpha*bb,-6*float(b@B@b)];direct=float(-2*np.trace(S@S@S)-1.5*P)
  gate=dict(alpha=alpha,b2=bb,B=B.tolist(),Bnorm=Bnorm,bBb=float(b@B@b),terms=terms,cubic=direct,identity_error=abs(float(sum(terms))-direct),required_positive_gap=6*alpha**3-3*alpha*q,available_upper=(6*Bnorm-9*alpha)*bb,
     viscous_plus_pressure_plus_projection_q=qd-direct)
 else:gate=None
 return dict(t=t,E=E,Z=Z,m=m,P=P,q=q,mdot=md,qdot=qd,iso=m*q/3,iso_dot=(md*q+m*qd)/3,gate=gate,A=A.tolist(),DA=DA.tolist(),marker=x.tolist())
def run(N,dt,T,nu,eps,out):
 g=Mesh(N,np.sqrt([3.,2.,6.]));X,Y,Z=g.phase;a=g.project(g.hat(np.array([np.sin(Y)+eps*np.cos(Z),eps*(np.sin(X)+np.sin(Z)),np.sin(X+4*np.sin(Y))])));a[:,g.q==0]=0
 marker=np.array([0.,0.,np.pi])/g.lens;rows=[];wanted={round(t/dt) for t in (0,2.06,2.32,4.68,6.36,6.4,6.5,7,8,8.5,8.7,8.8,9) if t<=T}
 for i in range(round(T/dt)+1):
  R=Stage(g,a,nu).R;v=g.point(a,marker[:,None])[:,0]
  if i in wanted or i%max(1,round(.04/dt))==0:
   row=audit(g,a,R,marker,v,i*dt);rows.append(row)
   if i in wanted:print(N,i*dt,'q',row['q'],'P',row['P'],'cubic',row['gate']['cubic'],'terms',row['gate']['terms'],'err',row['gate']['identity_error'],flush=True)
   if i%50==0 or i in wanted:Path(out).write_text(json.dumps(dict(N=N,dt=dt,T=T,nu=nu,eps=eps,rows=rows),separators=(',',':'),allow_nan=False))
  if i==round(T/dt):break
  b0=a+dt*R/2;p2=marker+dt*v/2;b=Stage(g,b0,nu).R;v2=g.point(b0,p2[:,None])[:,0]
  c0=a+dt*b/2;p3=marker+dt*v2/2;c=Stage(g,c0,nu).R;v3=g.point(c0,p3[:,None])[:,0]
  d0=a+dt*c;p4=marker+dt*v3;d=Stage(g,d0,nu).R;v4=g.point(d0,p4[:,None])[:,0]
  a=g.project(a+dt*(R+2*b+2*c+d)/6);marker=(marker+dt*(v+2*v2+2*v3+v4)/6)%g.period
 Path(out).write_text(json.dumps(dict(N=N,dt=dt,T=T,nu=nu,eps=eps,rows=rows),separators=(',',':'),allow_nan=False))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,nargs=3,default=[30,320,30]);p.add_argument('--dt',type=float,default=.02);p.add_argument('--T',type=float,default=8.8);p.add_argument('--nu',type=float,default=.0005);p.add_argument('--eps',type=float,default=.002);p.add_argument('--out',required=True);a=p.parse_args();run(a.N,a.dt,a.T,a.nu,a.eps,a.out)
