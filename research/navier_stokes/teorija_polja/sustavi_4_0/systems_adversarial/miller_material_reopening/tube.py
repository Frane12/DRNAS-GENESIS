"""Periodic full-NS material dekoherence: normalized Gram reopening curvature.
Padded direct D_t^2 omega from full temporal RHS plus advection, including projection."""
from miller import Mesh,BASE
import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
from scipy.linalg import eigh
from pathlib import Path
import sys,json,time
def interp(g,f,x):
 coords=((x.T%(2*np.pi))*g.N/(2*np.pi))
 return np.array([map_coordinates(v,coords,order=5,mode='grid-wrap',prefilter=True) for v in f]).T
def embed(a,g,gp):
 k=np.arange(-g.K,g.K+1);j=np.arange(g.K+1)
 b=np.zeros((3,*gp.k2.shape),complex);b[:,k[:,None,None]%gp.N,k[None,:,None]%gp.N,j[None,None,:]]=a[:,k[:,None,None]%g.N,k[None,:,None]%g.N,j[None,None,:]]
 return b
def sym(a):return (a+a.T)/2
def init(g):
 x,y,z=np.meshgrid(*[np.arange(g.N)*2*np.pi/g.N]*3,indexing='ij')
 f=2.8*np.exp(np.cos(x)+np.cos(y)-2)*(1+.8*np.cos(z))
 u=np.array([-f*np.sin(y)-1.1*np.sin(x)*np.cos(z)+.7*np.sin(z),f*np.sin(x)-1.1*np.cos(z)*np.sin(y)+.7*np.cos(z),1.1*(np.cos(x)+np.cos(y))*np.sin(z)])
 # correct u2: -1.1 sin y cos z (as above)
 a=g.project(g.hat(u));phi,r,z=np.meshgrid(np.arange(12)*2*np.pi/12,.44*np.sqrt((np.arange(5)+.5)/5),np.arange(64)*2*np.pi/64,indexing='ij')
 pos=np.stack([r*np.cos(phi),r*np.sin(phi),z],axis=-1).reshape(-1,3)
 return a,pos
def diag(g,gp,a,x,nu,t):
 ut=g.rhs(a,nu);w=g.curl(a);wt=g.curl(ut)
 v=g.real(a);dv=g.real(ut);ww=g.real(w);dww=g.real(wt)
 rot_t=g.hat(np.cross(dv,ww,axisa=0,axisb=0,axisc=0)+np.cross(v,dww,axisa=0,axisb=0,axisc=0))
 utt=g.project(rot_t)-nu*g.k2*ut;wtt=g.curl(utt)
 aa,at,wa,wat,watt=[embed(z,g,gp) for z in [a,ut,w,wt,wtt]]
 u=gp.real(aa);upd=gp.real(at);omega=gp.real(wa);omega_t=gp.real(wat);beta=gp.real(watt)
 Ugrad=np.stack([gp.real(1j*gp.k[j]*aa) for j in range(3)],axis=1)
 acc=upd+np.einsum('ij...,j...->i...',Ugrad,u)
 grad=np.stack([gp.real(1j*gp.k[j]*wa) for j in range(3)],axis=1)
 alpha=omega_t+np.einsum('ij...,j...->i...',grad,u)
 beta+=np.einsum('ij...,j...->i...',grad,acc)
 for j in range(3):
  beta+=2*u[j]*gp.real(1j*gp.k[j]*wat)
  for k in range(j,3):beta+=(1 if j==k else 2)*u[j]*u[k]*gp.real(-gp.k[j]*gp.k[k]*wa)
 wp,ap,bp=[interp(gp,z,x) for z in [omega,alpha,beta]]
 G=wp.T@wp/(2*len(x));B=sym(wp.T@ap)/len(x);Bp=(ap.T@ap+sym(wp.T@bp))/len(x)
 r,ns=eigh(B,G);n=ns[:,-1];Q=Bp-B@np.linalg.solve(G,B);Q=sym(Q)
 s=eigh(Q,G,eigvals_only=True)
 return dict(t=t,G=G.tolist(),B=B.tolist(),Bprime=Bp.tolist(),r=float(r[-1]),rprime=float(n@Q@n),curvature=s.tolist(),beta=float(np.linalg.eigvalsh(B)[-1]),E=g.inner(a,a)/2,traceG=float(np.trace(G)),local_gain=int(np.sum(np.sum(wp*ap,axis=1)>0)))
def run(N,dt,nu,out):
 g=Mesh(N);gp=Mesh(fft.next_fast_len(4*g.K+1,real=True));a,x=init(g);t=0;rows=[];sample=.025;nextt=2.1;start=time.monotonic()
 def f(a,x):return g.rhs(a,nu),interp(g,g.real(a),x)
 while True:
  if t+1e-10>=nextt:
   d=diag(g,gp,a,x,nu,t);rows.append(d);Path(out).write_text(json.dumps(dict(N=N,pad=gp.N,dt=dt,nu=nu,rows=rows),separators=(',',':')))
   if len(rows)%10==1:print(N,nu,round(t,4),d['r'],d['beta'],round(time.monotonic()-start,1),flush=True)
   nextt+=sample
  if t>=3.7-1e-10:break
  h=min(dt,3.7-t)
  ka,kx=f(a,x);la,lx=f(a+h*ka/2,x+h*kx/2);ma,mx=f(a+h*la/2,x+h*lx/2);na,nx=f(a+h*ma,x+h*mx)
  a+=h*(ka+2*la+2*ma+na)/6;x+=h*(kx+2*lx+2*mx+nx)/6;t+=h
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),sys.argv[4])
