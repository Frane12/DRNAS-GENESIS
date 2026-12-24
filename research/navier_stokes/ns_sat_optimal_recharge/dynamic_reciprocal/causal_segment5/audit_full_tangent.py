"""Full Fourier-polynomial continuum tangent at saved state (no retained-mode clipping).
Quadratic output bandwidth 2*K; compute exact quartic integrals on padded even n>4*K.
Pressure tensor streamed; periodic unit-volume convention.
"""
import json,argparse
import numpy as np
from scipy import fft
from evolve_matched import Grid,NU,cross
def evaluate(path):
 a=np.load(path);m=int(a['n']);cut=int(a['cut']);p=4*cut+2
 n=fft.next_fast_len(p);n+=n%2
 g=Grid(n,3)
 old=a['u'][:,:,:,:m//2+1];ix=np.where(np.arange(m)<m//2,np.arange(m),np.arange(m)-m)%n
 u=np.zeros((3,n,n,n//2+1),complex)
 u[np.ix_(np.arange(3),ix,ix,np.arange(m//2+1))]=old
 k,q=g.k,g.q
 U=g.inv(u);omega=g.inv(g.curl(u));A=q*u;b=g.nonlinear(u);w=b-NU*A
 E=.5*g.inner(u,u);Z=g.inner(u,A);D=NU*g.inner(A,A);P=g.inner(A,b);H=P-D
 wreal=g.inv(w);aret=g.inv(A);c=g.inv(g.curl(w))
 Pprime=g.inner(q*w,b)+float(np.mean(np.sum(aret*(cross(wreal,omega)+cross(U,c)),axis=0)))
 Dprime=2*NU*g.inner(A,q*w);Hprime=Pprime-Dprime
 del wreal,aret,c
 grad=np.stack([g.inv(1j*kj*u) for kj in k],axis=1)
 S=.5*(grad+grad.swapaxes(0,1))
 so=np.einsum('ijxyz,jxyz->ixyz',S,omega);strain=float(np.mean(np.sum(so**2,axis=0)));del so
 source=np.einsum('ijxyz,jixyz->xyz',grad,grad);ph=g.fwd(source)*g.invq;press=0.
 iso=float(np.mean(np.sum(omega**2,axis=0)*source/3))
 for i in range(3):
  for j in range(3):press-=float(np.mean(omega[i]*omega[j]*g.inv(-k[i]*k[j]*ph)))
 T1=0.
 for j in range(3):
  qj=g.inv(1j*k[j]*g.curl(u));T1+=float(np.mean(np.einsum('ixyz,ijxyz,jxyz->xyz',qj,S,qj)))
 visc=-2*NU*T1;check=strain+press+visc-Dprime
 # pressure L2 Parseval identity and actual pressure transport cancellation, using same q
 tracefree_norm=0.
 for i in range(3):
  for j in range(3):
   Kij=(-k[i]*k[j]+(q/3 if i==j else 0))*ph
   tracefree_norm+=g.sum(abs(Kij)**2)
 q2=g.sum(abs(g.fwd(source))**2)-abs(g.fwd(source)[0,0,0])**2
 return dict(path=path,t=float(a['t']),grid=n,cut=cut,E=E,Z=Z,P=P,D=D,H=H,Pprime=Pprime,Dprime=Dprime,Hprime=Hprime,strain=strain,pressure=press,pressure_iso=iso,pressure_dev=press-iso,visc_direct=visc,Hprime_check=check,Hprime_residual=Hprime-check,pressure_tracefree_norm=tracefree_norm,pressure_q_identity_residual=tracefree_norm-2/3*q2)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('path');a=p.parse_args();print(json.dumps(evaluate(a.path),indent=2))
