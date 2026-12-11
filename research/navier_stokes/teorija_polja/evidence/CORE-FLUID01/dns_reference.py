"""Independent Fourier-Galerkin RK4, strict 2/3 dealiasing. Float, not validated PDE."""
import numpy as np,json,sys
from fractions import Fraction

def run(case,n,dt):
 cfg=json.load(open(case)); nu=float(Fraction(cfg['nu'])); h=float(Fraction(cfg['h'])); M=cfg['M'];
 assert abs(h/dt-round(h/dt))<1e-10
 k=np.fft.fftfreq(n,1/n).astype(int); K=np.array(np.meshgrid(k,k,k,indexing='ij')); k2=np.sum(K*K,axis=0); kk=np.sqrt(k2); inv=np.divide(1,k2,out=np.zeros_like(k2,dtype=float),where=k2!=0); mask=np.all(3*np.abs(K)<n,axis=0); mask[0,0,0]=False
 def field(a):
  U=np.zeros((3,n,n,n),complex)
  for key,val in a.items():U[(slice(None),)+tuple(int(x)%n for x in key.split(','))]=1j*np.array([float(Fraction(v)) for v in val]);
  return U
 def curl(U):return 1j*np.cross(K,U,axisa=0,axisb=0,axisc=0)
 def rhs(U):
  u=np.fft.ifftn(U,axes=(1,2,3)).real*n**3; w=np.fft.ifftn(curl(U),axes=(1,2,3)).real*n**3
  v=np.fft.fftn(np.cross(u,w,axisa=0,axisb=0,axisc=0),axes=(1,2,3))/n**3
  return (v-K*np.sum(K*v,axis=0)*inv)*mask-nu*k2*U
 def norms(E):
  a=np.sqrt(np.sum(np.abs(E)**2,axis=0)); return float(np.linalg.norm(a)),float(np.sum(np.divide(a,kk,out=np.zeros_like(a),where=kk!=0))),float(np.sum(a*kk))
 U=field(cfg['initial']); nonlinear0=float(np.linalg.norm(rhs(U)+nu*k2*U)); rows=[]; intD=0.; prevD=0.; max_ratio=0.; max_div=0.; max_tail=0.
 for i,pol in enumerate(cfg['reference']):
  a=[field(p)/M for p in pol]; num=round(h/dt)
  for j in range(1,num+1):
   f=rhs(U);g=rhs(U+dt*f/2);q=rhs(U+dt*g/2);r=rhs(U+dt*q);U+=dt*(f+2*g+2*q+r)/6
   s=j/num;p=a[0]+s*a[1]+s*s*a[2]; L,X,D=norms(U-p); intD+=dt*(D+prevD)/2;prevD=D
   max_ratio=max(max_ratio,L/cfg['rows'][i]['L2'], X/cfg['rows'][i]['Xminus1']);max_div=max(max_div,float(np.linalg.norm(np.sum(K*U,axis=0))))
   max_tail=max(max_tail,float(np.sum(np.abs(U[:,np.max(np.abs(K),axis=0)>=n/3-1])**2)/np.sum(np.abs(U)**2)))
  rows.append(dict(t=cfg['rows'][i]['t'],L2=L,Xminus1=X,X1=D))
 return dict(case=case,n=n,dt=dt,rows=rows,initial_nonlinear_l2=nonlinear0,integrated_X1_trapezoid=intD,max_sample_ratio=max_ratio,max_div_l2=max_div,max_tail_fraction=max_tail)
if __name__=='__main__':print(json.dumps(run(sys.argv[1],int(sys.argv[2]),float(sys.argv[3])),indent=2))
