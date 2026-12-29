"""Full mean-free Fourier-Galerkin pair; same operator, no resetting. 2pi torus volume mean."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'systems-jet'))
if not (Path(__file__).resolve().parent.parent/'systems-jet').exists():
 sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'systems_jet'))
import jet
jet.nu=1.
def run(n,dt,delta):
 e=jet.engine(n)
 P,F,inv,N,rhs,B,phys,k,q=e['proj'],e['F'],e['inv'],e['N'],e['rhs'],e['B'],e['phys'],e['k'],e['q']
 z,y,x=np.meshgrid(*([2*np.pi*np.arange(n)/n]*3),indexing='ij')
 u=P(F(np.stack([10*np.sin(y)+delta*np.sin(z),delta*np.sin(x),delta*np.sin(y)])))
 w=P(F(np.stack([10*np.sin(y)+delta*np.sin(z),delta*np.sin(x)+.1*np.sin(z),delta*np.sin(y)])))
 def norm2(v):return float(np.sum(abs(v)**2))
 def dot(v,w):return float(np.vdot(v,w).real)
 def S(v,h):
  hv=inv(h);gv=inv(1j*k[:,None]*v[None,:]) # derivative index first, component second
  return P(F(np.einsum('ij...,j...->i...', (gv+np.swapaxes(gv,0,1))/2,hv)))
 def diag(t,u,w):
  fu,fw=rhs(u),rhs(w);m=(u+w)/2;h=w-u;ht=fw-fu;mt=(fu+fw)/2
  A=q*h+S(m,h);K=-ht-A
  st=-dot(h,S(mt,h));curv=2*norm2(A)+2*dot(K,A)+st
  h_tt=(2*B(phys(w),phys(fw))-q*fw)-(2*B(phys(u),phys(fu))-q*fu)
  true2=norm2(ht)+dot(h,h_tt)
  D=dot(h,q*h);work=-dot(h,S(m,h))
  return dict(t=t,H=norm2(h)/2,Hprime=dot(h,ht),viscosity=-D,strain=work,
     acceleration=curv,acceleration_direct=true2,positive_square=2*norm2(A),
     orientation=2*dot(K,A),base_reaction=st,
     base_visc=-dot(h,S(-q*m,h)),base_nonlinear=-dot(h,S(N(m),h)),
     perturbation_feedback=-dot(h,S(N(h)/4,h)),self_square=-norm2(N(h))/4,skew_defect=dot(h,K),
     balance_error=dot(h,ht)-(work-D),second_error=curv-true2,
     feedback_error=norm2(mt-(-q*m+N(m)+N(h)/4))**.5)
 def step(v,h):
  a=rhs(v);b=rhs(v+h*a/2);c=rhs(v+h*b/2);d=rhs(v+h*c)
  return P(v+h*(a+2*b+2*c+d)/6)
 rows=[diag(0,u,w)];t=0.
 for T in np.linspace(.025,.75,30):
  while t<T-1e-14:
   h=min(dt,T-t);u=step(u,h);w=step(w,h);t+=h
  rows.append(diag(T,u,w))
 result=dict(n=n,cutoff=(n-1)//3,dt=dt,delta=delta,nu=1,eps=.1,rows=rows)
 print(n,dt,delta,'Hratio',[(r['t'],r['H']/rows[0]['H']) for r in rows if any(abs(r['t']-x)<1e-12 for x in [0,.025,.25,.5,.75])],
       'residuals',max(abs(r['balance_error']) for r in rows),max(abs(r['second_error']) for r in rows),flush=True)
 return result
if __name__=='__main__':
 results=[]
 for delta in [0.,.05]:
  for n,dt in [(16,.002),(16,.001),(24,.002)]:
   results.append(run(n,dt,delta))
   (Path(__file__).parent/'results.json').write_text(json.dumps(results,indent=2))
