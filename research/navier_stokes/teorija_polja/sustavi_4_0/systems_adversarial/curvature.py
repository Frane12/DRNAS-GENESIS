"""Exact gradient-density feedback contractions on full 3D Galerkin replays."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import sys,json,time
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root/'systems-jet'));sys.path.insert(0,str(root/'systems_jet'))
import jet
base=Path(__file__).parent
def run(n,dt,nu=.02):
 jet.nu=nu
 e=jet.engine(n)
 P,F,inv,N,rhs,k,q=e['proj'],e['F'],e['inv'],e['N'],e['rhs'],e['k'],e['q']
 u=e['read'](base/'target.txt')
 def dot(a,b):return float(np.vdot(a,b).real)
 def grad(v):return inv(1j*k[:,None]*v[None,:])
 def strain(v):
  A=grad(v);return (A+np.swapaxes(A,0,1))/2
 def mulS(S,h):return P(F(np.einsum('ij...,j...->i...',S,inv(h))))
 def diag(t,u):
  U=dot(u,u);Z=dot(u,q*u);non=N(u);dif=-nu*q*u;f=non+dif
  h=[1j*k[i]*u for i in range(3)];g=grad(u);S=(g+np.swapaxes(g,0,1))/2;Om=(np.swapaxes(g,0,1)-g)/2
  de=[1j*k[i]*f for i in range(3)];a=[nu*q*v+mulS(S,v) for v in h]
  kt=[P(F(np.einsum('j...,ji...->i...',inv(u),grad(v)))) for v in h]
  kr=[P(F(np.einsum('ij...,j...->i...',Om,inv(v)))) for v in h]
  C=sum(dot(v,w) for v,w in zip(h,a))/Z
  var=sum(dot(v,v) for v in a)/Z-C*C
  sn=sum(dot(v,mulS(strain(non),v)) for v in h)/Z
  sv=sum(dot(v,mulS(strain(dif),v)) for v in h)/Z
  tr=-2*sum(dot(v,w) for v,w in zip(kt,a))/Z
  rot=-2*sum(dot(v,w) for v,w in zip(kr,a))/Z
  qprime=sn+sv+tr+rot-2*var
  direct=(2*sum(dot(v,w) for v,w in zip(de,a))+sum(dot(v,mulS(strain(f),v)) for v in h))/Z+2*C*C
  return dict(t=t,U=U,Z=Z,Y=dot(q*u,f),q=C,variance=var,nonlinear_strain=sn,viscous_strain=sv,transport=tr,rotation=rot,qprime=qprime,qprime_direct=direct,defect=abs(qprime-direct),tangent_residual=max(dot(x+y+z+w,x+y+z+w)**.5 for x,y,z,w in zip(de,a,kt,kr)),high_Z_fraction=dot(u*(np.max(abs(k),axis=0)>=(n-1)//3),q*u)/Z)
 def step(v,h):
  a=rhs(v);b=rhs(v+h*a/2);c=rhs(v+h*b/2);d=rhs(v+h*c)
  return P(v+h*(a+2*b+2*c+d)/6)
 ts=np.arange(0,81)/40;t=0.;rows=[diag(t,u)];cuts={'0':u.copy()}
 for T in ts[1:]:
  while t<T-1e-14:
   h=min(dt,T-t);u=step(u,h);t+=h
  row=diag(T,u);rows.append(row)
  if any(abs(T-j)<1e-13 for j in [.25,.5,.75,1,1.25,1.5,2]):cuts[str(T)]=u.copy()
 a=max(rows,key=lambda r:r['Z']);print('DONE',n,dt,nu,'peak',a['t'],a['Z'],'Y',a['Y'],'qprime',a['qprime'],'terms',[(j,a[j]) for j in ['nonlinear_strain','viscous_strain','transport','rotation','variance']],'final',rows[-1]['Z'],'defect',max(x['defect'] for x in rows),flush=True)
 return dict(n=n,dt=dt,nu=nu,rows=rows),cuts
def compare(c1,c2,n1,n2):
 K=(min(n1,n2)-1)//3
 g=np.arange(-K,K+1)
 # select common cube, full 3D H² relative to higher-grid common cube
 z1,y1,x1=np.ix_(g%n1,g%n1,g%n1);z2,y2,x2=np.ix_(g%n2,g%n2,g%n2)
 w=(1+g[:,None,None]**2+g[None,:,None]**2+g[None,None,:]**2)**2
 out={}
 for name in c1:
  a=c1[name][:,z1,y1,x1];b=c2[name][:,z2,y2,x2]
  out[name]=float(np.sqrt(np.sum(w*abs(a-b)**2)/np.sum(w*abs(b)**2)))
 return out
if __name__=='__main__':
 results=[];sets=[]
 for n,dt,nu in [(24,.005,.02),(24,.0025,.02),(32,.005,.02)]:
  r,c=run(n,dt,nu);results.append(r);sets.append(c)
  (base/'curvature.json').write_text(json.dumps({'runs':results},separators=(',',':'))+'\n')
 comparisons={'time24':compare(sets[0],sets[1],24,24),'space24_32':compare(sets[0],sets[2],24,32)}
 out={'runs':results,'comparisons':comparisons};(base/'curvature.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 print(comparisons,flush=True)
