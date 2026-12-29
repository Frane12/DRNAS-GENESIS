"""Full mean-zero 3D periodic Fourier-Galerkin NS and gradient-frame diagnostics."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import sys,json,time
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import LinearOperator,eigsh
root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root/'systems-jet'));sys.path.insert(0,str(root/'systems_jet'))
import jet
jet.nu=.02
base=Path(__file__).parent
nu=.02
def run(n,dt,name,sign=1,do_eig=True):
 e=jet.engine(n)
 P,F,inv,N,rhs,k,q=e['proj'],e['F'],e['inv'],e['N'],e['rhs'],e['k'],e['q']
 src=base/'target.txt' if name=='target' else (root/('normalization-search' if (root/'normalization-search').exists() else 'normalization_search')/(name+'.txt'))
 u=sign*e['read'](src);shape=(3,n,n,n)
 def dot(a,b):return float(np.vdot(a,b).real)
 def strain(v):
  A=inv(1j*k[:,None]*v[None,:])
  return (A+np.swapaxes(A,0,1))/2
 def mulS(S,h):return P(F(np.einsum('ij...,j...->i...',S,inv(h))))
 def diag(t,u,do_eig):
  U=dot(u,u);Z=dot(u,q*u);f=rhs(u)
  h=[1j*k[i]*u for i in range(3)];S=strain(u)
  de=[1j*k[i]*f for i in range(3)]
  A=[nu*q*v+mulS(S,v) for v in h]
  B=np.array([[dot(a,b)/Z for b in h] for a in h])
  C=np.array([[dot(a,b)/Z for b in A] for a in h])
  Bdot=np.array([[(dot(de[i],h[j])+dot(h[i],de[j]))/Z for j in range(3)] for i in range(3)])
  bet=np.linalg.eigvalsh(B)[::-1]; Q=float(np.trace(C));Zprime=2*dot(q*u,f)
  out=dict(t=t,U=U,Z=Z,Zprime=Zprime,beta=bet.tolist(),q=Q,gram_defect=float(np.max(abs(Bdot+2*C))),trace_defect=abs(Zprime+2*Z*Q),high_Z_fraction=dot(u*(np.max(abs(k),axis=0)>=(n-1)//3),q*u)/Z)
  if do_eig:
   def mat(a):
    x=a.reshape(shape);v=P(F(x));vp=inv(v)
    y=inv(nu*q*v+P(F(np.einsum('ij...,j...->i...',S,vp))))
    return (y+100*(x-vp)).ravel()
   op=LinearOperator((3*n**3,3*n**3),matvec=mat,dtype=np.float64)
   vals,vec=eigsh(op,k=3,which='SA',tol=1e-8,maxiter=1800,ncv=28,v0=np.random.default_rng(515).standard_normal(3*n**3))
   ix=np.argsort(vals);vals=vals[ix];vec=vec[:,ix]
   err=max(np.linalg.norm(mat(vec[:,i])-vals[i]*vec[:,i]) for i in range(3))
   # Gram-frame Ky Fan bound in this exact finite Galerkin operator; FP64 eigensolver, not interval eigenvalue cert.
   bound=float(bet@vals);gap=Q-float(vals[0]);rankgap=bound-float(vals[0])
   overlaps=[sum(dot(inv(hh).ravel()/np.sqrt(n**3*Z),vec[:,i])**2 for hh in h) for i in range(3)]
   out.update(eigenvalues=vals.tolist(),eig_residual=float(err),actual_gap=gap,rank_gap=rankgap,remaining_gap=Q-bound,overlaps=overlaps)
  return out
 def step(v,h):
  a=rhs(v);b=rhs(v+h*a/2);c=rhs(v+h*b/2);d=rhs(v+h*c)
  return P(v+h*(a+2*b+2*c+d)/6)
 ts=np.arange(0,81)/40
 eig_times={0,.1,.25,.5,.75,1,1.5,2}
 t=0.;rows=[diag(t,u,do_eig)]
 for T in ts[1:]:
  while t<T-1e-14:
   h=min(dt,T-t);u=step(u,h);t+=h
  row=diag(T,u,do_eig and any(abs(T-j)<1e-13 for j in eig_times));rows.append(row)
  if 'eigenvalues' in row: print(n,dt,name,sign,T,'Z',row['Z'],'Y',row['Zprime']/2,'lam',row['eigenvalues'],'gap',row['actual_gap'],'rank',row['rank_gap'],flush=True)
 a=max(rows,key=lambda r:r['Z']);print('DONE',n,dt,name,sign,'peak',a['t'],a['Z'],'final',rows[-1]['Z'],flush=True)
 return dict(n=n,dt=dt,name=name,sign=sign,nu=nu,rows=rows)
if __name__=='__main__':
 results=[]
 for n,dt,name,sg,eig in [(16,.005,'target',1,True),(16,.0025,'target',1,False),(24,.005,'target',1,True),(16,.005,'target',-1,True),(16,.005,'severe',1,True)]:
  results.append(run(n,dt,name,sg,eig));(base/'results.json').write_text(json.dumps(results,separators=(',',':'))+'\n')
