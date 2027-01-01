"""Read-only full-pressure chord ledger on same particle identities.
Independent endpoint kinematics and exact Fourier line integral; no new velocity evolution.
"""
import os,sys,json,time,hashlib
from pathlib import Path
for x in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[x]='1'
import numpy as np
from scipy import fft
from numpy.polynomial.legendre import leggauss
from scipy.integrate import simpson
R=Path(os.environ['DRNAS_REPO']);H=R/'runtime/core/integration/fluid3d/handover';sys.path.insert(0,str(H));sys.path.insert(0,str(R/'runtime/core/integration'))
from fluid3d.simultaneous.flow import Mesh,Stage,sym,mv
from particles import gather
from pressure import padded,wave,symbols
from evolve import sha,need,write

def point(g,b,x):
 # small batches bound the matrix of phases for full native modes.
 return np.concatenate([g.point(b.reshape(-1,b.shape[-1]),x[k:k+16].T) for k in range(0,len(x),16)],axis=1).reshape(*b.shape[:-1],len(x))
def line_nodes(x0,x1,n):
 q,w=leggauss(n);t=(q+1)/2;return (x0[:,None,:]+t[None,:,None]*(x1-x0)[:,None,:]).reshape(-1,3),w/2

def diagnose(g,s,x,pairs):
 p0=x[pairs[:,0]];p1=x[pairs[:,1]];r=p1-p0;d=np.linalg.norm(r,axis=1);e=r/d[:,None];P=len(d);end=np.concatenate([p0,p1]);
 # Exact endpoint Fourier values of velocity, gradient, Eulerian derivative and viscosity.
 u=point(g,s.a,end).T;At=point(g,1j*s.a[:,None]*g.k,end).transpose(2,0,1);ut=point(g,s.R,end).T;vis=point(g,-s.nu*g.q*s.a,end).T;acc=ut+np.einsum('pij,pj->pi',At,u);rv=u[P:]-u[:P];ra=acc[P:]-acc[:P];bv=e*rv/d[:,None];beta=bv.sum(1);turn=rv/d[:,None]-e*beta[:,None];T=turn*turn
 # Exact Fourier chord integral: avg exp(ik·(x0+θr)) = exp(ik·mid) sinc(k·r/2π).
 # Pressure has full 2K support on >4K padded grid. No interpolation or sampled chord.
 gp=padded(g);A=gp.gradient(s.a);q=np.einsum('ij...,ji...->...',A,A);del A
 gf=Mesh(gp.shape,g.lens,limit=2*g.K);ph=gf.invq*gf.hat(q);del q
 def chord(gx,coeff):
  mid=(p0+p1)/2;data=[];coeff=coeff.reshape(-1,coeff.shape[-1]);
  for k in range(P):
   z=gx.weight*np.exp(1j*(gx.k.T@mid[k]))*np.sinc((gx.k.T@r[k])/(2*np.pi))
   data.append((coeff@z).real)
  return np.stack(data)
 Acoeff=1j*s.a[:,None]*g.k;Abar=chord(g,Acoeff).reshape(P,3,3);Lbar=chord(g,-s.nu*g.q*Acoeff).reshape(P,3,3)
 Hbar=np.zeros((P,3,3));pr=np.zeros((2*P,3));
 # Reuse full pressure Fourier phases for each pair. Calculate endpoint forces separately from chord Hessian.
 for h in range(P):
  a0=gf.k.T@p0[h];a1=gf.k.T@p1[h];mid=gf.k.T@((p0[h]+p1[h])/2);delta=gf.k.T@r[h]
  z0=gf.weight*np.exp(1j*a0);z1=gf.weight*np.exp(1j*a1);zm=gf.weight*np.exp(1j*mid)*np.sinc(delta/(2*np.pi))
  for i in range(3):
   coef=-1j*gf.k[i]*ph;pr[h,i]=np.real(coef@z0);pr[P+h,i]=np.real(coef@z1)
   for j in range(i,3):Hbar[h,i,j]=Hbar[h,j,i]=np.real((-gf.k[i]*gf.k[j]*ph)@zm)
 re=acc-pr-vis
 line=[dict(A=Abar,H=Hbar,lap=Lbar)]
 # actual three simultaneous axis rate: β_i' + 2ββ_i = (Δu_i/d)^2 + e_i Δacc_i/d.
 channels=np.stack([e*(z[P:]-z[:P])/d[:,None] for z in (pr,vis,re)]);sum_channels=channels.sum(0);bprime=(rv/d[:,None])**2+sum_channels-2*beta[:,None]*bv;D2=(T.sum(1)+sum_channels.sum(1));out=[]
 for L in line:
  Abar,Hbar,Lbar=L['A'],L['H'],L['lap'];Bmat=e[:,:,None]*Abar*e[:,None,:];Hmat=-e[:,:,None]*Hbar*e[:,None,:];Vmat=e[:,:,None]*Lbar*e[:,None,:]
  out.append(dict(Abar=Abar.tolist(),Hbar=Hbar.tolist(),lapbar=Lbar.tolist(),beta_matrix=Bmat.tolist(),pressure_matrix=Hmat.tolist(),visc_matrix=Vmat.tolist(),beta_residual=(Bmat.sum(2)-bv).tolist(),pressure_residual=(Hmat.sum(2)-channels[0]).tolist(),visc_residual=(Vmat.sum(2)-channels[1]).tolist()))
 return dict(x0=p0.tolist(),x1=p1.tolist(),d=d.tolist(),e=e.tolist(),beta=beta.tolist(),beta_axis=bv.tolist(),beta_axis_prime=bprime.tolist(),turn_sq_axes=T.tolist(),acc_axis=channels.tolist(),d2_over_d=D2.tolist(),kinematic_closure=float(np.max(abs(bprime.sum(1)+beta**2-D2))),endpoint_residual=float(np.max(abs(sum_channels-e*ra/d[:,None]))),line=out)

def run(folder,select,out):
 book=json.load(open(folder/'run.json'));sp=book['spec'];g=Mesh([sp['N']]*3,sp['lens']);pairs=np.array([x['ids'] for x in json.load(open(select))['pairs']]);rows=[];begin=time.time();
 for i,r in enumerate(book['rows']):
  p=folder/r['path'];need(sha(p)==r['sha256'],'source snapshot change')
  with np.load(p) as z:s=Stage(g,z['u'][:3],sp['nu']);d=diagnose(g,s,z['x'],pairs)
  d.update(t=r['t'],Z=r['Z'],tail=r['tail'],snapshot=r['sha256']);rows.append(d);write(out,dict(spec=sp,pairs=pairs.tolist(),rows=rows));print(sp['N'],i,r['t'],d['d'],time.time()-begin,flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]))
