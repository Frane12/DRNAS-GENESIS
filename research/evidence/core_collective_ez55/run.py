"""Research-only periodic DNS diagnostic; no native certificate."""
import argparse,json,csv
from pathlib import Path
import numpy as np
from scipy import fft
p=argparse.ArgumentParser()
for name,typ,default in [('n',int,32),('nu',float,.08),('dt',float,.002),('T',float,2)]:
 p.add_argument('--'+name,type=typ,default=default)
p.add_argument('--case',choices=['reference','perturbed','shear'],default='reference')
a=p.parse_args(); n,nu,dt,T=a.n,a.nu,a.dt,a.T
f=fft.fftfreq(n,1/n); g=fft.rfftfreq(n,1/n)
k=np.array(np.broadcast_arrays(f[:,None,None],f[None,:,None],g[None,None,:]))
q=np.sum(k*k,axis=0); safe=np.where(q>0,q,1); mask=np.all(abs(k)<n/3,axis=0)
wt=np.ones(n//2+1); wt[1:-1]=2; wt=wt/n**6
ft=lambda x:fft.rfftn(x,axes=(-3,-2,-1),workers=2)
ir=lambda x:fft.irfftn(x,s=(n,)*3,axes=(-3,-2,-1),workers=2)
cross=lambda x,y:np.cross(x,y,axisa=0,axisb=0,axisc=0)
def project(U):return (U-k*np.sum(k*U,axis=0)/safe)*mask
def nonlinear(U):return project(ft(cross(ir(U),ir(1j*cross(k,U)))))
def rhs(U):return nonlinear(U)-nu*q*U
x=2*np.pi*np.arange(n)/n
u=np.zeros((3,n,n,n))
if a.case=='shear':u[0]=np.sin(x)[None,:,None]
else:
 u[0]=-1.2*np.sin(x)[None,None,:];u[1]=-4*np.sin(x)[:,None,None]
 u[2]=-4*np.sin(x)[None,:,None]-4*np.sin(x[:,None]+x[None,:])[:,:,None]
 if a.case=='perturbed':
  u[0]+=.7*np.cos(2*x)[None,:,None];u[1]+=.8*np.sin(2*x)[None,None,:];u[2]+=.6*np.cos(2*x)[:,None,None]
U=project(ft(u))
if a.case!='shear':U*=np.sqrt(12.36/(.5*np.sum(abs(U)**2*wt)))
def measure(U,t):
 v=ir(U); O=1j*cross(k,U); w=ir(O)
 A=np.stack([ir(1j*k[j]*U) for j in range(3)],axis=1)
 S=(A+A.swapaxes(0,1))/2
 smax=np.linalg.eigvalsh(np.moveaxis(S,(0,1),(-2,-1)))[...,-1]
 mag2=np.sum(w*w,axis=0)
 P=float(np.mean(np.einsum('i...,ij...,j...->...',w,S,w)))
 C=float(np.mean(smax*mag2)); Lg=C-P
 W=np.stack([ir(1j*k[j]*O) for j in range(3)],axis=1)
 dot=np.einsum('i...,ij...->j...',w,W)
 # At exact zeros allocate the gradient norm to the residual directional term;
 # pointwise polar decomposition holds where |omega|>0.
 dm=np.divide(dot*dot,mag2[None,...],out=np.zeros_like(dot),where=mag2[None,...]>0)
 Lm=float(nu*np.mean(np.sum(dm,axis=0)))
 Dphys=float(nu*np.mean(np.sum(W*W,axis=(0,1))))
 Ln=Dphys-Lm
 e=abs(U)**2*wt
 E=float(e.sum()/2); Z=float((q*e).sum()/2); Q=float((np.sqrt(q)*e).sum()/2)
 D=float(nu*(q*q*e).sum()); R=rhs(U)
 ed=float((np.real(np.conj(U)*R)*wt).sum())
 zd=float((np.real(np.conj(U)*R)*wt*q).sum())
 extra=2*nu*Z*Z/E
 ezdot=E*zd+Z*ed
 resid=max(abs(ed+2*nu*Z),abs(zd-(P-D)),abs(D-Dphys),abs(ezdot-E*(C-Lg-Lm-Ln-extra)))
 scale=max(1,C,D,abs(ezdot))
 assert resid<1e-8*scale and Lg>=-1e-9*scale and Ln>=-1e-9*scale
 assert Q*Q<=E*Z+1e-9*max(1,E*Z)
 cfl=dt*n/(2*np.pi)*np.max(np.linalg.norm(v,axis=0))
 assert cfl<.8 and np.isfinite(ezdot)
 if a.case=='shear':assert abs(P)<1e-10 and ezdot<0
 return dict(t=t,E=E,Z=Z,Q=Q,EZ=E*Z,Wcrit=E*Z/nu**4,C=C,Lg=Lg,Lm=Lm,Ln=Ln,extra=extra,P=P,D=D,Zdot=zd,EZdot=ezdot,residual=resid,CFL=float(cfl),tailD=float((q*q*e*(q>=(n/4)**2)).sum()/max((q*q*e).sum(),1e-300)))
steps=round(T/dt); stride=max(1,round(.01/dt)); rows=[]
for j in range(steps+1):
 if j%stride==0 or j==steps:
  r=measure(U,j*dt);rows.append(r)
  if j%max(1,round(.25/dt))==0 or j==steps:print(json.dumps(r),flush=True)
 if j==steps:break
 r=rhs(U);b=rhs(U+dt*r/2);c=rhs(U+dt*b/2);d=rhs(U+dt*c);U=project(U+dt*(r+2*b+2*c+d)/6)
def roots(key):
 out=[]
 for x,y in zip(rows,rows[1:]):
  if x[key]>0>=y[key]:out.append(x['t']+(y['t']-x['t'])*x[key]/(x[key]-y[key]))
 return out
out=Path('result');out.mkdir(exist_ok=True)
with (out/'ledger.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
s=dict(parameters=vars(a),Z_turnovers=roots('Zdot'),EZ_turnovers=roots('EZdot'),peak_EZ=max(r['EZ'] for r in rows),peak_Z=max(r['Z'] for r in rows),max_residual=max(r['residual'] for r in rows),max_tailD=max(r['tailD'] for r in rows),simultaneous_samples=[r['t'] for r in rows if r['Zdot']>0 and r['EZdot']<0],scope='periodic Galerkin DNS; research only; native CORE NOT_RUN; global R3 UNKNOWN')
(out/'summary.json').write_text(json.dumps(s,indent=2));print(json.dumps(s),flush=True)
