"""Research-only independent periodic reference-300 replay. Directional gradient budgets, not R3 or native CORE."""
import sys,json,csv
from pathlib import Path
import numpy as np
from scipy import fft
n=int(sys.argv[1]); dt=float(sys.argv[2]); T=float(sys.argv[3]); nu=.08
out=Path(__file__).parent; steps=round(T/dt); stride=round(.01/dt)
f=fft.fftfreq(n,1/n); g=fft.rfftfreq(n,1/n); k=np.array(np.broadcast_arrays(f[:,None,None],f[None,:,None],g[None,None,:])); q=np.sum(k*k,axis=0); safe=np.where(q>0,q,1.); mask=np.all(abs(k)<n/3,axis=0); wt=np.ones(n//2+1);wt[1:-1]=2; wt=wt/n**6
ft=lambda a:fft.rfftn(a,axes=(-3,-2,-1),workers=2); ir=lambda a:fft.irfftn(a,s=(n,)*3,axes=(-3,-2,-1),workers=2)
cross=lambda a,b:np.cross(a,b,axisa=0,axisb=0,axisc=0)
def project(U):return (U-k*np.sum(k*U,axis=0)/safe)*mask
def rotational(U):
 u=ir(U);B=ft(cross(u,ir(1j*cross(k,U))))*mask;return u,B
def rhs(U):
 _,B=rotational(U);return project(B)-nu*q*U
x=2*np.pi*np.arange(n)/n
u=np.empty((3,n,n,n));u[0]=-1.2*np.sin(x)[None,None,:];u[1]=-4*np.sin(x)[:,None,None];u[2]=-4*np.sin(x)[None,:,None]-4*np.sin(x[:,None]+x[None,:])[:,:,None];U=project(ft(u))
# Negative control: single shear has no advective/pressure work.
sh=np.zeros_like(u);sh[1]=np.sin(x)[:,None,None];S=project(ft(sh));assert np.max(abs(rhs(S)+nu*q*S))/n**3<1e-12
bands={'all':np.ones_like(mask),'lo':q<16,'hi':q>=16,'b2_4':(q>=4)&(q<16),'b4_8':(q>=16)&(q<64),'b8_16':(q>=64)&(q<256),'b16_32':(q>=256)&(q<1024)}
def measure(U,t,check=False):
 u,B=rotational(U); e=ft(np.sum(u*u,axis=0)*.5)*mask; corr=k*np.sum(k*B,axis=0)/safe; A=B-1j*k*e; P=-corr+1j*k*e; R=B-corr-nu*q*U
 sq=abs(U)**2*wt; pair=lambda V:np.real(np.conj(U)*V)*wt*q
 G=sq*q/2; AA=pair(A);PP=pair(P);DD=nu*sq*q*q; RR=pair(R)
 row=dict(t=t,E=float(sq.sum()/2),Z=float(G.sum()),F=float(RR.sum()),Edot=float((np.real(np.conj(U)*R)*wt).sum()),Q=float((sq*q*q).sum()),tailQ=float((sq*q*q*(q>=(n/4)**2)).sum()/(sq*q*q).sum()),CFL=float(dt*n/(2*np.pi)*np.max(np.linalg.norm(u,axis=0))),div=float(np.sqrt((abs(np.sum(k*U,axis=0))**2*wt).sum())),advection_check=0.)
 row['energy_res']=row['Edot']+2*nu*row['Z'];row['pressure_modal_res']=float(np.max(abs(PP.sum(axis=0))));row['pair_res']=float(np.max(abs(AA+PP-DD-RR)))
 if check:
  for i in range(3):
   adv=ft(-sum(u[j]*ir(1j*k[j]*U[i]) for j in range(3)))*mask
   row['advection_check']=max(row['advection_check'],float(np.linalg.norm((adv-A[i]).ravel())/max(np.linalg.norm(adv.ravel()),1e-30)))
 for b,m in bands.items():
  for name,arr in [('G',G),('A',AA),('P',PP),('D',DD),('R',RR)]:
   for i,val in enumerate(np.sum(arr*m,axis=(1,2,3))):row[f'{b}_{name}{i}']=float(val)
 return row,R
rows=[]
for j in range(steps+1):
 if j%stride==0:
  row,R=measure(U,j*dt,check=(j in (0,round(.85/dt),steps))); rows.append(row)
  assert row['CFL']<.8 and row['div']<1e-8 and np.isfinite(row['F'])
  if j%(round(.25/dt))==0:print(n,dt,j*dt,row['Z'],row['F'],flush=True)
 else:R=rhs(U)
 if j==steps:break
 b=rhs(U+dt*R/2);c=rhs(U+dt*b/2);d=rhs(U+dt*c);U=project(U+dt*(R+2*b+2*c+d)/6)
file=out/f'N{n}_dt{dt}.csv';
with file.open('w') as f:wr=csv.DictWriter(f,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
print('DONE',file,flush=True)
