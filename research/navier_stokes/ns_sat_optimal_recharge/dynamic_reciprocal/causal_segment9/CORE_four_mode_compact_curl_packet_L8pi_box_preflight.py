#!/usr/bin/env python3
"""Actual fixed compact curl-cutoff packet sampled on enlarged periodic boxes.
Not R3 equivalence. Full sampled native frequencies retained; convergence and alias/periodic-image uncertainty explicit."""
import numpy as np,json,sys,math,gc
from scipy import fft
from fractions import Fraction as F
from pathlib import Path
N=int(sys.argv[1]);half_period=int(sys.argv[2]);out=sys.argv[3]
L=8*np.pi;R=math.sqrt(L);B=half_period*np.pi;scale=1.;V=(2*B)**3;eps=1/(16*(2*L)**3)
assert B>L+R
alpha=float(F(133,125));modes=[((1,-1,0),(2*alpha,2*alpha,4*alpha)),((1,-1,1),(-1,3,4)),((1,0,0),(0,-1,-2)),((0,1,0),(1,0,2))]
x=np.linspace(-B,B,N,endpoint=False);f=fft.fftfreq(N,d=2*B/N)*2*np.pi;ks=np.meshgrid(f,f,f,indexing='ij',sparse=True);q=sum(t*t for t in ks);xx=np.meshgrid(x,x,x,indexing='ij',sparse=True)
def ft(v):return fft.fftn(v,axes=(-3,-2,-1),norm='forward',workers=1)
def real(v):return fft.ifftn(v,axes=(-3,-2,-1),norm='forward',workers=1).real
def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def curl(a):return 1j*cross(ks,a)
def integ(v):return float(np.mean(v)*V)
def cut(x):
 z=(abs(x)-L)/R;m=np.zeros_like(z);m[z<=0]=1.;d=np.zeros_like(z);i=(z>0)&(z<1);t=z[i]
 a1=np.exp(-1/(1-t));a2=np.exp(-1/t);m[i]=a1/(a1+a2);d[i]=m[i]*(1-m[i])*(-1/(1-t)**2-1/t**2)*np.sign(x[i])/R
 return m,d
fns=[cut(z) for z in xx];chi=fns[0][0]*fns[1][0]*fns[2][0];dc=np.array([fns[0][1]*fns[1][0]*fns[2][0],fns[0][0]*fns[1][1]*fns[2][0],fns[0][0]*fns[1][0]*fns[2][1]])
u=np.zeros((3,N,N,N));ap=np.zeros_like(u)
for k,a in modes:
 kk=np.array(k);aa=np.array(a);arg=sum(k[j]*xx[j] for j in range(3));pot=-2*np.cross(kk,aa)/np.dot(kk,kk)
 for j in range(3):u[j]+=2*aa[j]*np.cos(arg);ap[j]+=pot[j]*np.sin(arg)
u=u*chi+cross(dc,ap);del ap,chi,dc
uh=ft(u);del u
div=sum(ks[i]*uh[i] for i in range(3));norm0=float(np.sum(abs(uh)**2));dd=np.divide(div,q,out=np.zeros_like(div),where=q>0);correction=np.array([ks[i]*dd for i in range(3)]);relative_proj=float(np.sqrt(np.sum(abs(correction)**2)/norm0));uh-=correction;del div,dd,correction
# Physical compact mean ideally zero; numerical sampled zero-mode error recorded and removed for curl consistency.
zero=float(np.linalg.norm(uh[:,0,0,0]));uh[:,0,0,0]=0.;modes2=np.sum(abs(uh)**2,axis=0);U=V*float(np.sum(modes2));Z=V*float(np.sum(q*modes2));A=V*float(np.sum(q*q*modes2))
edge=(abs(ks[0])>=2/3*np.max(abs(f)))|(abs(ks[1])>=2/3*np.max(abs(f)))|(abs(ks[2])>=2/3*np.max(abs(f)));tail=float(np.sum(q*q*modes2*edge)/max(np.sum(q*q*modes2),1e-300));del modes2
w=real(curl(uh));rho=np.sum(w*w,axis=0)/Z;b=np.log1p(rho/eps);Bentropy=integ(rho*b);C0=integ(rho-eps*b);Be=Bentropy-C0
def grad(v):return np.array([[real(1j*ks[j]*v[i]) for j in range(3)] for i in range(3)])
def pressure(v):
 src=np.zeros_like(rho)
 for i in range(3):
  b0=real(1j*ks[i]*v[i]);src+=b0*b0;del b0
 for i in range(3):
  for j in range(i+1,3):
   a0=real(1j*ks[j]*v[i]);b0=real(1j*ks[i]*v[j]);src+=2*a0*b0;del a0,b0
 ph=ft(src);del src;qmean=float(abs(ph[0,0,0]));np.divide(ph,q,out=ph,where=q>0);ph[0,0,0]=0.;acc=np.zeros_like(rho)
 for i in range(3):
  for j in range(3):acc-=w[i]*real(-ks[i]*ks[j]*ph)*w[j]/Z
 return dict(mean=integ(acc),weighted=integ((b-C0)*acc)/Be,poisson_mean=qmean)
q0=np.zeros_like(w)
for i in range(3):
 for j in range(3):q0[i]+=real(1j*ks[j]*uh[i])*w[j]
P=integ(np.sum(w*q0,axis=0));qq=integ(np.sum(q0*q0,axis=0))
raw=ft(q0);del q0;v1=np.divide(curl(raw),q,out=np.zeros_like(raw),where=q>0);q0mean=float(np.linalg.norm(raw[:,0,0,0]));del raw
Hp=pressure(uh);del uh;gc.collect();Hrr=pressure(v1);Pp=qq+Z*Hp['mean']
res=dict(scope='Finite sampled same compact curl packet on enlarged periodic computational boxes, not exact R3 Poisson nor exact PDE. Full grid modes retained, no extra cutoff. Projection roundoff/tail and domain/resolution sensitivity reported; sampling and product alias not certified.',box_half=B,N=N,dx=2*B/N,L=L,taper=R,b_scale=scale,epsilon=eps,plateau_volume=(2*L)**3,U=U,Z=Z,A=A,P=P,relative_projection=relative_proj,mean_velocity_before_zero=zero,H2_edge=tail,omega_q0_mean=q0mean,qq=qq,Pprime_Euler=Pp,pprime_Euler=Pp/Z,H_pressure=Hp,Hrr_t2_coefficient=Hrr,C0=C0,Be=Be,pressure_positive_rr=Hrr['weighted']>0,pressure_negative_full=Hp['weighted']<0)
json.dump(res,open(out,'w'),sort_keys=True);print('CORE_COMPACT_R3_APPROX_INITIAL',json.dumps(res),flush=True)
