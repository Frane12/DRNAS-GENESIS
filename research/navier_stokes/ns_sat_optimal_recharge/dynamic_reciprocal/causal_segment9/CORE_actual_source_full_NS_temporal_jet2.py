#!/usr/bin/env python3
"""Actual full NS second temporal jet of original shifted I+S physical net.
Only strict active chi>1, z!=0; no finite-time sign/regularity claim."""
import json,sys,math,hashlib,gc
from pathlib import Path
import numpy as np
from scipy import fft
from CORE_adverse_pressure_actual_3D_stress import mesh,ft,project
from P4_first100_center_orientation_pair_variation import real,curl,cross,mean
EPS=1/16
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def sub(a,b):return add(a,neg(b))
def scale(a,c):return tuple(c*x for x in a)
def mul(a,b):return (a[0]*b[0],a[1]*b[0]+a[0]*b[1],a[2]*b[0]+2*a[1]*b[1]+a[0]*b[2])
def inv(a):return (1/a[0],-a[1]/a[0]**2,2*a[1]**2/a[0]**3-a[2]/a[0]**2)
def div(a,b):return mul(a,inv(b))
def log(a):return (np.log(a[0]),a[1]/a[0],a[2]/a[0]-(a[1]/a[0])**2)
def const(a):return (a,0.,0.)
def jmean(a):return tuple(mean(x) for x in a)
def dot(a,b):
 return (np.sum(a[0]*b[0],axis=0),np.sum(a[1]*b[0]+a[0]*b[1],axis=0),np.sum(a[2]*b[0]+2*a[1]*b[1]+a[0]*b[2],axis=0))
def comp(a,i):return tuple(x[i] for x in a)
def load_snap(root,row):
 f=root/'fields'/row['field_file']
 with open(f,'rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==row['field_sha']
 with np.load(f) as z:return z['uh']
def physical_jet2(uh,N,K,t,nu):
 Nd=((8*K+1+15)//16)*16;ks,q=mesh(Nd);kh=fft.fftfreq(N,1/N).astype(int);idx=np.flatnonzero(abs(kh)<=K)
 u0=np.zeros((3,Nd,Nd,Nd),complex);u0[:,kh[idx,None,None]%Nd,kh[None,idx,None]%Nd,kh[None,None,idx]%Nd]=uh[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]
 def clip(a,order):
  mask=(abs(ks[0])>order*K)|(abs(ks[1])>order*K)|(abs(ks[2])>order*K)
  tail=float(np.sum(abs(a[...,mask])**2));assert math.sqrt(tail/max(float(np.sum(abs(a)**2)),1e-300))<1e-9
  a[...,mask]=0.;return a
 wh0=curl(u0,ks);v0=real(u0);w0=real(wh0);u1=project(clip(ft(cross(v0,w0)),2),ks,q)-nu*q*u0
 wh1=curl(u1,ks);v1=real(u1);w1=real(wh1);u2=project(clip(ft(cross(v1,w0)+cross(v0,w1)),3),ks,q)-nu*q*u1
 del v0,v1
 wh2=curl(u2,ks);w2=real(wh2);us=(u0,u1,u2);ws=(w0,w1,w2);wh=(wh0,wh1,wh2)
 def mom(weight):
  return (float(np.sum(weight*np.sum(abs(u0)**2,axis=0))),float(2*np.real(np.sum(weight*np.sum(np.conj(u0)*u1,axis=0)))),float(2*np.real(np.sum(weight*np.sum(np.conj(u0)*u2+abs(u1)**2,axis=0)))))
 U,Z,A=mom(1.),mom(q),mom(q*q)
 rho=div(dot(ws,ws),Z);r=add(rho,const(EPS));b=log(scale(r,1/EPS));B=jmean(mul(rho,b));C0=jmean(sub(rho,scale(b,EPS)));Be=sub(B,C0)
 density=dict(rho_volume_quantiles={str(k):float(v) for k,v in zip((50,90,99,99.9),np.percentile(rho[0],(50,90,99,99.9)))},rho_grid_max=float(np.max(rho[0])),omega_grid_max=math.sqrt(float(np.max(rho[0]))*Z[0]),rho_mass_above={str(k):mean(rho[0]*(rho[0]>=k)) for k in (1,4,16,64)},rho_volume_above={str(k):mean(rho[0]>=k) for k in (1,4,16,64)},scale_c=Z[0]/U[0],scale_m=A[0]/Z[0],scope='Sampled padded-grid density proxies, not certified L∞')
 # Full stretch and pressure Poisson temporal jets with ordered pairs, no missing tensor terms.
 pfield=const(0.);tr=const(0.)
 for i in range(3):
  for j in range(3):
   gij=tuple(real(1j*ks[j]*v[i]) for v in us);gji=tuple(real(1j*ks[i]*v[j]) for v in us)
   pfield=add(pfield,mul(mul(comp(ws,i),comp(ws,j)),gij))
   tr=add(tr,mul(gij,gji))
   del gij,gji
 P=jmean(pfield);jfield=div(pfield,Z);p=div(P,Z);Cp=jmean(mul(b,sub(jfield,mul(p,rho))))
 assert abs(Z[1]-2*(P[0]-nu*A[0]))<1e-9*max(1.,abs(Z[1]))
 assert abs(Z[2]-2*(P[1]-nu*A[1]))<1e-8*max(1.,abs(Z[2]))
 del pfield,jfield
 ph=[]
 for n,v in enumerate(tr):
  h=clip(ft(v),2+n);ph.append(np.divide(h,q,out=np.zeros_like(h),where=q>0))
 del tr,h,v
 zp=const(0.)
 for i in range(3):
  for j in range(3):
   hp=tuple(real(-ks[i]*ks[j]*v) for v in ph)
   zp=sub(zp,mul(mul(comp(ws,i),comp(ws,j)),hp));del hp
 zp=div(zp,Z);p0=jmean(zp);pw=jmean(mul(sub(b,B),zp))
 del zp,ph
 dsum=const(0.);gr2=const(0.)
 for l in range(3):
  dw=tuple(real(1j*ks[l]*v) for v in wh);dsum=add(dsum,dot(dw,dw));g=scale(div(dot(ws,dw),Z),2);gr2=add(gr2,mul(g,g));del dw,g
 Db=jmean(mul(b,div(dsum,Z)));I=jmean(div(gr2,r))
 m=div(A,Z);c=div(Z,U);Kphys=add(Cp,scale(add(add(mul(m,B),Db),scale(I,.5)),nu))
 Ynet=sub(P,scale(A,nu));chi=div(Ynet,scale(mul(c,Z),nu));X=div(Kphys,scale(mul(c,B),nu));z=div(add(p0,div(pw,B)),scale(mul(c,c),2*nu*nu));sprime=scale(c,2*nu)
 f=mul(sub(chi,const(1.)),sprime) # signed physical log(UZ)′ and its tangent, even inactive
 active=chi[0]>1;regular=(chi[0]!=1 and z[0]!=0)
 xi=sub(const(1.),inv(chi)) if active else const(0.);H=add(z if z[0]>0 else const(0.),scale(mul(X,X),.5));Splus=mul(xi,add(add(X,scale(H,.2)),const(2.5)));G1=sub(sub(chi,const(1.)),log(chi)) if active else const(0.)
 physical_net=G1[1]+(f[0] if active else 0)+Splus[1] if regular else None;physical_net_prime=G1[2]+(f[1] if active else 0)+Splus[2] if regular else None
 return dict(t=t,Nd=Nd,U=U,Z=Z,A=A,P=P,B=B,Be=Be,C0=C0,density=density,Cp=Cp,K=Kphys,c=c,chi=chi,X=X,z=z,p0=p0,pw=pw,Splus=Splus,G1=G1,f=f,net_physical=physical_net,net_physical_prime=physical_net_prime,net_s=(physical_net/sprime[0] if regular else None),sprime=sprime,active=active,regular_jet=regular,scope='Actual full PDE first/second field jet and pressure Poisson jet, exact-in-form floating on padded complete support; no rigorous temporal remainder.')
def main():
 root=Path(sys.argv[1]);r=json.load(open(root/'report.json'));times=[float(x) for x in sys.argv[3:]];rows=[]
 for t in times:
  row=next(x for x in r['rows'] if abs(x['t']-t)<1e-12);u=load_snap(root,row);d=physical_jet2(u,r['N'],r['K'],t,r['nu']);d['field_sha']=row['field_sha'];d['native_net_s']=row['net_shifted'];d['net_s_relative_error']=(abs(d['net_s']-row['net_shifted'])/max(1.,abs(row['net_shifted'])) if d['regular_jet'] else None)
  if d['regular_jet']:assert d['net_s_relative_error']<2e-6,(d,row['net_shifted'])
  rows.append(d);print('ACTUAL_SOURCE_FULL_JET2',json.dumps(d),flush=True);gc.collect()
 json.dump(dict(field_sha=r['field_sha'],N=r['N'],nu=r['nu'],T=r['T'],rows=rows),open(sys.argv[2],'w'),sort_keys=True)
if __name__=='__main__':main()
