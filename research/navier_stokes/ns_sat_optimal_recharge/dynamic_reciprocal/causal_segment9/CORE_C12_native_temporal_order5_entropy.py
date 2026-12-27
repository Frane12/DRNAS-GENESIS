#!/usr/bin/env python3
"""Actual native Galerkin time-series coefficients through order5, full entropy algebra.
Exact-in-form recurrence, numerical FFT/cubature, not full unfiltered PDE or validated Taylor remainder."""
import argparse,json,math,hashlib,gc
from pathlib import Path
import numpy as np
from scipy import fft
from CORE_adverse_pressure_actual_3D_stress import mesh,ft,project,canonical
from P4_first100_center_orientation_pair_variation import real,curl,cross,mean
from CORE_actual_passive_origin_pressure_jerk_history import pad
D=5
def add(a,b):return [x+y for x,y in zip(a,b)]
def scale(a,s):return [s*x for x in a]
def mul(a,b):return [sum(a[j]*b[n-j] for j in range(n+1)) for n in range(D+1)]
def inv(a):
 b=[1/a[0]]
 for n in range(1,D+1):b.append(-sum(a[j]*b[n-j] for j in range(1,n+1))/a[0])
 return b
def div(a,b):return mul(a,inv(b))
def derivative(a):return [(n+1)*a[n+1] for n in range(D)]+[0.]
def log(a):
 b=mul(derivative(a),inv(a))
 return [np.log(a[0])]+[b[n-1]/n for n in range(1,D+1)]
def const(c):return [c]+[0.]*D
def spec_moment(uc,q,power):
 return [float(np.real(sum(np.sum(q**power*np.sum(np.conj(uc[j])*uc[n-j],axis=0)) for j in range(n+1)))) for n in range(D+1)]
def native_series(u,nu,N,K):
 ks,q=mesh(N);mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(k)<=K for k in ks)));uc=[u];ur=[real(u)];wr=[real(curl(u,ks))]
 for n in range(D):
  adv=np.zeros_like(ur[0])
  for j in range(n+1):adv+=cross(ur[j],wr[n-j])
  rhs=project(ft(adv),ks,q);rhs[:,~mask]=0.
  x=(rhs-nu*q*uc[n])/(n+1);uc.append(x);ur.append(real(x));wr.append(real(curl(x,ks)))
 return uc
def physical_series(uc,nu,N,K,L):
 ks,q=mesh(N);U=spec_moment(uc,q,0);Z=spec_moment(uc,q,1);A=spec_moment(uc,q,2)
 up=[pad(u,N,K,L) for u in uc];kk,Q=mesh(L);wh=[curl(u,kk) for u in up]
 w=[[real(a[i]) for a in wh] for i in range(3)]
 w2=const(0.)
 for i in range(3):w2=add(w2,mul(w[i],w[i]))
 rho=div(w2,Z);r=add(rho,const(1/16));b=log(scale(r,16.));B=[mean(x) for x in mul(rho,b)]
 stretch=const(0.)
 for i in range(3):
  for j in range(3):
   g=[real(1j*kk[j]*u[i]) for u in up]
   stretch=add(stretch,mul(mul(w[i],w[j]),g));del g
 P=[mean(x) for x in stretch];j=div(stretch,Z);p=div(P,Z);Cp=[mean(x) for x in mul(b,j)];Cp=add(Cp,scale(mul(p,B),-1.));del stretch,j
 dw2=const(0.);gr2=const(0.)
 for a in range(3):
  wr=const(0.)
  for i in range(3):
   d=[real(1j*kk[a]*u[i]) for u in wh];dw2=add(dw2,mul(d,d));wr=add(wr,mul(w[i],d));del d
  g=scale(div(wr,Z),2.);gr2=add(gr2,mul(g,g));del g,wr
 Db=[mean(x) for x in mul(b,div(dw2,Z))];IF=[mean(x) for x in div(gr2,r)];del dw2,gr2
 c=div(Z,U);m=div(A,Z);Kphys=add(Cp,scale(add(add(mul(m,B),Db),scale(IF,.5)),nu))
 chi=div(add(p,scale(m,-nu)),scale(c,nu));X=div(Kphys,scale(mul(c,B),nu));xi=add(const(1.),scale(inv(chi),-1.))
 # Strict local chi>1,z<0 verified against actual original report; not a claim about future.
 S=mul(xi,add(add(X,scale(mul(X,X),.1)),const(2.5)))
 It=mul(xi,add(derivative(chi),mul(chi,scale(c,2*nu))))
 F=add(It,derivative(S));product_rate=derivative(add(log(U),log(Z)))
 out=dict(U=U,Z=Z,A=A,P=P,B=B,Cp=Cp,Db=Db,IF=IF,Kphys=Kphys,chi=chi,X=X,xi=xi,Splus=S,net=F[:D],product_log_rate=product_rate[:D],small_Z_gate=add(Z,const(-nu*nu/52))[:D])
 return {k:[float(x) for x in v] for k,v in out.items()}
def main():
 a=argparse.ArgumentParser();a.add_argument('actual');a.add_argument('out');a.add_argument('--grid',type=int,required=True);a=a.parse_args()
 root=Path(a.actual);r=json.load(open(root/'report.json'));assert r['T']==.6 and r['nu']==.0002;row=r['rows'][-1];assert row['t']==.6 and row['chi']>1 and row['z']<0
 path=root/'fields'/row['field_file']
 with open(path,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==row['field_sha']
 with np.load(path) as a0:u=a0['uh']
 N=r['N'];K=r['K'];assert N>3*K and a.grid>3*K;uc=native_series(u,r['nu'],N,K);out=physical_series(uc,r['nu'],N,K,a.grid)
 F0=row['sprime']*row['net_shifted'];f0=(row['chi']-1)*row['sprime'];err=max(abs(out['net'][0]-F0)/max(1.,abs(F0)),abs(out['product_log_rate'][0]-f0)/max(1.,abs(f0)),abs(out['chi'][0]-row['chi'])/max(1.,abs(row['chi'])),abs(out['X'][0]-row['X'])/max(1.,abs(row['X'])))
 assert err<1e-6,(err,F0,out['net'][0],f0,out['product_log_rate'][0])
 q=dict(scope='Actual native Galerkin projected temporal Taylor coefficients u^[0..5] (coefficients of t^n, derivatives=n! coefficient), numerical FFT-dealiased recurrence and entropy cubature; local active chi>1,z<0 branch checked. No full unfiltered PDE higher jet, validated Taylor remainder, or assumed future activation.',field_sha=r['field_sha'],actual_file_sha=row['field_sha'],t0=row['t'],nu=r['nu'],N=N,dt=r['dt'],grid=a.grid,local_chi=row['chi'],local_z=row['z'],actual_tangent_zero_errors=err,coefficients=out)
 json.dump(q,open(a.out,'w'),sort_keys=True);print('C12_ACTUAL_NATIVE_TEMPORAL_ORDER5',json.dumps(q),flush=True)
if __name__=='__main__':main()
