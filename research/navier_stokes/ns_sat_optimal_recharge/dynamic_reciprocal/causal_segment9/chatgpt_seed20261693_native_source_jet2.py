#!/usr/bin/env python3
"""Actual native Galerkin temporal jet2 on original seed20261693.
Same existing projector, no extra cutoff. This is NOT the full unfiltered PDE
second jet; projection error and independent space/time controls must be kept."""
import json,sys,math,gc,tempfile,os
from pathlib import Path
import numpy as np
from scipy import fft
from chatgpt_seed20261693_independent_history import mesh,ft,inv,curl,cross,project,mask_for,halfweight,hashfile,NU
from CORE_actual_source_full_NS_temporal_jet2 import add,sub,mul,div,scale,log,inv as jinv,const,jmean
def native_jet(v,N):
 ks,q,safe=mesh(N);mask=mask_for(N,ks)
 def rhs(v):
  a=inv(v,N);w=inv(curl(v,ks),N);raw=ft(cross(a,w));return project(raw,ks,safe,mask)-NU*q*v
 v1=rhs(v);a,b=inv(v,N),inv(v1,N);w0,w1=inv(curl(v,ks),N),inv(curl(v1,ks),N)
 v2=project(ft(cross(b,w0)+cross(a,w1)),ks,safe,mask)-NU*q*v1
 return (v,v1,v2),ks,q
def phys(v,N,L,t,work):
 vs,kn,qn=native_jet(v,N);ks,q,safe=mesh(L);wgt=halfweight(N)[None,None,None,:];norm=N**6
 def mom(weight):
  weight=weight*wgt
  return (float(np.sum(weight*abs(vs[0])**2))/norm,2*float(np.real(np.sum(weight*np.conj(vs[0])*vs[1])))/norm,2*float(np.real(np.sum(weight*(np.conj(vs[0])*vs[2]+abs(vs[1])**2))))/norm)
 U,Z,A=mom(1.),mom(qn),mom(qn*qn)
 def lift1(v):
  x=np.zeros((L,L,L//2+1),complex);q=L//2-N//2;x[q:q+N,q:q+N,:N//2+1]=fft.fftshift(v,axes=(0,1))*(L/N)**3;return fft.ifftshift(x,axes=(0,1))
 def field(v):return inv(lift1(v),L)
 ws=np.memmap(Path(work)/'omega.bin',mode='w+',dtype='float64',shape=(3,3,L,L,L))
 wh=tuple(curl(v,kn) for v in vs)
 for a in range(3):
  for i in range(3):ws[a,i]=field(wh[a][i])
 ws.flush()
 def wc(i):return tuple(ws[a,i] for a in range(3))
 # First/second full pressure jet of *native projected* time derivatives.
 pfield=const(0.);tr=const(0.)
 for i in range(3):
  for j in range(3):
   gij=tuple(field(1j*kn[j]*v[i]) for v in vs);gji=tuple(field(1j*kn[i]*v[j]) for v in vs)
   pfield=add(pfield,mul(mul(wc(i),wc(j)),gij));tr=add(tr,mul(gij,gji));del gij,gji
 P=jmean(pfield)
 assert abs(Z[1]-2*(P[0]-NU*A[0]))<1e-8*max(1.,abs(Z[1]))
 assert abs(Z[2]-2*(P[1]-NU*A[1]))<1e-7*max(1.,abs(Z[2]))
 rho=div(add(add(mul(wc(0),wc(0)),mul(wc(1),wc(1))),mul(wc(2),wc(2))),Z);r=add(rho,const(1.));b=log(r);B=jmean(mul(rho,b));C0=jmean(sub(rho,b));Be=sub(B,C0)
 dens=dict(rho_grid_max=float(np.max(rho[0])),omega_grid_max=math.sqrt(float(np.max(rho[0]))*Z[0]),rho_volume_quantiles={str(k):float(x) for k,x in zip((50,90,99,99.9),np.percentile(rho[0],(50,90,99,99.9)))},scope='Sampled padded-grid density/max proxies, not certified continuum sup')
 p=div(P,Z);Cp=jmean(mul(b,sub(div(pfield,Z),mul(p,rho))));del pfield
 ph=[]
 for a in tr:
  h=ft(a)/safe;h[0,0,0]=0.;ph.append(h)
 del tr,a,h
 zp=const(0.)
 for i in range(3):
  for j in range(3):
   hp=tuple(inv(-ks[i]*ks[j]*v,L) for v in ph);zp=sub(zp,mul(mul(wc(i),wc(j)),hp));del hp
 zp=div(zp,Z);p0=jmean(zp);pw=jmean(mul(sub(b,B),zp));del zp,ph
 dsum=const(0.);gr2=const(0.)
 for l in range(3):
  g=const(0.)
  for i in range(3):
   dw=tuple(field(1j*kn[l]*v[i]) for v in wh);dsum=add(dsum,mul(dw,dw));g=add(g,mul(wc(i),dw));del dw
  g=scale(div(g,Z),2.);gr2=add(gr2,mul(g,g));del g
 Db=jmean(mul(b,div(dsum,Z)));I=jmean(div(gr2,r))
 m=div(A,Z);c=div(Z,U);K=add(Cp,scale(add(add(mul(m,B),Db),scale(I,.5)),NU))
 Ynet=sub(P,scale(A,NU));chi=div(Ynet,scale(mul(c,Z),NU));X=div(K,scale(mul(c,B),NU));z=div(add(p0,div(pw,B)),scale(mul(c,c),2*NU*NU));sp=scale(c,2*NU);f=mul(sub(chi,const(1.)),sp)
 active=chi[0]>1;regular=chi[0]!=1 and z[0]!=0;xi=sub(const(1.),jinv(chi)) if active else const(0.)
 H=add(z if z[0]>0 else const(0.),scale(mul(X,X),.5));S=mul(xi,add(X,scale(H,.2)));Splus=add(S,scale(xi,2.5));G1=sub(sub(chi,const(1.)),log(chi)) if active else const(0.)
 def source(S):
  return (G1[1]+(f[0] if active else 0)+S[1],G1[2]+(f[1] if active else 0)+S[2]) if regular else (None,None)
 F,Fp=source(S);Fs,Fps=source(Splus)
 del ws;gc.collect()
 return dict(scope='Exact-in-form original finite Galerkin projected temporal jet, same native cut; NOT an unfiltered full PDE second derivative. Numerical pad approximates log integrals, compare native independent resolution/time.',t=t,N=N,L=L,U=U,Z=Z,A=A,P=P,B=B,Be=Be,Cp=Cp,K=K,c=c,m=m,chi=chi,X=X,z=z,p0=p0,pw=pw,S=S,Splus=Splus,G1=G1,f=f,F=F,Fprime=Fp,Fshift=Fs,Fshiftprime=Fps,active=active,regular_jet=regular,density=dens)
def main():
 root=Path(sys.argv[1]);r=json.load(open(root/'report.json'));args=sys.argv[3:];L=int(1.5*r['N']);
 if args and args[0].startswith('--grid='):L=int(args.pop(0).split('=')[1])
 assert L%2==0 and L>4*((r['N']-1)//3) and L>=r['N'];times=[float(x) for x in args];rows=[]
 for t in times:
  prev=next(x for x in r['rows'] if abs(x['t']-t)<1e-12);pth=root/'fields'/prev['field_file'];assert hashfile(pth)==prev['field_sha']
  with np.load(pth) as d:v=d['v']
  with tempfile.TemporaryDirectory() as work:d=phys(v,r['N'],L,t,work)
  d['field_sha']=prev['field_sha'];err={k:abs(d[k][0]-prev[k])/max(1.,abs(prev[k])) for k in ('U','Z','A','P','B','Cp','K','chi','X','z','S')};assert max(err.values())<1e-7,(d,err)
  d['original_scalar_checks']=err;rows.append(d);print('SEED20261693_NATIVE_SOURCE_JET2',json.dumps(d),flush=True);gc.collect()
 json.dump(dict(seed=20261693,N=r['N'],nu=r['nu'],T=r['T'],rows=rows),open(sys.argv[2],'w'),sort_keys=True)
if __name__=='__main__':main()
