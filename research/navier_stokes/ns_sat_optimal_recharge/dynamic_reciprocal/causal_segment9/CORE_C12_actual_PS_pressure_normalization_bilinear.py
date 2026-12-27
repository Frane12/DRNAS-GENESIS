#!/usr/bin/env python3
"""Actual frozen C12 full-field PS pressure-stock normalization and internal bilinear audit.
Alternative ledger separate from original shifted F. Sampled record, dimensional constants1 for
diagnostic cutoffs only; no R3 gates inferred on torus, no fresh dissipation credit."""
import argparse,json,math,hashlib,gc
from pathlib import Path
import numpy as np
from scipy import fft
from CORE_adverse_pressure_actual_3D_stress import mesh,ft,project
from P4_first100_center_orientation_pair_variation import real,curl,cross,mean
from CORE_actual_passive_origin_pressure_jerk_history import pad,grad,trprod
def low(q,K,logKprime=0.):
 x=q/K**2;m=np.zeros_like(q);m[x<=.25]=1.;mid=(x>.25)&(x<1.);z=(x[mid]-.25)/.75
 a=np.exp(-1/(1-z));b=np.exp(-1/z);m[mid]=a/(a+b);d=np.zeros_like(q)
 d[mid]=m[mid]*(1-m[mid])*(-1/(1-z)**2-1/z**2)*(-2*x[mid]*logKprime/.75)
 return m,d
def dot(a,b):return np.sum(a*b,axis=0)
def adv(v,G):return np.einsum('j...,ij...->i...',v,G)
def norm(x):return float(np.sum(abs(x)**2))
def diag(uh,N,K,L,t,nu,row,M):
 assert L>6*K
 ks,q=mesh(L);Uhat=pad(uh,N,K,L);u=real(Uhat);wh=curl(Uhat,ks);w=real(wh);ut=project(ft(cross(u,w)),ks,q)-nu*q*Uhat
 G=grad(Uhat,ks);Gt=grad(ut,ks);ph0=ft(trprod(G,G));pt0=ft(2*trprod(G,Gt));ph=np.divide(ph0,q,out=np.zeros_like(ph0),where=q>0);pt=np.divide(pt0,q,out=np.zeros_like(pt0),where=q>0);del ph0,pt0,Gt
 U=norm(Uhat);Z=norm(wh);A=float(np.sum(q*q*np.sum(abs(Uhat)**2,axis=0)));Ut=-2*nu*Z;Zt=2*float(np.real(np.sum(q*np.sum(np.conj(Uhat)*ut,axis=0))));At=2*float(np.real(np.sum(q*q*np.sum(np.conj(Uhat)*ut,axis=0))));c=Z/U;ct=c*(Zt/Z-Ut/U)
 rho=dot(w,w)/Z;eps=1/16;b=np.log1p(rho/eps);B=mean(rho*b);C0=mean(rho-eps*b);Be=B-C0;theta=(b-B)/Be;nr=row['norms']
 for key,a in [('U',U),('Z',Z),('A',A),('B',B),('Be',Be),('C0',C0)]:assert abs(a-nr[key])<1e-8*max(1.,abs(a)),(key,a,nr[key])
 # Actual sampled whole saved prefix, not certified continuum running max.
 M=max(M,Z);rec=(abs(Z-M)<=1e-10*max(1.,M) and Zt>0);Mt=Zt if rec else 0.;Kout=(Z*Z/M)**.2;lk=(2*Zt/Z-Mt/M)/5
 ml,mlt=low(q,Kout,lk);mh=1-ml;mht=-mlt
 gl=np.array([real(1j*ks[j]*ml*ph) for j in range(3)]);gh=np.array([real(1j*ks[j]*mh*ph) for j in range(3)]);gp=gh+gl
 hh=np.array([[real(-ks[i]*ks[j]*mh*ph) for j in range(3)] for i in range(3)]);hp=np.array([[real(-ks[i]*ks[j]*ph) for j in range(3)] for i in range(3)])
 Ep=.5*float(np.sum(q*abs(ph)**2));Ept=float(np.sum(q*np.real(np.conj(ph)*pt)));Dp=float(np.sum(q*q*abs(ph)**2))
 Eh=.5*float(np.sum(mh*q*abs(ph)**2));Dh=float(np.sum(mh*q*q*abs(ph)**2));HH2=float(np.sum(mh*mh*q*q*abs(ph)**2));edge=Dh-HH2;mov=.5*float(np.sum(mht*q*abs(ph)**2));Eht=float(np.sum(mh*q*np.real(np.conj(ph)*pt)))+mov
 Dcut=U**(-.6);Bcut=(Z/U**2)**.25;md,_=low(q,Dcut);mb,_=low(q,Bcut);vd=real(Uhat*md);vh=u-vd
 Tfull=adv(u,G);Td=adv(vd,G);Th=adv(vh,G)
 def Cdirect(H,T):return -2*mean(np.einsum('ij...,i...,j...->...',H,u,T))
 C=Cdirect(hp,Tfull);Ch=Cdirect(hh,Tfull);Cd=Cdirect(hh,Td);CH=Cdirect(hh,Th)
 JAA=mean(np.einsum('ij...,il...,jl...->...',hh,G,G));JAAp=mean(np.einsum('ij...,il...,jl...->...',hp,G,G))
 Pex=-2*mean(np.einsum('ij...,j...,i...->...',hh,u,gl));Ep_rhs=C-nu*Dp-2*nu*JAAp;Eh_rhs=Ch-nu*Dh-2*nu*JAA+Pex+mov
 def close(a,b,tag):
  e=abs(a-b)/max(1.,abs(a),abs(b));assert e<5e-8,(tag,a,b,e);return e
 err=dict(E_p=close(Ept,Ep_rhs,'Ep'),E_h=close(Eht,Eh_rhs,'Eh'),donor=close(Ch,Cd+CH,'donor'))
 p_h=real(mh*ph);gradLpl=np.array([real(1j*ks[j]*q*ml*ph) for j in range(3)])
 def first(v,Av,Cv,gx,pl):
  mixed=-mean(pl*dot(v,gradLpl)) if pl is not None else 0.
  strain=mean(np.einsum('i...,ij...,j...->...',gx,Av,gx))
  tr=trprod(Av,G);d=adv(u,G);e=adv(u,Av)
  term=adv(d,Av)+adv(e,G)+tr*u
  re=mean(dot(gx,term));return dict(mixed_low_pressure=mixed,strain=strain,derivative_Reynolds=re,identity_error=close(Cv,mixed+strain+re,'first_gradient'))
 # Full actual pressure has no mixed low-output term; high donor and full donor separate.
 fd=first(u,G,C,gp,None);Gh=grad(Uhat*(1-md),ks);fh=first(vh,Gh,CH,gh,p_h);del Gh
 # Alternative Reynolds leg split (do not simultaneously debit with full high donor).
 CLL=CLH=CHH=0.
 for i in range(3):
  for j in range(3):
   Rhat=ft(u[i]*u[j]);TL=np.zeros_like(rho)
   for l in range(3):TL+=vh[l]*real(1j*ks[l]*mb*Rhat)
   TR=(Th[i]*u[j]+u[i]*Th[j])-TL
   Hlow=real(-ks[i]*ks[j]*mh*mb*ph);Hhigh=hh[i,j]-Hlow
   CLL-=mean(Hlow*TL);CLH-=mean(Hlow*TR+Hhigh*TL);CHH-=mean(Hhigh*TR)
 err['Reynolds_legs']=close(CH,CLL+CLH+CHH,'Reynolds_legs')
 # Actual original entropy PS variables; original shifted F remains separate.
 p=nr['p'];pp=nr['p_prime'];x=nr['x'];xp=nr['x_prime'];Kphys=nr['Kphys'];Kpt=nr['Kphys_prime'];Bet=nr['Bet'];m=A/Z;mt=At/Z-m*Zt/Z;kc=m/c;k=p-nu*m;chi=k/(nu*c);chip=(pp-nu*mt-k*ct/c)/(nu*c)
 Y=x/(nu*c);Yt=(xp-x*ct/c)/(nu*c);kct=kc*(mt/m-ct/c);sp=2*nu*c;xi=1-1/chi if chi>1 else 0.;xit=chip/chi**2 if chi>1 else 0.;kap=.2
 # Actual paired geometry and high transport, single Hess-range Fourier projection.
 QG=np.zeros_like(ph);QV=np.zeros_like(ph);GeoH=VH=0.;lowmean=lowcenter=highmean=highcenter=0.
 for i in range(3):
  for j in range(3):
   aat=sum(G[i,l]*G[j,l] for l in range(3));ww=w[i]*w[j];ge=-aat-(1+(1+kap*Y)*theta)*ww;ve=-(u[i]*Th[j]+u[j]*Th[i])/(2*nu)
   factor=np.divide(ks[i]*ks[j]+np.zeros_like(q),q,out=np.zeros_like(q),where=q>0)
   QG+=factor*ft(ge);QV+=factor*ft(ve);GeoH+=mean(hh[i,j]*ge);VH+=mean(hh[i,j]*ve)
   hi=-hh[i,j]*ww/Z;lo=-(hp[i,j]-hh[i,j])*ww/Z
   lowmean+=mean(lo);lowcenter+=mean(theta*lo);highmean+=mean(hi);highcenter+=mean(theta*hi)
 QW=QG+QV;Hscalar=-q*mh*ph;project_pair=float(np.real(np.sum(np.conj(Hscalar)*QW)))
 err['transport_merge']=close(VH,CH/(2*nu),'transport_merge');err['projection_pair']=close(project_pair,GeoH+VH,'projection_pair')
 neg=-.5*norm(Hscalar-QW);pos=.5*norm(QW);edge_half=-.5*edge;Nh=-.5*Dh+GeoH+VH;err['one_square']=close(Nh,neg+pos+edge_half,'one_square')
 # Pressure normalization (true actual global derivative, no separate dissipation budget).
 phatL=lowmean/(2*nu**2*c**2);yeL=lowcenter/(2*nu**2*c**2);phatH=highmean/(2*nu**2*c**2);yeH=highcenter/(2*nu**2*c**2);z=phatL+yeL+phatH+yeH
 eh=Eh/(2*nu**2*c*Z);ehs=Eht/(4*nu**3*c*c*Z)-(1+2*chi)*eh;F0=kc+Y+kap*Y*Y/2+1/(2*kap);F0s=(kct+Yt+kap*Y*Yt)/sp;Sps=xit/sp*(F0+eh)+xi*(F0s+ehs);It=nr['I_b_prime'];net=It/sp+Sps
 rawR=xi/(2*nu**2*c*c*Z)*Nh-xi*(1+2*chi)*eh
 # Full scalar reaction and spatial source recovered algebraically from actual raw tangent.
 # These Q values are explicitly not independent direct measurement of each spatial IBP contraction.
 De=(nr['Db']+nr['IF']/2)/(c*Be);lam=B/Be;pi=p/(nu*c);ae=1+chi+Y-2*De;bz=2+3*chi-2*De;pit=(pp-p*ct/c)/(nu*c)
 Qphys=(pit+Yt)/sp+(1+chi)*(pi+Y)+.5*((pi+Y)**2+Y*Y)-z
 Qsp=Qphys-(2*kc*Y+(1-lam)*pi*kc+(2*chi-pi)*De+2*De*Y)
 P0raw=lowmean+highmean;zeraw=P0raw+lowcenter+highcenter;de=nu*(nr['Db']+nr['IF']/2)/Be
 RKn=(xp-(zeraw-P0raw)+2*(k+x-2*de)*x)/(2*nu**2*c**2)
 QK=RKn-(kc*Y-lam*pi*kc+(2*chi-pi)*De)
 P0=.5*(pi+Y)**2+.5*Y*Y+(1+chi)*(pi+Y)-chi-2*(kc+De)*Y+(lam-1)*pi*kc-(chi-kc)*De
 P1=(ae-kc+chi)*Y*Y+(lam*pi*kc-(chi-kc)*De)*Y;scalar=xi*(P0+kap*P1);damp=xi*(1+2*chi)*eh;act=xit/sp*(F0+eh)
 pref=xi/(2*nu**2*c*c*Z);pref3=pref/(2*nu)
 Rparts=dict(spatial_Q_recovered=xi*Qsp,spatial_YQK_recovered=xi*kap*Y*QK,low_pressure=xi*(phatL+(1+kap*Y)*yeL),low_donor=pref3*Cd,exchange=pref3*Pex,moving_output=pref3*mov,negative_completed_square=pref*neg,positive_completed_square=pref*pos,negative_edge=pref*edge_half,normalization_reaction=-damp,scalar_reaction=-scalar,activation=act)
 err['PS_total_ledger']=close(net,sum(Rparts.values()),'PS_total_ledger')
 return dict(t=t,N=N,L=L,field_sha=row['field_sha'],scope='Actual same saved finite periodic full pressure and full unfiltered instantaneous tangent; sampled record M and unit cutoff constants, no R3 cutoff-budget certification. Qsp,QKsp recovered algebraically from actual raw tangents, not independent spatial split. One square only, not reserve credit.',U=U,Z=Z,A=A,p=p,c=c,chi=chi,Y=Y,xi=xi,Kc=kc,De=De,cutoffs=dict(K=Kout,D=Dcut,B=Bcut,M_sampled=M,Mprime_diagnostic=Mt,K_log_prime=lk,actual_sampled_growing_record=bool(rec)),pressure_stock=dict(Ep=Ep,Eprime=Ept,full_C=C,full_D=Dp,full_JAA=JAAp,C_minus_4pE=C-4*p*Ep,normalized_physical_derivative=(Ept-Ep*(ct/c+Zt/Z))/(c*Z),Eh=Eh,Ehprime=Eht,Dh=Dh,Hnorm2=HH2,edge=edge,C_h=Ch,C_low_donor=Cd,C_high_donor=CH,JAA=JAA,Pex=Pex,Mmotion=mov),first_gradient_full=fd,first_gradient_high=fh,alternative_Reynolds_legs=dict(LL=CLL,LH=CLH,HH=CHH),joint_geometry=dict(QG_norm2=norm(QG),QV_norm2=norm(QV),signed_cross=2*float(np.real(np.sum(np.conj(QG)*QV))),QW_norm2=norm(QW),pressure_G=GeoH,pressure_transport=VH,actual_signed_Nh=Nh,negative_square=neg,positive_square=pos,negative_edge=edge_half),normalization=dict(eh=eh,eh_s=ehs,pressure_R_after_damp=rawR,scalar_reaction=scalar,normalization_reaction=damp,activation_return=act,Sp=xi*(F0+eh),Sp_s=Sps,Ib_s=It/sp,PS_net_s=net,PS_net_physical=net*sp,original_shifted_F_physical=nr['net_shifted_prime'],signed_terms=Rparts,Qsp_recovered=Qsp,QKsp_recovered=QK),identity_errors=err)
def main():
 a=argparse.ArgumentParser();a.add_argument('actual');a.add_argument('out');a.add_argument('--times',nargs='+',type=float,default=[0.,.3,.6]);a.add_argument('--grid',type=int,required=True);a=a.parse_args()
 root=Path(a.actual);r=json.load(open(root/'report.json'));assert r['nu']==.0002 and abs(r['T']-.6)<1e-13;res=[]
 for t in a.times:
  row=min(r['rows'],key=lambda x:abs(x['t']-t));assert abs(row['t']-t)<1e-13;path=root/'fields'/row['field_file']
  with open(path,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==row['field_sha']
  with np.load(path) as f:u=f['uh']
  M=max(x['norms']['Z'] for x in r['rows'] if x['t']<=t+1e-13)
  d=diag(u,r['N'],(r['N']-1)//3,a.grid,t,r['nu'],row,M);res.append(d);print('C12_ACTUAL_FULL_PS_BILINEAR',json.dumps(d),flush=True);gc.collect()
 json.dump(dict(seed=r['seed'],rows=res),open(a.out,'w'),sort_keys=True)
if __name__=='__main__':main()
