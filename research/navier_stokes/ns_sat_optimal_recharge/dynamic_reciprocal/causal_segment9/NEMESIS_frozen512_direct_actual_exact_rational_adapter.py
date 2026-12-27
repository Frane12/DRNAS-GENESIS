#!/usr/bin/env python3
"""Independent full 7+5 signed spatial contractions on frozen finite Fourier fields.
Raw units retained for every viscosity, Euler never divided by nu. Full analytic-in-form
instantaneous unfiltered temporal tangent is independent of weighted spatial law.
Numerical quadrature controls, not outward-rounded continuum intervals."""
import argparse,hashlib,json,math,gc
from pathlib import Path
import numpy as np
from scipy import fft
from CORE_adverse_pressure_actual_3D_stress import mesh,ft,project,canonical,embed
from P4_first100_center_orientation_pair_variation import real,curl,cross,mean
from CORE_four_mode_passive_pressure_full_IBP import grad,trprod
NU=[.01,.0001,1e-6,1e-8,0.]
def dot(a,b):return np.sum(a*b,axis=0)
def meanv(x):return float(np.mean(x))
def diag(modes,L,eps=1/16):
 k,q=mesh(L);v=embed(modes,L);u=real(v);wh=curl(v,k);w=real(wh);G=grad(v,k);S=.5*(G+np.swapaxes(G,0,1));qw=np.einsum('ij...,j...->i...',S,w)
 U=meanv(dot(u,u));Z=meanv(dot(w,w));A=float(np.sum(q*q*np.sum(abs(v)**2,axis=0)));assert U>0 and Z>0
 c=Z/U;m=A/Z;p=meanv(dot(w,qw))/Z;rho=dot(w,w)/Z;r=rho+eps;b=np.log1p(rho/eps);B=meanv(rho*b);C0=meanv(rho-eps*b);Be=B-C0;lam=B/Be
 j=dot(w,qw)/Z;dj=j-p*rho;vs=qw-p*w;W=b-B;weight=b-C0
 dw=grad(wh,k);dq=grad(ft(qw),k);d=np.sum(dw*dw,axis=(0,1))/Z;dr=2*np.einsum('i...,ij...->j...',w,dw)/Z;gv=dr/r
 divF=np.zeros_like(w);Hessw=np.zeros_like(rho);Hessv=np.zeros_like(rho);Lapv=np.zeros_like(rho)
 for a in range(3):
  for l in range(3):
   ddw=real(-k[a]*k[l]*wh);ddu=real(-k[a]*k[l]*v);divF+=dw[a,l]*ddu
   Hessw+=dot(ddw,ddw)/Z
   ddr=2*(dot(dw[:,a],dw[:,l])+dot(w,ddw))/Z;ddv=ddr/r-dr[a]*dr[l]/r**2
   Hessv+=ddv*ddv
   if a==l:Lapv+=ddv
 V=dict(weighted_vorticity_Hessian=meanv(-2*(b+B)*Hessw),Fisher_Hessian=meanv(-r*Hessv),density_gradient_cross=meanv(4*d*Lapv),density_log_gradient=meanv(2*d*dot(gv,gv)),density_square=meanv(-2*d*d/r))
 mix=np.sum(dw*dq,axis=(0,1));strain=np.einsum('ij...,ik...,kj...->...',dw,dw,G)
 Db=meanv(b*d);IF=meanv(dot(dr,dr)/r);Cp=meanv(W*j);D=Db+IF/2
 ph0=ft(trprod(G,G));ph=np.divide(ph0,q,out=np.zeros_like(ph0),where=q>0);hp=np.array([[real(-k[i]*k[j]*ph) for j in range(3)] for i in range(3)])
 zp=-np.einsum('i...,ij...,j...->...',w,hp,w)/Z;P0=meanv(zp);PW=meanv(W*zp);zraw=P0+PW/Be
 N=project(ft(cross(u,w)),k,q)
 rows=[]
 for nu in NU:
  kk=p-nu*m;h=j-kk*rho
  vterms={x:nu*nu*y for x,y in V.items()}
  terms={}
  for name,ww,coeff in [('Qsp',weight,2*nu*(B+C0)/Z),('QKsp',W,4*nu*B/Z)]:
   t=dict(centered_stretching_variance=meanv(ww*dot(vs,vs))/Z,physical_directional=2*meanv(h*h/r),mixed_div_FJ=-2*nu/Z*meanv(ww*dot(w,divF)),mixed_gradient_q=coeff*meanv(mix),weighted_strain=-2*nu/Z*meanv((b+B)*strain),Fisher_strain=-nu*meanv(r*np.einsum('i...,ij...,j...->...',gv,S,gv)),Fisher_viscous_total=sum(vterms.values()))
   terms[name]=dict(raw=t,raw_sum=sum(t.values()),normalized=(sum(t.values())/(2*nu*nu*c*c*Be) if nu else None))
  # Independent full unfiltered instantaneous temporal evaluation.
  ut=N-nu*q*v;wt_hat=curl(ut,k);wt=real(wt_hat);dwt=grad(wt_hat,k);Gt=grad(ut,k);St=.5*(Gt+np.swapaxes(Gt,0,1));qwt=np.einsum('ij...,j...->i...',St,w)+np.einsum('ij...,j...->i...',S,wt)
  Ut=2*meanv(dot(u,real(ut)));Zt=2*meanv(dot(w,wt));At=2*meanv(np.sum(dw*dwt,axis=(0,1)))
  Pt=meanv(dot(wt,qw)+dot(w,qwt));pp=Pt/Z-p*Zt/Z;mt=At/Z-m*Zt/Z;ct=c*(Zt/Z-Ut/U)
  rhot=2*dot(w,wt)/Z-rho*Zt/Z;bt=rhot/r;Bt=meanv(rhot*b+rho*bt);C0t=meanv(rhot-eps*bt);Bet=Bt-C0t
  jt=(dot(wt,qw)+dot(w,qwt))/Z-j*Zt/Z;Cpt=meanv((bt-Bt)*j+W*jt)
  dtf=2*np.sum(dw*dwt,axis=(0,1))/Z-d*Zt/Z;Dpt=meanv(bt*d+b*dtf)
  drt=2*(np.einsum('i...,ij...->j...',wt,dw)+np.einsum('i...,ij...->j...',w,dwt))/Z-dr*Zt/Z
  IFt=meanv(2*dot(dr,drt)/r-dot(dr,dr)*rhot/r**2)
  Kphys=Cp+nu*(m*B+D);Kpt=Cpt+nu*(mt*B+m*Bt+Dpt+IFt/2);x=Kphys/Be;xp=(Kpt-x*Bet)/Be
  # Independent raw identities K' and p' give same complete Q numerators, without nu division.
  de=nu*D/Be
  RKn_raw=Kpt-PW+2*kk*Kphys
  QK_raw=RKn_raw-(2*nu*m*Kphys-2*nu*p*m*B+(4*kk-2*p)*nu*D)
  # Qsp = QK plus Be*(p'−P0+p²−2νmp) with corresponding common gradient shift.
  Qsp_raw=QK_raw+Be*(pp-P0+p*p-2*nu*m*p)
  errs={}
  for name,z in [('Qsp',Qsp_raw),('QKsp',QK_raw)]:
   actual=terms[name]['raw_sum'];errs[name]=abs(actual-z)/max(1.,abs(actual),abs(z));terms[name]['independent_tangent_raw']=z
  # Pressure jerk for original B-normalized shifted F, separate from entropy PS.
  p_t0=ft(2*trprod(G,Gt));p_t=np.divide(p_t0,q,out=np.zeros_like(p_t0),where=q>0)
  hpt=np.array([[real(-k[i]*k[j]*p_t) for j in range(3)] for i in range(3)])
  zpt=-(2*np.einsum('i...,ij...,j...->...',wt,hp,w)+np.einsum('i...,ij...,j...->...',w,hpt,w))/Z-zp*Zt/Z
  P0t=meanv(zpt);PWt=meanv((bt-Bt)*zp+W*zpt)
  physical=dict(p=p,p_prime=pp,x=x,x_prime=xp,raw_geometric_rate=p+x,raw_geometric_prime=pp+xp,Qgeom=(p+x)**2+x*x,z_e_raw=zraw,z_e_raw_prime=P0t+(PWt-PW*Bet/Be)/Be,P0=P0,PW=PW,Kphys=Kphys,Kphys_prime=Kpt,product_log_rate=Ut/U+Zt/Z,Zprime=Zt,Aprime=At,pressure_Jraw=P0t+(PWt-PW*Bet/Be)/Be+(2*kk+2*x-4*de)*zraw)
  alpha=None
  if nu:
   chi=kk/(nu*c);chip=(pp-nu*mt-kk*ct/c)/(nu*c);X=Kphys/(nu*c*B);Xt=(Kpt-Kphys*(ct/c+Bt/B))/(nu*c*B);z=(P0+PW/B)/(2*nu*nu*c*c)
   zt=(P0t+(PWt-PW*Bt/B)/B)/(2*nu*nu*c*c)-2*z*ct/c
   xi=1-1/chi if chi>1 else 0.;xit=chip/chi**2 if chi>1 else 0.;Splus=xi*(X+.2*(max(z,0)+X*X/2)+2.5)
   # At exact threshold or pressure zero do not claim derivative of clips.
   F=None
   if chi!=1 and z!=0:
    It=xi*(chip+2*nu*c*chi);F=It+xit*(X+.2*(max(z,0)+X*X/2)+2.5)+xi*(Xt+.2*((zt if z>0 else 0.)+X*Xt))
   alpha=dict(chi=chi,chi_prime=chip,xi=xi,X=X,Xprime=Xt,z=z,zprime=zt,Splus=Splus,F=F,active=chi>1)
  rows.append(dict(nu=nu,terms=terms,Fisher=vterms,raw_tangent_relative=errs,physical=physical,alpha=alpha))
 return dict(L=L,U=U,Z=Z,A=A,p=p,B=B,C0=C0,Be=Be,Fisher_unscaled=V,rows=rows)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('manifest');ap.add_argument('out');ap.add_argument('--index',type=int,required=True);ap.add_argument('--shards',type=int,default=16);a=ap.parse_args();obj=json.load(open(a.manifest));base=Path(a.manifest).parent; fields=[]
 assert obj['count']==512 and obj['panel_sha']=='862f3c9430e11e37340198fc42b417ce8900cc56dc0bd1cf02e8b3323bf3aa69' and obj['epsilon']==1/16 and obj['nu_ladder']==NU
 for shard in obj['shards']:
  sh=json.load(open(base/shard['file']));assert sh['sha']==shard['sha'] and len(sh['fields'])==shard['count']==64
  assert canonical([[x['id'],x['field_sha']] for x in sh['fields']])==shard['sha'];fields+=sh['fields']
 assert canonical([[x['family'],x['sha']] for x in obj['shards']])==obj['panel_sha']
 from fractions import Fraction
 for seed in fields:
  exact=seed['exact_modes'];assert seed['field_sha']==canonical(exact) and seed['epsilon']==1/16 and seed['nu_ladder']==NU
  actual=[[k,[[float(Fraction(z)) for z in v] for v in vv]] for k,vv in exact]
  original=seed['modes'];assert len(actual)==len(original);ulps=0.
  for (k,v),(kk,w) in zip(actual,original):
   assert k==kk
   for vv,ww in zip(v,w):
    for x,y in zip(vv,ww):
     delta=abs(x-y)/max(math.ulp(x),math.ulp(y));ulps=max(ulps,delta);assert delta<=2,('input display conversion',seed['id'],x,y,delta)
  seed['numeric_conversion_max_ulp']=ulps;seed['modes']=actual
  d={tuple(k):[[Fraction(z) for z in v] for v in vv] for k,vv in exact}
  for k,vv in d.items():
   assert all(sum(Fraction(k[i])*vv[i][j] for i in range(3))==0 for j in range(2));assert d[tuple(-x for x in k)]==[[z[0],-z[1]] for z in vv]
 assert len({seed['field_sha'] for seed in fields})==512
 assert len(fields)==512 and 0<=a.index<a.shards,('manifest schema',obj.keys(),len(fields))
 output=[]
 for index,seed in enumerate(fields):
  if index%a.shards!=a.index:continue
  # Field schema must contain actual Fourier coefficients, not generators.
  modes=seed['modes'];key=seed['field_sha'];assert key==canonical(seed['exact_modes'])
  K=max(max(abs(x) for x in k) for k,_ in modes);L=max(32,((6*K+1+7)//8)*8);L2=max(48,((1.5*L+7)//8)*8);L2=int(L2)
  try:
   if L2>160:raise RuntimeError('predeclared full padded grid resource unresolved')
   x=diag(modes,L);y=diag(modes,L2);checks=[]
   for r,s in zip(x['rows'],y['rows']):
    diffs={}
    for name in ['Qsp','QKsp']:
     for k0,z in r['terms'][name]['raw'].items():
      z1=s['terms'][name]['raw'][k0];diffs[name+'.'+k0]=dict(observed_min=min(z,z1),observed_max=max(z,z1),absdiff=abs(z-z1),scaled=abs(z-z1)/max(1.,abs(z),abs(z1)),sign_match=(z*z1>=0))
    for k0,z in r['Fisher'].items():
     z1=s['Fisher'][k0];diffs['Fisher.'+k0]=dict(observed_min=min(z,z1),observed_max=max(z,z1),absdiff=abs(z-z1),scaled=abs(z-z1)/max(1.,abs(z),abs(z1)),sign_match=(z*z1>=0))
    maxima=max([v['scaled'] for v in diffs.values()]+list(r['raw_tangent_relative'].values())+list(s['raw_tangent_relative'].values()))
    physical_checks={}
    for k0,z in r['physical'].items():
     z1=s['physical'][k0];physical_checks[k0]=dict(observed_min=min(z,z1),observed_max=max(z,z1),absdiff=abs(z-z1),scaled=abs(z-z1)/max(1.,abs(z),abs(z1)),sign_match=(z*z1>=0))
    if r['alpha'] is not None:
     for k0 in ('chi','X','z','F'):
      z=r['alpha'][k0];z1=s['alpha'][k0];physical_checks['alpha.'+k0]=dict(observed_min=min(z,z1),observed_max=max(z,z1),absdiff=abs(z-z1),scaled=abs(z-z1)/max(1.,abs(z),abs(z1)),sign_match=(z*z1>=0)) if z is not None and z1 is not None else dict(scaled=None,sign_match=False)
    derived_gate=all(v['scaled'] is not None and v['scaled']<1e-6 for v in physical_checks.values())
    checks.append(dict(nu=r['nu'],gate=maxima<1e-6,max_scaled=maxima,raw_differences=diffs,derived_gate=derived_gate,derived_differences=physical_checks,scope='Observed endpoint range and absolute numerical discrepancy, not rigorous interval enclosure.'))
   rec=dict(index=index,id=seed['id'],family=seed['family'],field_sha=key,K=K,numeric_conversion_max_ulp=seed['numeric_conversion_max_ulp'],low=x,high=y,checks=checks,status='evaluated')
  except Exception as e:rec=dict(index=index,id=seed['id'],family=seed['family'],field_sha=key,K=K,numeric_conversion_max_ulp=seed['numeric_conversion_max_ulp'],status='unresolved',reason=repr(e))
  output.append(rec);print('FROZEN512_DIRECT',json.dumps(dict(index=index,field_sha=key,status=rec['status'],gates=[z['gate'] for z in rec.get('checks',[])],reason=rec.get('reason'))),flush=True);gc.collect()
 json.dump(dict(shard=a.index,rows=output),open(a.out,'w'),sort_keys=True)
if __name__=='__main__':main()