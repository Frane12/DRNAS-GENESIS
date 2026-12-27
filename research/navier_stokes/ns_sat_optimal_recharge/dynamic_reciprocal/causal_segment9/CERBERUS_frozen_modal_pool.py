#!/usr/bin/env python3
"""CERBERUS frozen finite modal pool, actual full signed physical initial tangents.
No CDCL claim, no universality, no outcome tuning. All candidate failures retained."""
import sys,json,math,hashlib,argparse,gc
from pathlib import Path
import numpy as np
from CORE_adverse_pressure_actual_3D_stress import canonical,embed
from CORE_same_seed_refined_signed_physical_history import physical
COUNTS=(8,16,32,64,128)
VISC=(.01,.0001,1e-6,1e-8,0.)
BASE_SEED=20261227;KMAX=6;AMAX=64.;EPS=1/16
FAMILIES=('flat_random','radial_decay','broad_logamplitude','triad_rich_helical')
def canon(k):
 k=tuple(int(x) for x in k)
 if not any(k):return None
 return k if next(x for x in k if x)!=0 and next(x for x in k if x)>0 else tuple(-x for x in k)
POOL=sorted({canon((i,j,k)) for i in range(-KMAX,KMAX+1) for j in range(-KMAX,KMAX+1) for k in range(-KMAX,KMAX+1) if i or j or k})
def make(n,panel,family,sign):
 seed=[BASE_SEED,n,int(panel=='bounded_H2'),family];rng=np.random.default_rng(np.random.SeedSequence(seed));keys=[(1,0,0)]
 while len(keys)<n:
  if family==3 and len(keys)>1 and rng.random()<.75:
   i,j=rng.integers(0,len(keys),size=2);v=canon(np.array(keys[i])+rng.choice((-1,1))*np.array(keys[j]))
   if v is None or max(abs(x) for x in v)>KMAX or v in keys:continue
  else:
   v=POOL[int(rng.integers(len(POOL)))]
   if v in keys:continue
  keys.append(v)
 vals=[];translation=rng.uniform(-np.pi,np.pi,size=3)
 for k in keys:
  k=np.array(k,dtype=float);k2=float(np.dot(k,k));kh=k/math.sqrt(k2);a=np.eye(3)[np.argmin(abs(kh))];e1=np.cross(kh,a);e1/=np.linalg.norm(e1);e2=np.cross(kh,e1)
  hp=(e1+1j*e2)/math.sqrt(2);hm=(e1-1j*e2)/math.sqrt(2)
  hfrac=float(rng.uniform(.005,.995)) if family!=3 else float(rng.choice((.02,.98)))
  ph=rng.uniform(-np.pi,np.pi,size=2)
  if family==3:ph=.35*ph+float(k@translation)
  amp=(1.,k2**(-.75),math.exp(float(rng.normal(0,1.1))),k2**(-.25))[family]
  u=amp*(math.sqrt(hfrac)*np.exp(1j*ph[0])*hp+math.sqrt(1-hfrac)*np.exp(1j*ph[1])*hm)
  vals.append(u)
 vals=np.asarray(vals);qq=np.array([sum(x*x for x in k) for k in keys],float);E=np.sum(abs(vals)**2,axis=1);E0=float(np.sum(E));f0=float(np.sum(E[1:])/E0)
 # Independent bounded comparison: predetermined norm cap; mode amplitudes stay nonzero.
 if panel=='bounded_H2':
  Alo=qq[0]**2;Ahi=float(np.sum(E[1:]*qq[1:]**2)/np.sum(E[1:]))
  fmax=.95*(AMAX-Alo)/(Ahi-Alo) if Ahi>AMAX else 1.
  f=min(f0,fmax);assert 0<f<1
  vals[0]*=math.sqrt((1-f)*E0/E[0]);vals[1:]*=math.sqrt(f*E0/np.sum(E[1:]))
 vals*=sign/math.sqrt(2*np.sum(abs(vals)**2));assert len(keys)==n
 U=2*float(np.sum(abs(vals)**2));Z=2*float(np.sum(qq[:,None]*abs(vals)**2));A=2*float(np.sum((qq*qq)[:,None]*abs(vals)**2))
 div=max(abs(np.dot(k,v)) for k,v in zip(keys,vals));assert abs(U-1)<1e-12 and div<1e-12 and (panel!='bounded_H2' or A<=AMAX)
 rows=[]
 for k,v in zip(keys,vals):
  rows.append([list(k),[[float(z.real),float(z.imag)] for z in v]])
  rows.append([[-x for x in k],[[float(z.real),float(-z.imag)] for z in v]])
 rows.sort(key=lambda x:x[0]);sha=canonical(rows)
 return dict(field_sha=sha,modes=rows,U=U,Z=Z,A=A,panel=panel,family=FAMILIES[family],family_index=family,sign=sign,seed=seed,independent_active_vectors=n,conjugate_full_modes=2*n,epsilon=EPS,divergence_error=float(div),H2_cap=(AMAX if panel=='bounded_H2' else None),H2_inhomogeneous_sq=U+2*Z+A)
def normalized(r,nu):
 U,Z,A,P=[r[k] for k in ('U','Z','A','P')];Up,Zp,Ap,Pp=[r[k] for k in ('Uprime','Zprime','A_prime','Pprime')];c=Z/U;m=A/Z;p=P/Z;k=p-nu*m
 result=dict(log_product_prime=Up/U+Zp/Z,raw_net=r['geom_net'],raw_pprime=r['pprime'],raw_xprime=r['xprime'],raw_pressure=r['z_e'],raw_pressure_mean=r['p0'],raw_pressure_covariance=r['pw'],C0=r['C0'],C0prime=r['C0prime'],lambda_entropy=r['B']/r['Be'],square_gap=r['Qgeom']-r['Qmin'],square_relative_gap=((r['Qgeom']-r['Qmin'])/r['Qmin'] if r['Qmin']>0 else None),rank1_fraction=r['centered_stretching_rank1_fraction'])
 if nu==0:return {**result,'scope':'Physical Euler raw only; ν-normalized diagnostics undefined'}
 sp=2*nu*c;cp=c*(Zp/Z-Up/U);chi=k/(nu*c);kp=(Pp-nu*Ap)/Z-k*Zp/Z;chip=(kp-k*cp/c)/(nu*c)
 B=r['B'];K=r['K'];X=K/(nu*c*B);Xp=(r['Kprime']-K*(cp/c+r['Bprime']/B))/(nu*c*B)
 p0=r['p0'];pw=r['pw'];pr=r['pressure_jerk'];z=(p0+pw/B)/(2*nu*nu*c*c);zp=(pr['p0_t']+pr['pw_t']/B-pw*r['Bprime']/B**2)/(2*nu*nu*c*c)-2*z*cp/c
 if chi<=1:xi=xip=0.
 else:xi=1-1/chi;xip=chip/chi**2
 H=max(z,0)+X*X/2;Hp=(zp if z>0 else 0)+X*Xp;G=chi-1-math.log(chi) if chi>1 else 0.
 S=xi*(X+.2*H);Splus=S+2.5*xi;It=xi*(chip+chi*sp);St=xip*(X+.2*H)+xi*(Xp+.2*Hp)
 # Actual normalized J selector on same raw tangent, no new debit.
 De=(r['Db']+r['I']/2)/(c*r['Be']);Kc=m/c;pi=p/(nu*c);Y=r['x']/(nu*c);lam=B/r['Be'];ae=1+chi+Y-2*De;bz=2+3*chi-2*De
 P0=.5*(pi+Y)**2+.5*Y*Y+(1+chi)*(pi+Y)-chi-2*(Kc+De)*Y+(lam-1)*pi*Kc-(chi-Kc)*De
 P1=(ae-Kc+chi)*Y*Y+(lam*pi*Kc-(chi-Kc)*De)*Y
 masks=dict(active=chi>1,De_range=0<=De<=min(1+chi,1.5*(chi-1)),Y_nonnegative=Y>=0,ae_range=ae>=Kc-chi,lambda_bound=lam*pi*Kc>=(chi-Kc)*De)
 return dict(**result,lambda_RX=(r['Kprime']-r['pw'])/(2*nu*nu*c*c*r['Be']),C0_s=r['C0prime']/sp,weighted_C0_factor=xi*Y/B,weighted_C0_return=xi*Y/B*r['C0prime']/sp,chi=chi,X=X,z=z,Xprime=Xp,zprime=zp,I_t=It,S=S,Splus=Splus,net_unshifted_physical=It+St,net_shifted_physical=It+St+2.5*xip,activation=xi,regular=(chi!=1 and z!=0),Pjoint=P0+.2*P1,pressure_coefficients=[.2*bz-1,1+.2*Y],selector=masks,favorable=all(masks.values()))
def screen(args):
 out=Path(args.out);out.mkdir(exist_ok=True,parents=True);all=[]
 for j,sign in [(j,s) for j in range(len(FAMILIES)) for s in (-1,1)]:
  seed=make(args.count,args.panel,j,sign);rows=[]
  for nu in VISC:
   err=[];status='failed'
   # Predeclared diagnostic refinement only; same exact modal state.
   for n in (32,64):
    try:
     v=embed(seed['modes'],n);r=physical(v,n,(n-1)//3,0.,nu);d=normalized(r,nu)
     row=dict(nu=nu,status='passed',N=n,diag_grid=r['diag_grid'],physical=r,normalized=d,prior_failures=err);status='passed';break
    except Exception as e:
     err.append(dict(N=n,error=repr(e)))
    finally:gc.collect()
   if status=='failed':row=dict(nu=nu,status='failed',errors=err)
   rows.append(row);print('CERBERUS_INITIAL',args.count,args.panel,seed['field_sha'],nu,json.dumps({k:v for k,v in row.items() if k!='physical'}),flush=True)
  full=dict(seed=seed,results=rows);all.append(full);json.dump(full,open(out/f'candidate_{j}_{sign}.json','w'),sort_keys=True)
 json.dump(dict(scope='Predetermined finite actual modal pool; no postselection or CDCL claim. Each independent vector has real conjugate. Fixed normalized torus U=1 and separate A=Hdot2²≤64 panel from |k|²=8 single-mode reference; H²inhom²≤81. Both predetermined phases +/- for every family. Numerical signed local tangents only.',count=args.count,panel=args.panel,candidates=all),open(out/'report.json','w'),sort_keys=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--count',type=int,choices=COUNTS,required=True);p.add_argument('--panel',choices=('fixed_energy','bounded_H2'),required=True);p.add_argument('--out',required=True);screen(p.parse_args())
