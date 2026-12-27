#!/usr/bin/env python3
"""Actual retained-heat center diagnostic from exact historical second replay.
No PDE propagation and no substitution of full polynomial for actual heat tail."""
import argparse,json,math,sys
from fractions import Fraction
import numpy as np
from scipy import fft
from P4_first100_center_orientation_pair_variation import setup,real,curl,cross,mean,NU,EPS,ASTAR,hash_map
from P4_first100_center_dimensionless_alpha_bridge import sample as alpha_sample
from P4_first100_center_pressure_oscillator import pressure,reduce
import original_axial_highorder_h1_exact as O
def frac(x):return Fraction(x['exact']) if isinstance(x,dict) else Fraction(x)
def m(x):
 a=(int(x['denominator']),{tuple(k):tuple(v) for k,v in x['coefficients']});O.verify(a)
 assert hash_map(a)==x['hash'] and len(a[1])==x['count']
 assert max((max(map(abs,k)) for k in a[1]),default=0)==x['max_component']
 return a
def read(path):
 s=json.load(open(path));assert frac(s['start'])==Fraction(1,100) and frac(s['end'])==Fraction(1,50)
 assert len(s['rows'])==100 and len(s['full_poly'])==len(s['core'])==5
 full=list(map(m,s['full_poly']));core=list(map(m,s['core']));T=m(s['tail0'])
 assert hash_map(full[0])==s['original_center_hash'] and len(full[0][1])==1228
 assert [len(x[1]) for x in full]==[1228,1296,1296,1296,1296] and not s['metadata']['force_tail']
 assert hash_map(O.coeffsum([(*core[0],Fraction(1)),(*T,Fraction(1))]))==hash_map(full[0])
 return s,full,core,T
def prepare(full,core,T,N):
 d=setup(full,N)
 assert N>6*d[6]
 corearr=np.zeros_like(d[0]);tail=np.zeros_like(d[0][0])
 for i,(den,mm) in enumerate(core):
  for k,v in mm.items():corearr[i,:,k[0]%N,k[1]%N,k[2]%N]=[complex(float(Fraction(v[2*j],den)),float(Fraction(v[2*j+1],den))) for j in range(3)]
 den,mm=T
 for k,v in mm.items():tail[:,k[0]%N,k[1]%N,k[2]%N]=[complex(float(Fraction(v[2*j],den)),float(Fraction(v[2*j+1],den))) for j in range(3)]
 assert np.max(abs(corearr[0]+tail-d[0][0]))<1e-14
 return d,corearr,tail
def center(pre,tau):
 d,C,T=pre;v=np.zeros_like(C);heat=np.exp(-NU*d[2]*tau)*T
 v[0]=sum(C[i]*tau**i for i in range(5))+heat
 v[1]=sum(i*C[i]*tau**(i-1) for i in range(1,5))-NU*d[2]*heat
 return (v,*d[1:])
def stock(d,N,row):
 v,ks,q,fullk,masks,edges,K,qmax=d;uh=v[0];wh=curl(uh,ks);u=real(uh);w=real(wh)
 def FT(a):return fft.fftn(a,axes=(-3,-2,-1),norm='forward',workers=1)
 raw=FT(cross(u,w));mask=q>4*qmax+1e-9;assert np.linalg.norm(raw[:,mask])<1e-9*max(1.,np.linalg.norm(raw));raw[:,mask]=0.
 dot=sum(ks[i]*raw[i] for i in range(3));dot=np.divide(dot,q,out=np.zeros_like(dot),where=q>0)
 Nh=np.stack([raw[i]-ks[i]*dot for i in range(3)]);Nh[:,0,0,0]=0
 wn=curl(Nh,ks);wv=curl(-NU*q*uh,ks)
 wN=real(wn);wV=real(wv);wt=wN+wV
 R=np.sum(w*w,axis=0);D=R+ASTAR;Rt=2*np.sum(w*wt,axis=0);Z=row['Z'];Zp=2*row['Y']
 rho=R/Z;b=np.log1p(rho/EPS);W=b-row['B'];Wdir=Rt/Z/(rho+EPS);Wnorm=-(Zp/Z)*rho/(rho+EPS)
 orders={}
 for j,ders in [(1,[(i,) for i in range(3)]),(2,[(i,l) for i in range(3) for l in range(i,3)])]:
  terms={key:0. for key in ('raw','weighted','raw_N','raw_V','raw_orient_N','raw_orient_V','weighted_N','weighted_V','weighted_orient_N','weighted_orient_V','local_amplitude','internal_Z','B_center','external_Z')}
  for ds in ders:
   count=2 if j==2 and ds[0]!=ds[1] else 1
   def field(w):
    a=w
    for ix in ds:a=a*(1j*ks[ix])
    return real(a)
   T=field(wh);p=np.sum(w*T,axis=0);F=np.sum(T*T,axis=0)-p*p/D
   terms['raw']+=count*mean(F);terms['weighted']+=count*mean(W*F)/Z
   for name,f,wtp in [('N',wn,wN),('V',wv,wV)]:
    dt=field(f);pd=np.sum(w*dt,axis=0)
    dfield=2*np.sum(T*dt,axis=0)-2*p*pd/D
    po=np.sum(wtp*T,axis=0);Dt=2*np.sum(w*wtp,axis=0)
    dorient=-2*p*po/D+p*p*Dt/(D*D)
    terms['raw_'+name]+=count*mean(dfield);terms['raw_orient_'+name]+=count*mean(dorient)
    terms['weighted_'+name]+=count*mean(W*dfield)/Z;terms['weighted_orient_'+name]+=count*mean(W*dorient)/Z
   terms['local_amplitude']+=count*mean(Wdir*F)/Z;terms['internal_Z']+=count*mean(Wnorm*F)/Z
   terms['B_center']-=count*row['Bprime']*mean(F)/Z;terms['external_Z']-=count*Zp*mean(W*F)/(Z*Z)
  terms['raw_prime']=sum(terms[k] for k in ('raw_N','raw_V','raw_orient_N','raw_orient_V'))
  terms['weighted_prime']=sum(terms[k] for k in ('weighted_N','weighted_V','weighted_orient_N','weighted_orient_V','local_amplitude','internal_Z','B_center','external_Z'))
  orders[str(j)]=terms
 return orders
def summary(rows):
 tt=np.array([r['t'] for r in rows]);dt=np.diff(tt);sp=np.array([r['sprime'] for r in rows])
 def summ(v,clock=True):
  v=np.array(v);a=v*sp if clock else v;tr=lambda f:dt*(f[:-1]+f[1:])/2
  return dict(initial=float(v[0]),last=float(v[-1]),minmax=[float(np.min(v)),float(np.max(v))],signed=float(np.sum(tr(a))),positive=float(np.sum(tr(np.maximum(a,0.)))),negative=float(np.sum(tr(np.minimum(a,0.)))),increasing_cells=int(np.sum(np.diff(v)>0)),decreasing_cells=int(np.sum(np.diff(v)<0)),signed_per_cell=tr(a).tolist())
 keys=['Ibs','X','X_s','B','Bprime','K','Kprime','chi','xi','xi_s','Db','I','Dstar','L_star','p0','pw','p_hat','p_hat_s','y','y_s','z','z_s','V','V_s','E','H','H_s','xi_H','H_activation','H_pressure','H_X','z_B_return','z_jerk','z_drift','z_cross','z_F1','augmented','p0_t_error','pw_t_error','y_identity_error','E_identity_error','bridge','bridge_residual']
 out={key:summ([r[key] for r in rows]) for key in keys}
 for group in ('transformed_Rb','return_terms','pressure_JW_parts','V_parts','Yp_parts','y_parts','E_rhs','cumulative_response'):
  for key in rows[0][group]:out[group+'.'+key]=summ([r[group][key] for r in rows])
 for j in ('1','2'):
  d={key:summ([r['stocks'][j][key] for r in rows],False) for key in rows[0]['stocks'][j]}
  d['raw_telescope_error']=d['raw']['last']-d['raw']['initial']-d['raw_prime']['signed'];d['weighted_telescope_error']=d['weighted']['last']-d['weighted']['initial']-d['weighted_prime']['signed']
  out['F'+j]=d
 out['augmented_storage_change']=rows[-1]['xi']*rows[-1]['X']-rows[0]['xi']*rows[0]['X']+.2*(rows[-1]['xi_H']-rows[0]['xi_H'])
 out['augmented_endpoint_error']=out['augmented']['signed']-out['Ibs']['signed']-out['augmented_storage_change']
 return out
def main():
 sys.set_int_max_str_digits(0);p=argparse.ArgumentParser();p.add_argument('--second',required=True);p.add_argument('--out',required=True);p.add_argument('--previous-alpha',required=True);p.add_argument('--previous-jet',required=True);p.add_argument('--stride',type=int,default=5);p.add_argument('--grids',type=int,nargs='+');a=p.parse_args()
 s,full,core,T=read(a.second);K=max(x['max_component'] for x in s['full_poly']);N0=((6*K+1+15)//16)*16;grids=a.grids or [N0,N0+16];assert all(n>6*K for n in grids)
 olda=json.load(open(a.previous_alpha));oldp=json.load(open(a.previous_jet));assert olda['checkpoint_payload']==oldp['checkpoint_payload']==s['checkpoint_payload']
 out={};handoff={}
 for N in grids:
  pre=prepare(full,core,T,N);rows=[]
  for i in range(0,101,a.stride):
   tau=i/10000.;d=center(pre,tau);r=alpha_sample(d,N,0.);pp=pressure(d,N,0.,r);p=reduce(r,pp);r.update(p);r['t']=.01+tau;r['stocks']=stock(d,N,r);rows.append(r)
   print('P4_SECOND_PRESSURE_SAMPLE',N,i,r['X'],r['z'],r['z_s'],r['augmented'],r['pw_t_error'],flush=True)
  z=summary(rows);out[str(N)]=dict(rows=rows,summary=z)
  if str(N) in olda['grids'] and str(N) in oldp['grids']:
   last=olda['grids'][str(N)]['rows'][-1].copy();last.update(oldp['grids'][str(N)]['rows'][-1]);assert abs(last['t']-.01)<1e-14
   handoff[str(N)]={key:dict(old_center=last[key],new_center=rows[0][key],difference=rows[0][key]-last[key]) for key in ('U','Z','Y','B','K','X','p0','pw','p_hat','y','z','H','E','chi','xi','z_s','augmented')}
   print('P4_SECOND_RECENTER_DIAGNOSTIC',N,json.dumps(handoff[str(N)]),flush=True)
  print('P4_SECOND_PRESSURE_SUMMARY',N,json.dumps({k:{kk:vv for kk,vv in v.items() if kk!='signed_per_cell'} if isinstance(v,dict) and k not in ('F1','F2') else v for k,v in z.items() if k not in ('F1','F2')}),flush=True)
  for j in ('F1','F2'):print('P4_SECOND_STOCK_SUMMARY',N,j,json.dumps({k:{kk:vv for kk,vv in v.items() if kk!='signed_per_cell'} if isinstance(v,dict) else v for k,v in z[j].items()}),flush=True)
 json.dump(dict(scope='Numerical evaluation of same actual original retained-heat center on [.01,.02], exact original replay ownership and inherited error from artifact; full heat exponential retained, no PDE restart or cutoff. Numerical center observables not rigorous true continuum interval enclosures; separate postrecenter endpoint versus old center separately, no physical decay claim.',original_center_hash=s['original_center_hash'],checkpoint_payload=s['checkpoint_payload'],chain_terminal=s['chain_terminal'],source_hashes=[x['hash'] for x in s['full_poly']],tail_hash=s['tail0']['hash'],max_component=K,initialE=s['initialE'],initialX=s['initialX'],handoff_scope='Same-grid old .01 center versus new .01 center, numerical difference due to actual accepted recenter, not physical evolution; propagated error kept in original exact history.',handoff=handoff,grids=out),open(a.out,'w'),sort_keys=True)
if __name__=='__main__':main()
