#!/usr/bin/env python3
"""Same saved full Fourier field, hard density mask: controlled adaptive cell-bound probe.
This first probe bounds a raw full-pressure receiver only; no admission of full IBP.
Sparse EVALUATION has explicit all-native coefficient l1 remainder, not a dynamics cutoff.
Outward safety factors and Taylor trig recurrence; independent exact rounding audit still required
before calling the computed interval a formal certificate."""
import argparse,json,math,hashlib,time
from pathlib import Path
import numpy as np
from scipy import fft
from CORE_adverse_pressure_actual_3D_stress import mesh
from P4_first100_center_orientation_pair_variation import curl
def ab1(x):return np.abs(x.real)+np.abs(x.imag)
def up(x):return np.nextafter(np.asarray(x)*(1+1e-10)+1e-290,np.inf)
def trig_table(n,K):
 k=np.arange(-K,K+1)[:,None];i=np.arange(n)[None,:]
 m=(k*(2*i+1))%(2*n);m=np.where(m>n,m-2*n,m);x=np.pi*m/n;y=x*x
 s=x.copy();st=x.copy();c=np.ones_like(x);ct=np.ones_like(x)
 for j in range(1,21):
  st=-st*y/((2*j)*(2*j+1));ct=-ct*y/((2*j-1)*(2*j));s+=st;c+=ct
 return c+1j*s
def values(indices,n,ks,coef):
 if len(indices)==0:return np.empty((0,coef.shape[1]))
 K=int(np.max(np.abs(ks),initial=0));table=trig_table(n,K);k=ks+K;out=np.empty((len(indices),coef.shape[1]))
 for i in range(0,len(indices),256):
  a=indices[i:i+256];v=table[k[:,0][None,:],a[:,0,None]]*table[k[:,1][None,:],a[:,1,None]]*table[k[:,2][None,:],a[:,2,None]]
  out[i:i+len(a)]=(v@coef).real
 return out
def support(k,c,keep):
 score=np.sum(ab1(c),axis=1);idx=np.argsort(score)[-min(keep,len(k)):];idx=idx[score[idx]>0];rest=np.ones(len(k),bool);rest[idx]=False
 return k[idx],c[idx],up(np.sum(ab1(c[rest]),axis=0)),up(np.sum(ab1(c[idx]),axis=0))
def direct_pressure(k,u,K,keep):
 # Actual full real trigonometric input represented by symmetrized Fourier coefficients.
 gmode=np.sum(abs(k),axis=1)*np.sum(ab1(u),axis=1);idx=np.argsort(gmode)[-min(keep,len(k)):];idx=idx[gmode[idx]>0];rem=np.ones(len(k),bool);rem[idx]=False
 gS=float(up(np.sum(gmode[idx])));gT=float(up(np.sum(gmode[rem])));a=k[idx];v=u[idx]
 W=4*K+1;Q=np.zeros(W**3,complex)
 for i in range(len(a)):
  dest=a+a[i]+2*K;flat=(dest[:,0]*W+dest[:,1])*W+dest[:,2]
  z=-(a@v[i])*(v@a[i]);np.add.at(Q,flat,z)
 qk=np.argwhere(np.abs(Q.reshape(W,W,W))>0)-2*K
 qv=Q.reshape(W,W,W)[tuple((qk+2*K).T)];q2=np.sum(qk*qk,axis=1)
 mask=q2>0;qk,qv,q2=qk[mask],qv[mask],q2[mask]
 H=(-qk[:,:,None]*qk[:,None,:]/q2[:,None,None]*qv[:,None,None]).reshape(-1,9)
 # Omitted full native gradient products, binary64 convolution/complex and symmetrization safety.
 # Each convolution term only uses ≤6 scalar products and sum length≤Kkeep; 1e-9 safety
 # is deliberately much larger than gamma_{~1e4} in the direct complex contraction path.
 qe=2*gS*gT+gT*gT+1e-9*(gS+gT)**2
 hk,hc,htail,hS=support(qk,H,1024);he=up(htail+qe+1e-9*hS)
 Hsup=up(np.sum(ab1(H),axis=0)+qe).reshape(3,3)
 Hd=np.array([up(np.sum(abs(qk[:,j,None])*ab1(H),axis=0)+2*K*qe).reshape(3,3) for j in range(3)])
 return hk,hc,he.reshape(3,3),Hsup,Hd,dict(velocity_evaluation_modes=int(len(a)),pressure_evaluation_modes=int(len(hk)),full_q_output_modes=int(len(qk)),gradient_retained_l1=gS,gradient_tail_l1=gT,pressure_convolution_l1_error_bound=qe,H_eval_tail=htail.tolist())
def main():
 a=argparse.ArgumentParser();a.add_argument('actual');a.add_argument('out');a.add_argument('--time',type=float,default=.002);a.add_argument('--max-level',type=int,default=7);a.add_argument('--cell-limit',type=int,default=500000);a=a.parse_args()
 root=Path(a.actual);r=json.load(open(root/'report.json'));assert r['nu']==1e-8 and r['T']==.002
 row=min(r['rows'],key=lambda x:abs(x['t']-a.time));assert abs(row['t']-a.time)<1e-13;path=root/'fields'/row['field_file']
 with open(path,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==row['field_sha']
 with np.load(path) as f:u=f['uh'];oo=f['omega_o']
 N=r['N'];K=(N-1)//3;ks,q=mesh(N);kv=np.stack(np.broadcast_arrays(*ks),axis=-1).astype(int).reshape(-1,3)
 # The actual real part of inverse FFT corresponds exactly to Hermitian symmetrization.
 rev=(-np.arange(N))%N;u0=(u+np.conj(u[:,rev[:,None,None],rev[None,:,None],rev[None,None,:]]))*.5
 uf=np.moveaxis(u0,0,-1).reshape(-1,3)
 w=np.moveaxis(curl(u0,ks),0,-1).reshape(-1,3)
 spec=np.sum(q*np.sum(abs(u0)**2,axis=0));Z=float(spec);Zlo=Z*(1-1e-9);Zhi=Z*(1+1e-9);thrlo=Zlo/512;thrhi=Zhi/512
 assert abs(Z-row['norms']['Z'])<1e-9*max(1.,Z) and thrlo>.5
 S=up(np.sum(ab1(w),axis=0));Sd=np.array([up(np.sum(abs(kv[:,j,None])*ab1(w),axis=0)) for j in range(3)])
 Sdd=np.array([[up(np.sum(abs(kv[:,i,None]*kv[:,j,None])*ab1(w),axis=0)) for j in range(3)] for i in range(3)])
 Hsum=float(up(2*np.sum(Sd[:,None,:]*Sd[None,:,:]+S[None,None,:]*Sdd)/Zlo))
 rho_max=float(up(np.sum(S*S)/Zlo));assert rho_max<4095
 # for rho>threshold>.5, F/Be=(b-C0)/Be in [1/32,16]:
 # b>log9>2, C0<=1, Jensen Be>1, b<16 and Be<17.
 coeff=np.concatenate([w]+[1j*kv[:,j,None]*w for j in range(3)],axis=1)
 wk,wc,wtail,wS=support(kv,coeff,512);we=up(wtail+1e-9*wS+1e-10*np.concatenate([S,*Sd]))
 hk,hc,he,Hsup,Hd,pr=direct_pressure(kv,uf,K,512)
 vals_meta=dict(Z=Z,Zlo=Zlo,Zhi=Zhi,threshold_interval=[thrlo,thrhi],rho_global_upper=rho_max,density_hessian_abs_sum_upper=Hsum,omega_evaluation_modes=len(wk),omega_eval_tail=wtail.tolist(),pressure=pr)
 C0=row['norms']['C0'];Be=row['norms']['Be'];assert 0<=C0<=1 and Be>1
 def density(idx,n):
  v=values(idx,n,wk,wc);ww=v[:,:3];dw=v[:,3:].reshape(-1,3,3);e=we[:3];de=we[3:].reshape(3,3)
  lo=np.sum(np.maximum(abs(ww)-e,0)**2,axis=1)/Zhi;hi=np.sum((abs(ww)+e)**2,axis=1)/Zlo
  grad=2*(abs(np.sum(dw*ww[:,None,:],axis=2))+np.sum(abs(dw)*e+abs(ww[:,None,:])*de+de*e,axis=2))/Zlo
  h=math.pi/n;var=(h*np.sum(grad,axis=1)+.5*h*h*Hsum)*(1+1e-9)
  active=lo-var>thrhi;inactive=hi+var<=thrlo
  return ww,active,inactive
 def signed_receiver(idx,ww,n):
  hh=values(idx,n,hk,hc).reshape(-1,3,3);h=math.pi/n;dw=up(we[:3]+h*np.sum(Sd,axis=0));dH=up(he+h*np.sum(Hd,axis=0));aa=abs(ww);wwhi=aa+dw
  n0=-np.einsum('ni,nij,nj->n',ww,hh,ww)
  outer=aa[:,:,None]*dw[None,None,:]+dw[None,:,None]*aa[:,None,:]+dw[None,:,None]*dw[None,None,:]
  err=np.sum(abs(hh)*outer+wwhi[:,:,None]*wwhi[:,None,:]*dH,axis=(1,2))
  err=(err+1e-9*np.sum(abs(hh)*wwhi[:,:,None]*wwhi[:,None,:],axis=(1,2)))*(1+1e-9)
  # quotient interval sign-aware; test all four endpoint combinations.
  nlo=n0-err;nhi=n0+err;lo=np.minimum(nlo/Zlo,nlo/Zhi);hi=np.maximum(nhi/Zlo,nhi/Zhi)
  lower=np.minimum(lo/32,lo*16);upper=np.maximum(hi/32,hi*16)
  nominal=(np.log1p(16*np.sum(ww*ww,axis=1)/Z)-C0)/Be*(n0/Z)
  return lower,upper,nominal
 n=8;idx=np.stack(np.meshgrid(np.arange(n),np.arange(n),np.arange(n),indexing='ij'),axis=-1).reshape(-1,3);inside_lo=inside_hi=inside_mid=inside_vol=outside_vol=0.;rows=[];reason='max_level'
 start=time.time()
 while True:
  ww,act,off=density(idx,n);un=~(act|off);vol=1/n**3
  # The active-cell integral is a (wide) pointwise enclosure and nominal midpoint sum;
  # unresolved cell contribution includes 0 because occupancy is not known.
  aL,aH,aM=signed_receiver(idx[act],ww[act],n);bL,bH,bM=signed_receiver(idx[un],ww[un],n)
  inside_lo+=float(np.sum(aL))*vol;inside_hi+=float(np.sum(aH))*vol;inside_mid+=float(np.sum(aM))*vol
  inside_vol+=int(np.sum(act))*vol;outside_vol+=int(np.sum(off))*vol
  b0=float(np.sum(np.minimum(bL,0)))*vol;b1=float(np.sum(np.maximum(bH,0)))*vol
  d=dict(grid=n,cells_processed=len(idx),new_active=int(np.sum(act)),new_inactive=int(np.sum(off)),unresolved=int(np.sum(un)),inside_volume=inside_vol,outside_volume=outside_vol,boundary_volume=int(np.sum(un))*vol,nominal_definite_active_midpoint=inside_mid,definite_active_raw_interval=[inside_lo,inside_hi],unresolved_signed_raw_interval=[b0,b1],unresolved_width=b1-b0,total_raw_interval=[inside_lo+b0,inside_hi+b1],elapsed=time.time()-start)
  assert abs(inside_vol+outside_vol+d['boundary_volume']-1)<1e-10
  rows.append(d);print('SHARP_DENSITY_CELL_LEVEL',json.dumps(d),flush=True)
  result=dict(scope='Controlled same frozen binary64 Galerkin trigonometric receiver probe, hard indicator unchanged. Taylor cell density classification and explicit all-native l1 omitted evaluation bounds, sign-aware boundary interval; very coarse global entropy weights and unverified independent floating arithmetic audit mean NOT a formal exact certificate. Nominal definite-cell midpoint is not certified quadrature. Only total raw weighted pressure, not all IBP or all times. No admission unless all independent tests actually pass.',field_sha=r['seed'],file_sha=row['field_sha'],time=row['t'],nu=r['nu'],N=N,exact_mask='rho=|omega|²/Z > Z/512',meta=vals_meta,rows=rows,original_sampled_full_masked_raw=row['pressure']['total']['high_density_source_raw'],reason=reason)
  json.dump(result,open(a.out,'w'),sort_keys=True)
  if b1-b0<1e-6:reason='boundary_width_below_target_only';break
  if n>=2**a.max_level:reason='max_level';break
  if int(np.sum(un))*8>a.cell_limit:reason='cell_limit';break
  child=np.stack(np.meshgrid([0,1],[0,1],[0,1],indexing='ij'),axis=-1).reshape(8,3);idx=(2*idx[un,None,:]+child[None,:,:]).reshape(-1,3);n*=2
 result['reason']=reason;result['full_gate_admitted']=False
 json.dump(result,open(a.out,'w'),sort_keys=True)
 print('SHARP_DENSITY_CELL_PROBE_FINAL',json.dumps(result),flush=True)
if __name__=='__main__':main()
