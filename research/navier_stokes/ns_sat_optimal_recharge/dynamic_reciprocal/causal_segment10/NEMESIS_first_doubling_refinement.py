#!/usr/bin/env python3
"""Independent t0 numerical replay on exactly invariant 3Z x 4Z x 2Z Fourier lattice.
Full reachable spherical Galerkin modes, real normalized Fourier convention.
No continuous R3/first-passage certificate. No continuation after first numerical record.
"""
import argparse, csv, hashlib, json, os, pathlib, time
import numpy as np
from scipy import fft
NU=1e-8
M=1348.250064
U0=100.010016
KAPPA=np.sqrt(1.5)-1
TAIL=1e-4
CFL=.2
DT_CAP=.00005
TARGET_HORIZON=.063
def jdump(x,p):p.write_text(json.dumps(x,indent=2,sort_keys=True))
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest()
class Grid:
 def __init__(self,N):
  self.N=N;self.cut=N//3-1;self.shape=tuple(2*fft.next_fast_len((N+2*d-1)//(2*d)) for d in (3,4,2))
  assert all(d*n>3*self.cut for d,n in zip((3,4,2),self.shape))
  f=[3*fft.fftfreq(self.shape[0],1/self.shape[0]),4*fft.fftfreq(self.shape[1],1/self.shape[1]),2*fft.rfftfreq(self.shape[2],1/self.shape[2])]
  self.k=np.meshgrid(*f,indexing='ij',sparse=True);self.l=sum(x*x for x in self.k);self.inv_l=np.divide(1,self.l,out=np.zeros_like(self.l),where=self.l>0)
  self.mask=self.l<=self.cut**2; self.edge=self.l>=(.8*self.cut)**2
  self.kflat=np.stack([x[self.mask] for x in np.broadcast_arrays(*self.k)],axis=1).astype(int)
  w=np.full((1,1,self.shape[2]//2+1),2.);w[...,0]=w[...,-1]=1.
  self.w=np.broadcast_to(w,self.l.shape);self.wf=self.w[self.mask];self.lf=self.l[self.mask]
  self.a=M/(4*U0);self.band=(self.lf>self.a)
  self.low=self.lf<=self.a/2
  self.nm=int(self.mask.sum())
 def field(self):
  u=np.zeros((3,*self.l.shape),complex)
  for k,v in [((3,0,0),[0,-3j,3]),((0,4,0),[-4j,0,4]),((3,4,0),[-.04j,.03j,-.05]),((0,0,2),[.002,.002j,0])]:
   i,j,z=(k[0]//3,k[1]//4,k[2]//2);u[:,i%self.shape[0],j%self.shape[1],z]=v
   if z==0:u[:,-i%self.shape[0],-j%self.shape[1],0]=np.conj(v)
  return u
 def inv(self,x): return fft.irfftn(x,s=self.shape,axes=(-3,-2,-1),norm='forward',workers=2)
 def fr(self,x): return fft.rfftn(x,axes=(-3,-2,-1),norm='forward',workers=2)
 def Nforce(self,u):
  k=self.k
  curl=np.stack([1j*(k[1]*u[2]-k[2]*u[1]),1j*(k[2]*u[0]-k[0]*u[2]),1j*(k[0]*u[1]-k[1]*u[0])])
  x=self.inv(u);y=self.inv(curl)
  cross=np.stack([x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]])
  n=self.fr(cross)
  p=sum(k[i]*n[i] for i in range(3))*self.inv_l
  for i in range(3):n[i]-=k[i]*p
  n[:,~self.mask]=0.; n[:,0,0,0]=0.
  return n
 def metrics(self,u):
  m=np.sum(abs(u)**2,axis=0)*self.w
  U=float(m.sum());Z=float((m*self.l).sum());A=float((m*self.l**2).sum())
  tail=float((m*self.l**2)[self.edge].sum()/max(A,1e-300))
  vmax=float((self.w*np.sqrt(np.sum(abs(u)**2,axis=0))).sum())
  return U,Z,A,tail,vmax
 def step(self,u,h):
  maxt=0.;maxc=0.
  def stage(v):
   nonlocal maxt,maxc
   U,Z,A,t,b=self.metrics(v);maxt=max(maxt,t);maxc=max(maxc,h*self.cut*b)
   if not np.isfinite(U+Z+A) or maxt>TAIL or maxc>CFL:raise RuntimeError('stage guard tail=%g CFL=%g'%(maxt,maxc))
   return self.Nforce(v)-NU*self.l*v
  k1=stage(u);k2=stage(u+h*k1/2);k3=stage(u+h*k2/2);k4=stage(u+h*k3)
  v=u+h*(k1+2*k2+2*k3+k4)/6;v[:,~self.mask]=0.
  U,Z,A,t,b=self.metrics(v);maxt=max(maxt,t);maxc=max(maxc,h*self.cut*b)
  if not np.isfinite(U+Z+A) or maxt>TAIL or maxc>CFL:raise RuntimeError('endpoint guard tail=%g CFL=%g'%(maxt,maxc))
  return v,maxt,maxc
 def loadflat(self,a):
  u=np.zeros((3,*self.l.shape),complex);u[:,self.mask]=a;return u
 def inner(self,a,b,l=1):return float((np.real(np.sum(np.conj(a)*b,axis=0))*self.wf*l).sum())
 def sparse(self,u):return np.ascontiguousarray(u[:,self.mask])
def save(out,name,g,u,t):
 a=g.sparse(u);np.savez_compressed(out/name,k=g.kflat,u=a,t=t,N=g.N,cut=g.cut,nu=NU,sha=digest(a))
 return digest(a)
def run(N,dt,out,native_wall,total_wall):
 out.mkdir(parents=True,exist_ok=True);g=Grid(N);u=g.field();t=0.;tstart=time.monotonic();u0=g.sparse(u)
 U,Z,A,_,_=g.metrics(u);assert abs(U-U0)<1e-12 and abs(Z-M)<1e-10
 history=[];samples=[];record=Z;positive=0.;maxt=maxc=0.;stop='not reached';bracket=None
 nstep=0;sample_times=[i*.005 for i in range(13)]+[.06045,TARGET_HORIZON]
 sample_times.sort()
 def append(v,t,h):
  nonlocal record,positive
  U,Z,A,tail,vb=g.metrics(v);old=record;record=max(record,Z)
  if history:positive+=max(0.,np.log(Z/history[-1]['Z']))
  a=g.sparse(v);history.append(dict(t=t,h=h,U=U,Z=Z,A=A,tail=tail,record=record,record_increment=record-old,positive_log_variation=positive,sha=digest(a)))
  if nstep==0 or abs(t/.005-round(t/.005))<1e-9 or abs(t-.06045)<1e-12:
   fn='sample_%08d.npz'%round(t*1e8);save(out,fn,g,v,t);samples.append(fn)
 def partial():
  with open(out/'history_native.csv','w') as f:w=csv.DictWriter(f,fieldnames=history[0].keys());w.writeheader();w.writerows(history)
  jdump(dict(status=stop,steps=len(history)-1,last=history[-1],bracket=bracket,max_stage_tail=maxt,max_stage_CFL=maxc,N=N,dt=dt,shape=g.shape,samples=samples),out/'status.json')
 append(u,t,0.)
 try:
  while t<TARGET_HORIZON-1e-15:
   if time.monotonic()-tstart>60*native_wall:stop='wall guard before crossing';break
   future=next((x for x in sample_times if x>t+1e-12),TARGET_HORIZON)
   h=min(dt,TARGET_HORIZON-t,future-t)
   v,tl,cf=g.step(u,h);znew=g.metrics(v)[1]
   if znew>=2*M:
    # First observed accepted proposal crossing; retain left and raw right.
    save(out,'bracket_left.npz',g,u,t);save(out,'bracket_right.npz',g,v,t+h)
    bracket=dict(left=t,right=t+h,Zleft=history[-1]['Z'],Zright=znew)
    lo=0.;hi=h;vhi=v;zlo=history[-1]['Z'];zhi=znew
    for _ in range(24):
     mid=(lo+hi)/2
     vm,tlm,cfm=g.step(u,mid);zm=g.metrics(vm)[1]
     maxt=max(maxt,tlm);maxc=max(maxc,cfm)
     if zm<2*M:lo=mid;zlo=zm
     else:hi=mid;vhi=vm;zhi=zm;tl=tlm;cf=cfm
     if hi-lo<1e-11:break
    bracket.update(refined_left=t+lo,refined_right=t+hi,refined_Zleft=zlo,refined_Zright=zhi)
    # Actual numerical late sample via independent fractional RK4 from accepted left, NOT interpolated.
    late_time=t+hi-1/M**2
    if late_time>=t:
     u_late,lt,lc=g.step(u,late_time-t);save(out,'late_actual.npz',g,u_late,late_time)
    else:bracket['late']='abstain; late not in last accepted step'
    t+=hi;u=vhi;nstep+=1;maxt=max(maxt,tl);maxc=max(maxc,cf);append(u,t,hi);stop='first numerical doubling reached';save(out,'terminal.npz',g,u,t);samples.append('terminal.npz');break
   t+=h;u=v;nstep+=1;maxt=max(maxt,tl);maxc=max(maxc,cf);append(u,t,h)
   if nstep%100==0:partial();print('REPLAY_PROGRESS',N,dt,nstep,t,history[-1]['Z'],maxt,maxc,flush=True)
 except RuntimeError as err:stop=str(err)
 partial();save(out,'last_accepted.npz',g,u,t)
 with open(out/'history_native.csv','w') as f:w=csv.DictWriter(f,fieldnames=history[0].keys());w.writeheader();w.writerows(history)
 if stop!='first numerical doubling reached':
  return
 # Read-only deterministic diagnostic reconstruction: replay each original accepted h from same exact t0. Every state SHA must match. No change to native history or physical reset.
 ub=g.sparse(u);b=t;l=g.lf;band=g.band
 u_replay=g.field();replay_verified=0
 y=u0*np.exp(-NU*l*b)*band;x=ub*band;e=x-y;I=g.inner(e,e,l)/M
 delta=g.inner(e,e,l*(-np.expm1(-2*NU*l*b)))/(M*I)
 heat_exact=I*delta/(2*NU*M)
 zprev=y;cum=np.zeros_like(e);diag_sum=cross_sum=old_cross=0.;rows=[]
 C0=np.zeros_like(l);C1=np.zeros_like(l);C2=np.zeros_like(e);meanQ=np.zeros_like(e);varQ=np.zeros_like(l);time_rows=[];pair_prev=None
 for i,rec in enumerate(history):
  s=rec['t']
  if i:
   try:u_replay,_,_=g.step(u_replay,rec['h'])
   except RuntimeError as err:stop='diagnostic replay guard: '+str(err);break
  u_s=g.sparse(u_replay);actual_sha=digest(u_s)
  if actual_sha!=rec['sha']:
   stop='diagnostic replay SHA mismatch';jdump(dict(index=i,t=s,expected=rec['sha'],actual=actual_sha),out/'replay_sha_failure.json');break
  replay_verified+=1
  z=u_s*np.exp(-NU*l*(b-s))*band;inc=z-zprev
  diag=g.inner(inc,inc,l);cross=2*g.inner(cum,inc,l);oldinc=2*g.inner(y,inc,l)
  diag_sum+=diag;cross_sum+=cross;old_cross+=oldinc;cum+=inc;zprev=z
  phi=l*np.exp(-NU*l*(b-s))*e/M
  nh=g.sparse(g.Nforce(g.loadflat(u_s)));U=rec['U'];Z=rec['Z'];Aphys=rec['A'];m=g.inner(phi,u_s);h=m/U
  q=phi-h*u_s;q2=g.inner(q,q);ph2=g.inner(phi,phi);rho2=m*m/(ph2*U)
  un=g.inner(nh,u_s);inj=g.inner(nh,q);rawinj=g.inner(nh,phi)
  v=u_s*g.low;FL=g.inner(nh,v);Q=q+h*v;high=g.inner(nh,Q);low=-h*FL
  # Exact source-side projection Q*=P_u^perp P_v^perp, with v=low u. Retain all actual corrections.
  nv=g.inner(v,v);nq=nh.copy()
  if nv>0:nq-=g.inner(nq,v)/nv*v
  nq-=g.inner(nq,u_s)/U*u_s
  hs=np.exp(-NU*l*(b-s))*band*(NU*l*(b-s)<1.)
  nqs=nq*(hs!=0)
  ww=(rec['h']+(history[i+1]['h'] if i+1<len(history) else 0))/2
  aa_mode=ww*hs*hs;Gnew=C0+aa_mode
  zv=np.divide(nqs,hs,out=np.zeros_like(nqs),where=hs>0)
  rrmode=np.divide(aa_mode,Gnew,out=np.zeros_like(l),where=Gnew>0)
  dv=zv-meanQ;updated=meanQ+rrmode*dv
  varQ+=aa_mode*np.real(np.sum(np.conj(dv)*(zv-updated),axis=0));meanQ=updated
  C0=Gnew;C1+=ww*np.sum(abs(nqs)**2,axis=0);C2+=ww*hs*nqs
  # Actual fixed tau=.005 pairs at immutable common native times; no interpolation.
  if abs(s/.005-round(s/.005))<1e-9:
   ff=np.sqrt(l)*hs*nqs
   if pair_prev is not None:
    r,u_r,n_r,nq_r,h_r,f_r=pair_prev;lag=s-r;assert abs(lag-.005)<1e-10
    vv=u_s-u_r;avg=(u_s+u_r)/2;av=g.loadflat(avg);vr=g.inv(g.loadflat(vv));exchange=0.
    for j in range(3):
     for k in range(3):exchange-=float(np.mean(vr[j]*vr[k]*g.inv(1j*g.k[k]*av[j])))
    n_diff=nh-n_r;rel_source=g.inner(vv,n_diff);marg=np.clip(M*l*lag-1.,0,1.);lagmask=marg*marg*(3-2*marg) # Lambda_time=1
    gramlag=g.inner(ff,f_r,lagmask);meanlag=g.inner((ff+f_r)/2,(ff+f_r)/2,lagmask);difflag=g.inner(ff-f_r,ff-f_r,lagmask)/4
    # Verify exact common heat difference including source-side projections and fresh/heat masks. Q* identity is NOT assumed in computation.
    ndq=n_diff.copy()
    if nv>0:ndq-=g.inner(ndq,v)/nv*v
    ndq-=g.inner(ndq,u_s)/U*u_s
    first=np.sqrt(l)*hs*ndq
    second=np.sqrt(l)*(hs*(nq-ndq)-h_r*nq_r)
    recombined=first+second;err=g.inner(ff-f_r-recombined,ff-f_r-recombined)
    time_rows.append(dict(t=r,tau=lag,exchange=exchange,relative_source=rel_source,visc=-NU*g.inner(vv,vv,l),exchange_error=rel_source-exchange,lag_gram=gramlag,mean_square=meanlag,difference_square=difflag,relative_square_residual=gramlag-meanlag+difflag,common_heat_decomposition_squared_error=err,force_difference2=g.inner(first,first),projection_heat_difference2=g.inner(second,second),joint_force_cross=2*g.inner(first,second)))
   pair_prev=(s,u_s.copy(),nh.copy(),nq.copy(),hs.copy(),ff.copy())
  # The moving old heat mask; exact support-complement. A physical transition selector for nontrivial Gram diagnostics.
  old=(NU*l*(b-s)>=1.);trans=(~old)&(l<=M/U0);ext=(~old)&(~trans)
  parts=[];Jparts=[]
  for mk in [old,trans,ext]:
   p=phi*mk;hh=g.inner(p,u_s)/U;qq=p-hh*(u_s-v);parts.append(qq);Jparts.append(g.inner(nh,qq))
  gram=[Z*Z*g.inner(parts[j],parts[k]) for j,k in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]]
  tailsigned=g.inner(e,x-z,l)/M
  rratio=g.inner(e*np.exp(-NU*l*(b-s)),e*np.exp(-NU*l*(b-s)),l)/(M*I)
  row=dict(**rec,P=g.inner(nh,u_s,l),N2=g.inner(nh,nh),Aclock=g.inner(nh,nh)/Z**2,Dclock=Aphys/Z**2,J=inj,rawJ=rawinj,energy_N=un,high=high,low=low,FL=FL,low_split_error=inj-high-low,phi2=ph2,rho2=rho2,Z2q2=Z*Z*q2,heat_ratio2=rratio,terminal_signed=tailsigned,phase_selector_margin=(np.sqrt(max(0.,g.inner(x,x,l)-g.inner(y,y,l)))-np.sqrt(g.inner(z,z,l)))/np.sqrt(M),diag=diag,cross=cross,old_cross=oldinc,regen_grad2=g.inner(cum,cum,l),diag_sum=diag_sum,cross_sum=cross_sum,old_cross_sum=old_cross,gram_old=gram[0],gram_transition=gram[1],gram_high=gram[2],gram_old_transition=gram[3],gram_old_high=gram[4],gram_transition_high=gram[5],gram_residual=Z*Z*g.inner(Q,Q)-sum(gram[:3])-2*sum(gram[3:]),J_old=Jparts[0],J_transition=Jparts[1],J_high=Jparts[2],J_parts_defect=high-sum(Jparts),band_grad2=g.inner(z,z,l),uout2=g.inner(u_s*(~band),u_s*(~band)))
  rows.append(row)
  if i%250==0:print('GRAM_PROGRESS',N,dt,i,s,inj,cross_sum,flush=True)
  if time.monotonic()-tstart>60*total_wall:stop='postprocess wall guard';break
 if rows:
  with open(out/'signed_history.csv','w') as f:w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
 if len(rows)!=len(history):
  jdump(dict(status=stop,N=N,dt=dt,steps_completed=len(rows)-1,stage_history=len(history)-1),out/'postprocess_abstain.json');return
 def integ(k):return float(np.trapezoid([r[k] for r in rows],x=[r['t'] for r in rows]))
 B=integ('Z2q2');aa=integ('Aclock');E=integ('Z');D=integ('Dclock');Theta=B/(M*M*heat_exact);prod=M*delta*Theta;J=integ('J')
 late={}
 if (out/'late_actual.npz').exists():
  f=np.load(out/'late_actual.npz');v=f['u'];sl=float(f['t']);z=v*np.exp(-NU*l*(b-sl))*band
  late=dict(t=sl,length=b-sl,Z=g.inner(v,v,l),signed_endpoint=g.inner(e,x-z,l)/M,phase_selector_margin=(np.sqrt(max(0.,g.inner(x,x,l)-g.inner(y,y,l)))-np.sqrt(g.inner(z,z,l)))/np.sqrt(M),energy_approx=(g.inner(v,v,l)+history[-1]['Z'])*(b-sl)/2)
  late['fraction_of_I']=late['signed_endpoint']/I;late['fraction_of_kappa2']=late['signed_endpoint']/KAPPA**2
 summary=dict(status='numerical first-doubling replay',scope='same frozen t0 periodic reachable lattice Galerkin, not continuous first passage, not R3 theorem; matched controls separately required',N=N,dt=dt,shape=g.shape,cut=g.cut,steps=len(history)-1,M=M,U0=U0,nu=NU,band=[g.a,g.cut**2],low_cut=g.a/2,transition_cut=M/U0,extreme_M2_selector_empty=g.cut**2<M*M,first_passage=bracket,terminal=t,Z=history[-1]['Z'],max_stage_tail=maxt,max_stage_CFL=maxc,endpoint_I=I,delta=delta,Theta=Theta,Pj=prod,M_over_Psq=M/prod**2,Aclock=aa,Bclock=B,Eclock=E,Dclock=D,Ediff=(U0-history[-1]['U'])/(2*NU),AP=aa*prod,AB=aa*B,kappa2=float(KAPPA**2),J=J,J_defect=J-I,heat_exact=heat_exact,heat_quad=integ('phi2'),heat_ratio2_initial=rows[0]['heat_ratio2'],old_grad2=g.inner(y,y,l),new_grad2=g.inner(e,e,l),phase_cross=2*g.inner(y,e,l),band_grad2=g.inner(x,x,l),diagonal_temporal_sum=diag_sum,cross_temporal_sum=cross_sum,old_cross_temporal_sum=old_cross,gram_telescope_defect=diag_sum+cross_sum-g.inner(e,e,l),old_telescope_defect=old_cross-2*g.inner(y,e,l),high_signed=integ('high'),low_signed=integ('low'),old_signed=integ('J_old'),transition_signed=integ('J_transition'),fresh_high_signed=integ('J_high'),min_injection=min(r['J'] for r in rows),max_injection=max(r['J'] for r in rows),min_rho2=min(r['rho2'] for r in rows),max_rho2=max(r['rho2'] for r in rows),offrecord_positive_log_variation=history[-1]['positive_log_variation']-np.log(history[-1]['record']/M),late=late,energy_neutral_max=max(abs(r['energy_N']) for r in rows),max_low_split_error=max(abs(r['low_split_error']) for r in rows),max_gram_residual=max(abs(r['gram_residual']) for r in rows),max_J_parts_defect=max(abs(r['J_parts_defect']) for r in rows),time_elapsed=time.monotonic()-tstart,samples=samples)
 # Positive trapezoid weights on the actual entire stage. Per-mode temporal determinant is an exact discrete identity; retain floating negative residual if any.
 wlam=g.wf*l/M;pos=float(np.sum(wlam*C0*C1));actual=float(np.sum(wlam*np.sum(abs(C2)**2,axis=0)));dets=wlam*(C0*C1-np.sum(abs(C2)**2,axis=0));det=float(dets.sum());det_variance=float(np.sum(wlam*C0*varQ))
 def variation(v):
  d=np.diff(v);return dict(initial=float(v[0]),final=float(v[-1]),up=float(np.maximum(d,0).sum()),down=float(np.minimum(d,0).sum()),signed=float(v[-1]-v[0]))
 def col(k):return np.array([r[k] for r in rows])
 O,T,H,OT,OH,TH=[col(k) for k in ['gram_old','gram_transition','gram_high','gram_old_transition','gram_old_high','gram_transition_high']]
 summary.update(replay_verified_count=replay_verified,all_accepted_sha_verified=replay_verified==len(history),relative_force_temporal_determinant=dict(scope='exact discrete positive-weight square, not continuous pair-integral certificate',positive=pos,regenerated=actual,deficit=det,identity_error=pos-actual-det,negative_roundoff_mass=float(np.minimum(dets,0).sum()),independent_weighted_variance=det_variance,variance_residual=det-det_variance,deficit_fraction=det/pos),relative_time_pairs=time_rows,Gram_variation=dict(old=variation(O),transition=variation(T),high=variation(H),twice_old_transition=variation(2*OT),twice_old_high=variation(2*OH),twice_transition_high=variation(2*TH),fresh=variation(T+H+2*TH),total=variation(O+T+H+2*(OT+OH+TH))))
 jdump(summary,out/'summary.json');print('NEMESIS_COMPLETE_NUMERICAL_RECORD',json.dumps(summary),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--N',type=int,required=True);p.add_argument('--dt',type=float,required=True);p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--native-minutes',type=float,required=True);p.add_argument('--total-minutes',type=float,required=True);a=p.parse_args();run(a.N,a.dt,a.out,a.native_minutes,a.total_minutes)
