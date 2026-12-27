"""Independent temporal-w audit, existing native fields and phase-aligned MAC interpolants.
Spatial averages on periodic [0,2pi)^3. Z=||omega||^2 (twice old DRNAS Z).
Full quadratic tangent w includes all |k_i|<=2K; pad >5K for cubic-in-(u,w) pairings.
Input cutoff and Leray projection alter MAC fields; this is not native MAC w.
"""
import json,sys,hashlib,zipfile,math,gc
from pathlib import Path
import numpy as np
from scipy import fft
def avg(x):return float(np.mean(x))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross_i(a,b,i):
 j=(i+1)%3;l=(i+2)%3
 return a[j]*b[l]-a[l]*b[j]
def keys(n,mobile):
 a=fft.fftfreq(n,1/n).round();b=fft.rfftfreq(n,1/n).round()
 return [b[None,None,:],a[None,:,None],a[:,None,None]] if mobile else [a[:,None,None],a[None,:,None],b[None,None,:]]
def prepare_mobile(raw):
 n=raw.shape[-1];K=n//3-1;h=2*np.pi/n;ks=keys(n,True);k2=sum(x*x for x in ks)
 mul=np.where((ks[0]==0)|(ks[0]==n/2),1.,2.)/n**6
 hh=[fft.rfftn(raw[i].astype(float),workers=2) for i in range(3)]
 e=.5*sum(abs(x)**2 for x in hh)*mul; lam=sum(4*np.sin(x*h/2)**2/h**2 for x in ks)
 mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(x)<=K for x in ks)))
 lost=[float(np.sum(e[~mask]*lam[~mask]**j)/np.sum(e*lam**j)) for j in (0,1,2)]
 for i in range(3):
  hh[i]*=mask;hh[i]*=np.exp(-.5j*h*ks[i])
 kdot=sum(ks[i]*hh[i] for i in range(3))
 norm=float(np.sum(sum(abs(x)**2 for x in hh)*mul))
 q=np.divide(kdot,k2,out=kdot,where=k2!=0);q[0,0,0]=0
 removed=float(np.sum(k2*abs(q)**2*mul)/norm)
 for i in range(3):hh[i]-=ks[i]*q
 return hh,K,dict(discarded_MAC_E_Z_D_fractions=lost,realignment_projection_E_fraction=removed)
def embed(h,n,K,m):
 q=np.zeros((m,m,m//2+1),complex)
 for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
  for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
   q[X,Y,:K+1]=h[x,y,:K+1]*(m/n)**3
 return q
def audit(h,K,nu,mobile,pad=None):
 n=h[0].shape[0]
 m=fft.next_fast_len(5*K+2) if pad is None else pad
 while m%2:m=fft.next_fast_len(m+1)
 assert m>5*K
 ks=keys(m,mobile);k2=sum(x*x for x in ks);last=ks[0] if mobile else ks[2]
 mult=np.where((last==0)|(last==m/2),1.,2.)/m**6
 def inv(x):return fft.irfftn(x,s=(m,m,m),workers=2)
 def fw(x):return fft.rfftn(x,workers=2)
 def sumw(x):return float(np.sum(x*mult))
 def sip(a,b):return sumw((a.conj()*b).real)
 def curlh(h,i):
  j=(i+1)%3;l=(i+2)%3
  return 1j*(ks[j]*h[l]-ks[l]*h[j])
 uh=[embed(x,n,K,m) for x in h]
 E=Z=D=Xi0=0.;mean2=0.
 for x in uh:
  e=abs(x)**2
  E+=.5*sumw(e);Z+=sumw(k2*e);D+=nu*sumw(k2*k2*e)
  Xi0+=sumw(np.divide(e,k2,out=np.zeros_like(e),where=k2>0))
  mean2+=abs(x[0,0,0]/m**3)**2
  del e
 Em=E-.5*mean2
 u=[inv(x) for x in uh];om=[inv(curlh(uh,i)) for i in range(3)]
 wh=[fw(cross_i(u,om,i)) for i in range(3)]
 P=sum(sip(wh[i],k2*uh[i]) for i in range(3))
 lk=sum(ks[i]*wh[i] for i in range(3))
 lk=np.divide(lk,k2,out=lk,where=k2>0);lk[0,0,0]=0
 mask2=np.logical_and.reduce(np.broadcast_arrays(*(abs(v)<=2*K for v in ks)))
 leakage=0.
 for i in range(3):
  wh[i]-=ks[i]*lk;wh[i]-=nu*k2*uh[i]
  leakage+=sumw(abs(wh[i])**2*~mask2)
  wh[i]*=mask2
 del lk,mask2
 W=H=Dw=uw=wm=0.
 for i in range(3):
  a=abs(wh[i])**2;W+=.5*sumw(a);Dw+=sumw(k2*a);H+=sip(uh[i],k2*wh[i]);uw+=sip(uh[i],wh[i]);wm+=abs(wh[i][0,0,0]/m**3)**2
  del a
 g=H/Z;F=W/Z**2
 assert abs(H-(P-D))<2e-9*max(1.,abs(H),abs(P),abs(D))
 assert abs(uw+nu*Z)<2e-10*max(1.,nu*Z)
 w=[inv(x) for x in wh];r=[w[i]-g*u[i] for i in range(3)]
 # dyadic shells mean bin 0, k in [1,2) bin 1, [2,4) bin 2, ...
 si=np.floor(.5*np.log2(np.maximum(k2,1.))).astype(np.int64)+1;si[k2==0]=0
 sf=si.ravel();ns=int(sf.max())+1
 rad=k2.astype(np.int64).ravel();nr=int(rad.max())+1
 def bins(x):
  return np.bincount(sf,weights=(x*mult).ravel(),minlength=ns)
 def radial(x):
  return np.bincount(rad,weights=(x*mult).ravel(),minlength=nr)
 rq=np.zeros(nr);rz=rq.copy();rw=rq.copy();rt=rq.copy();ru=rq.copy()
 zj=np.zeros(ns);hj=zj.copy();dj=zj.copy();wj=zj.copy();ej=zj.copy()
 for i in range(3):
  a=abs(uh[i])**2;b=abs(wh[i])**2
  pair=(uh[i].conj()*wh[i]).real
  zj+=bins(k2*a);hj+=bins(k2*pair);dj+=bins(k2*b);wj+=.5*bins(b);ej+=.5*bins(a)
  rq+=radial(pair);rz+=radial(k2*a);rw+=radial(b);ru+=radial(a)
  del pair
  del a,b
 gj=np.divide(hj,zj,out=np.zeros_like(zj),where=zj>0)
 gm=gj[si]; dev=np.zeros(ns)
 for i in range(3):
  dev+=bins(k2*abs(wh[i]-gm*uh[i])**2)
 del gm
 spread=zj*(gj-g)**2;parallel=H*H/Z
 Dr=sum(sumw(k2*abs(wh[i]-g*uh[i])**2) for i in range(3));Er=.5*avg(dot(r,r))
 assert abs(Dw-parallel-spread.sum()-dev.sum())<2e-10*max(1.,Dw)
 assert abs(Dr-spread.sum()-dev.sum())<2e-10*max(1.,Dw)
 # Distinct temporal q_w sector, using exact polynomial condition.
 w2=dot(w,w);l2=sum(cross_i(u,w,i)**2 for i in range(3)); qhi=l2>.5*Z*w2
 qmax=float(np.max(np.divide(l2,Z*w2,out=np.zeros_like(l2),where=w2>0)))
 Bfrac=avg(qhi);BW=avg(w2*qhi)/2
 WP_rot=BP=BD=0.
 for i in range(3):
  cw=inv(curlh(wh,i));src=-cross_i(u,w,i)*cw;d=nu*cw*cw
  WP_rot+=avg(src-d);BP+=avg(src*qhi);BD+=avg(d*qhi)
  del cw,src,d
 del w2,l2,qhi
 # Independent full tangent via -u.grad w - w.grad u, no pressure needed for
 # pairing with solenoidal modes; derive the strain/rotation shell split independently.
 ta=np.zeros(ns);ts=ta.copy();tr=ta.copy();ht=ta.copy()
 physical_wstrain=physical_rstrain=0.
 for i in range(3):
  adv=np.zeros_like(w[i]);strrot=np.zeros_like(w[i]);rs=np.zeros_like(w[i])
  for j in range(3):
   du=inv(1j*ks[j]*uh[i]);dw=inv(1j*ks[j]*wh[i])
   adv-=u[j]*dw;strrot-=w[j]*du;rs-=r[j]*du
   del du,dw
  physical_wstrain+=avg(w[i]*strrot);physical_rstrain+=avg(r[i]*rs)
  del rs
  rot=.5*cross_i(w,om,i)
  # total -w.grad u = -S w + .5 w x omega.
  for label,field in [('a',adv),('s',strrot-rot),('r',rot)]:
   nh=fw(field)
   pair=bins((wh[i].conj()*nh).real)
   if label=='a':ta+=pair
   elif label=='s':ts+=pair
   else:tr+=pair
   p_u=(uh[i].conj()*nh).real;ht+=bins(k2*p_u);rt+=radial(p_u)
   del nh,pair,p_u
  p_u=(uh[i].conj()*wh[i]).real;ht-=nu*bins(k2*k2*p_u);rt-=nu*radial(k2*p_u);del p_u
  del adv,strrot,rot,field
 Wdotj=ta+ts+tr-nu*dj
 Wdot=float(Wdotj.sum());Hdot=float((dj+ht).sum());Fdot=Wdot/Z**2-4*g*F
 WW=2*g*W+physical_rstrain-nu*Dr
 scale=max(1.,abs(Wdot),nu*Dw,abs(physical_wstrain))
 assert abs(Wdot-WP_rot)<1e-8*scale,(Wdot,WP_rot)
 assert abs(Wdot-(physical_wstrain-nu*Dw))<1e-8*scale
 assert abs(Wdot-WW)<1e-8*scale,(Wdot,WW)
 assert abs(ta.sum())<1e-8*scale and abs(tr.sum())<1e-8*scale
 eta=Xi0-4*Em*Em/Z;Xi=Z*Xi0/(4*Em*Em)-1
 # Use exactly mean-free projection in the inverse spectral bound; mean affects
 # Galilean temporal tangent, so report original means rather than silently deleting them.
 rhs=(nu*Z+2*Em*g)**2/eta if eta>1e-14*Xi0 else None
 if rhs is not None:assert rhs<=Dr+1e-8*max(1.,Dr),(rhs,Dr)
 levels=np.arange(nr,dtype=float);Kstar=Z**(3/7)
 clip=np.minimum(levels,Kstar*Kstar)
 gamma=float(np.dot(clip,ru)/Z);Hlow=float(np.dot(clip,rq));Hhigh=H-Hlow
 assert abs(np.dot(levels,rq)-H)<1e-8*max(1.,abs(H))
 cuts=[]
 for kk in sorted(set([0.,1.,2.,4.,8.,16.,32.,64.,128.,Kstar])):
  keep=levels>kk*kk
  Q=float(rq[keep].sum());Dkin=nu*float(rz[keep].sum());Qprime=float((rw[keep]+rt[keep]).sum())
  cuts.append(dict(K=kk,Pi=Q+Dkin,Dkin=Dkin,Q=Q,Qprime_frozen_cut=Qprime,Z_high=float(rz[keep].sum()),W_high=.5*float(rw[keep].sum())))
 shell_flux_defect=float(np.dot(levels,rq)-H)
 shells=[dict(bin=j,lower=0 if j==0 else 2**(j-1),upper=1 if j==0 else 2**j,E=float(ej[j]),Z=float(zj[j]),H=float(hj[j]),g=float(gj[j]),W=float(wj[j]),D_w=float(dj[j]),spectral_spread=float(spread[j]),shape_mismatch=float(dev[j]),advective=float(ta[j]),strain=float(ts[j]),rotation=float(tr[j]),Wdot=float(Wdotj[j]),Hdot=float(dj[j]+ht[j])) for j in range(ns)]
 return dict(n=n,K=K,pad=m,nu=nu,E=E,Z=Z,P=P,D=D,H=H,g=g,W=W,Wprime=Wdot,Hprime=Hdot,F=F,Fprime=Fdot,grad_w2=Dw,grad_r2=Dr,r_energy=Er,r_strain_signed=physical_rstrain,w_strain_signed=physical_wstrain,
             Wprime_rot=WP_rot,Wprime_r_identity=WW,Wprime_r_defect=Wdot-WW,Wprime_rot_defect=Wdot-WP_rot,
             shell_advection_sum=float(ta.sum()),shell_rotation_sum=float(tr.sum()),shell_strain_sum=float(ts.sum()),
             parallel=parallel,between_shell_spread=float(spread.sum()),within_shell_mismatch=float(dev.sum()),diss_decomp_defect=float(Dw-parallel-spread.sum()-dev.sum()),
             q_w_lambda=.5,q_w_max=qmax,q_w_B_volume_fraction=Bfrac,q_w_W_B=BW,q_w_B_W_fraction=BW/W,q_w_B_production=BP,q_w_B_dissipation=BD,q_w_B_Wprime=BP-BD,
             mean_u2=mean2,mean_w2=wm,E_mean_free=Em,inv_grad2=Xi0,Xi=Xi,eta=eta,grad_r2_lower=rhs,grad_r2_lower_fraction=rhs/Dr if rhs is not None and Dr>0 else None,
             cutoff_Kstar=Kstar,clipped_gamma=gamma,clipped_Hlow=Hlow,clipped_Hhigh=Hhigh,flux_cuts=cuts,flux_H_identity_defect=shell_flux_defect,full_w_squared_leakage=leakage,H_identity_defect=H-(P-D),energy_tangent_defect=uw+nu*Z,shells=shells)
def main():
 kind=sys.argv[1]
 if kind=='native':
  p=Path(sys.argv[2]);expected=sys.argv[3]
  with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==expected
  with np.load(p,allow_pickle=False) as ck:h=ck['h'];n=int(ck['n']);t=float(ck['t']);nu=float(ck['nu'])
  r=audit(h,63,nu,False);r.update(t=t,source=str(p.name),source_sha256=expected,source_kind='N192 verified eligible native state')
 else:
  base=Path(sys.argv[2]);name=sys.argv[3];field=sys.argv[4]
  assets=json.load((base/'native.json').open());asset=next(x for x in assets if x['asset']['name']==name)
  p=base/name;expected=asset['asset']['sha256']
  with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==expected
  n=int(asset['params']['N']);nu=float(asset['params']['nu']);f=next(x for x in asset['field_results'] if x['field']==field)
  with zipfile.ZipFile(p) as z:raw=np.frombuffer(z.read(field),dtype='<f4').reshape(4,n,n,n)
  hh,K,meta=prepare_mobile(raw);del raw
  r=audit(hh,K,nu,True);r.update(t=f['t'],source=name,source_sha256=expected,field=field,source_kind='phase-aligned Leray-projected continuum interpolant of MAC FP32 faces',native_flag=f['flag'],MAC_logged_H=f['logged_H'],MAC_logged_Z=f['Z'],**meta)
 print(json.dumps(r))
if __name__=='__main__':main()
