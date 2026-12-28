#!/usr/bin/env python3
"""Read only selected historical full native extreme fields. No evolution; sparse numerical quadrature."""
import urllib.request, numpy as np, scipy.fft as fft, io, hashlib, json, concurrent.futures, gc
B='https://raw.githubusercontent.com/Frane12/DRNAS-GENESIS/2526746ae745862c85e7ddce39b85c2991a1d829/research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/'
nu=1e-8; M0=1348.250064
spec=[('results/N64_dt5e-05.npz','43d3713ed0028a602a76c4a70713a7b161b274f1',0,.012),('segment2/N96_dt5e-05.npz','b1a4c3ff61938e26339158d13ae21d25f8b0a8d9',0,.024),('segment3/N96_dt0.0001.npz','fa1e9d5868fe752d427432ca2199c1395175e5e0',0,.0384),('raw_segment4/N128_dt0.00015_snapshot_677.npz','b0dffbdc5c6df5fe1b78c769a24f92ecd1476acd22221994ba2c713c6478577c',3,.045),('causal_segment5/archive/N160_t051525.npz','fab917b8eb394d13bbaca24879e9cbebe9debdc8f2dc1308e6f762a7b4f20c42',3,.051525),('causal_segment6/archive/N192_t06045.npz','a6fc61a7d1b239a4f2f3c30d19fbd1568e9bb05332623936e199c6483f0b7ee5',6,.06045)]
def fetch(p): return urllib.request.urlopen(B+p,timeout=60).read()
def load(p,pin,nparts,t):
 if nparts:
  with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex: raw=b''.join(ex.map(fetch,[p+'.part%02d'%i for i in range(1,nparts+1)]))
  assert hashlib.sha256(raw).hexdigest()==pin
 else:
  raw=fetch(p);assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==pin
 with np.load(io.BytesIO(raw)) as z:
  n=int(z['n']);cut=int(z['cut']);tt=float(z['t']);assert abs(tt-t)<1e-12 and float(z['nu'])==nu
  if 'half' in z:
   h=z['half'];ix=(-np.arange(n))%n;full=np.concatenate([h,np.conj(h[:,ix][:,:,ix][:,:,:,1:n//2][:,:,:,::-1])],axis=-1)
   assert hashlib.sha256(np.ascontiguousarray(full).view(np.uint8)).hexdigest()==str(z['fourier_sha']);del full
  else:h=z['u'][:,:,:,:n//2+1].copy()
 return h,n,cut,tt
def init():
 n=32;h=np.zeros((3,n,n,n//2+1),complex)
 for k,v in [((3,0,0),[0,-3j,3]),((0,4,0),[-4j,0,4]),((3,4,0),[-.04j,.03j,-.05]),((0,0,2),[.002,.002j,0])]:
  i,j,z=k;h[:,i%n,j%n,z]=v
  if z==0:h[:,-i%n,-j%n,z]=np.conj(v)
 return h,n,9,0.

# Frozen numerical gates, selected before evaluating any HH sum.
GATES=[(2.,3.,3.),(8.,6.,6.),(16.,12.,12.)]
def calc(h,n,cut,t,pad,gates=GATES,core=False):
 f=fft.fftfreq(n,1/n).astype(int); a=np.zeros((3,pad,pad,pad//2+1),complex)
 ids=np.argwhere(np.any(h!=0,axis=0));a[:,f[ids[:,0]]%pad,f[ids[:,1]]%pad,ids[:,2]]=h[:,ids[:,0],ids[:,1],ids[:,2]]
 assert np.sum(np.any(a!=0,axis=0))==len(ids)
 f=fft.fftfreq(pad,1/pad);r=fft.rfftfreq(pad,1/pad);k=np.meshgrid(f,f,r,indexing='ij',sparse=True);l=sum(x*x for x in k);w=np.full((1,1,pad//2+1),2.);w[...,0]=w[...,-1]=1.
 mom=np.sum(abs(a)**2,axis=0)*w;U=float(mom.sum());Z=float((mom*l).sum());A=float((mom*l*l).sum());del mom
 U0=100.010016 if not core else U; z0=M0 if not core else Z
 inv=lambda q:fft.irfftn(q,s=(pad,pad,pad),axes=(-3,-2,-1),norm='forward',workers=3)
 fr=lambda q:fft.rfftn(q,axes=(-3,-2,-1),norm='forward',workers=3)
 def pressure(u):
  ph=np.zeros(l.shape,complex)
  for i in range(3):
   for j in range(i,3):ph-=(1 if i==j else 2)*k[i]*k[j]*fr(u[i]*u[j])
  return np.divide(ph,l,out=np.zeros_like(ph),where=l>0)
 u=inv(a);speed=np.sqrt(np.sum(u*u,axis=0));ph=pressure(u)
 gnorm=np.zeros_like(speed);amp=np.zeros_like(speed);uds=np.zeros_like(speed);adv=np.zeros_like(u)
 for j in range(3):
  gu=inv(1j*k[j]*a);ds=np.sum(u*gu,axis=0);ds=np.divide(ds,speed,out=np.zeros_like(ds),where=speed>0)
  gnorm+=np.sum(gu*gu,axis=0);amp+=ds*ds;uds+=u[j]*ds;adv-=u[j]*gu
 Lu=inv(l*a);T=float(np.mean(np.sum(Lu*adv,axis=0)));Zp=2*T-2*nu*A
 pgrad_dot=np.zeros_like(speed)
 for i in range(3):
  gp=inv(1j*k[i]*ph);pgrad_dot-=u[i]*gp;adv[i]-=gp
 # actual full unprojected continuum-polynomial tangent, and native Galerkin projected counterpart
 full_udot=np.sum(u*(adv-nu*Lu),axis=0)
 ah=fr(adv);ah[:,l>cut*cut]=0
 native_udot=np.sum(u*(inv(ah)-nu*Lu),axis=0)
 del ah,adv,Lu
 out=[]
 for label in ('fixed','sample_record_dynamic'):
  if core and label!='fixed': continue
  for h0,R0,S0 in gates:
   zr=1. if t==0. else Z/z0; ur=1. if t==0. else U0/U
   H=h0 if label=='fixed' else h0*zr**.25;R=R0 if label=='fixed' else R0*zr**.25*ur**.5;S=S0 if label=='fixed' else S0*zr**.1*ur**.5
   exc=np.maximum(speed-H,0);qn=np.divide(exc*exc,speed,out=np.zeros_like(speed),where=speed>0)
   divq=np.where(speed>H,1-np.divide(H*H,speed*speed,out=np.zeros_like(speed),where=speed>0),0)*uds
   qhat=fr(divq);pair=(np.conj(qhat)*w)
   Plo=float(np.sum((pair*ph).real,where=l<=R*R))
   Ptotal=float(np.sum((pair*ph).real))
   UH=inv(a*(l>S*S));HH=pressure(UH);del UH
   Phh=float(np.sum((pair*HH).real,where=l>R*R))
   Plowdonor=float(np.sum((pair*(ph-HH)).real,where=l>R*R));del HH,pair,qhat
   direct=float(np.mean(qn*pgrad_dot))
   D3=nu*float(np.mean(qn*(gnorm-amp)+2*exc*amp));Sh=float(np.mean(exc**3)/3);Jh=float(np.mean(exc**2));weight=1/(1+np.log(Z/z0))
   dyn=label!='fixed';rec_memory=(weight*weight*Sh+((weight*H/4)*Jh if dyn else 0))*max(Zp/Z,0)
   fullY=float(np.mean(qn*full_udot));natY=float(np.mean(qn*native_udot))
   out.append(dict(label=label,h0=h0,R0=R0,S0=S0,h=H,R=R,S=S,U=U,Z=Z,A=A,Zprime=Zp,T=T,Sh=Sh,Jh=Jh,active_fraction=float(np.mean(speed>H)),P_low_output=Plo,P_low_donor_high_output=Plowdonor,P_HH_high_output=Phh,P_direct_gradient=direct,P_total=Ptotal,P_partition_defect=Plo+Plowdonor+Phh-Ptotal,P_IBP_defect=Ptotal-direct,D3h=D3,full_tangent=fullY,native_tangent=natY,GalCorr=natY-fullY,entropy_identity_defect=fullY+D3-direct,w=weight,conditional_record_memory_rate=rec_memory,sample_record_dynamic_note='uses sampled M=Z; instantaneous rate conditional on true increasing record, not claimed',conditional_weighted_HH_minus_memory=weight*Phh-rec_memory))
 return dict(t=t,pad=pad,n=n,cut=cut,U=U,Z=Z,A=A,maxspeed=float(speed.max()),Zprime=Zp,rows=out)
def core_init():
 n=16;f=fft.fftfreq(n,1/n);x,y,z=np.meshgrid(2*np.pi*np.arange(n)/n,2*np.pi*np.arange(n)/n,2*np.pi*np.arange(n)/n,indexing='ij');a=2;b=1;eps=.1
 u=np.array([a*np.cos(z)+eps*(np.cos(y)-np.sin(x+y)),b*np.sin(z)+eps*(np.cos(x)+np.sin(x+y)),np.zeros_like(x)])
 # exact coefficients from trig functions (do not retain floating-grid tiny spurious modes)
 h=np.zeros((3,n,n,n//2+1),complex)
 h[:,0,0,1]=[a/2,-1j*b/2,0]
 for k,v in [((0,1),[eps/2,0,0]),((1,0),[0,eps/2,0]),((1,1),[1j*eps/2,-1j*eps/2,0])]:
  i,j=k;h[:,i,j,0]=v;h[:,-i%n,-j%n,0]=np.conj(v)
 return h,n,2,0.
def main():
 for j,item in enumerate([None]+spec):
  h,n,cut,t=init() if item is None else load(*item)
  pad=2*((fft.next_fast_len(max(32,4*cut+2))+1)//2)
  pad2=2*((fft.next_fast_len(max(pad+8,int(1.125*pad)))+1)//2)
  rr=calc(h,n,cut,t,pad);ss=calc(h,n,cut,t,pad2)
  print('HH_ROW',json.dumps({'base':rr,'refined':ss}),flush=True);del h;gc.collect()
 # CORE periodic precursor only. No R3 localization promoted.
 h,n,cut,t=core_init()
 print('HH_CORE',json.dumps({'base':calc(h,n,cut,t,64,[(.1,.5,.5),(.1,1.5,1.5)],True),'refined':calc(h,n,cut,t,96,[(.1,.5,.5),(.1,1.5,1.5)],True)}),flush=True)
if __name__=='__main__':
 import sys
 if '--origin-refine' in sys.argv:
  h,n,cut,t=init();print('HH_ROW',json.dumps({'base':calc(h,n,cut,t,128),'refined':calc(h,n,cut,t,192)}),flush=True)
  h,n,cut,t=core_init();print('HH_CORE',json.dumps({'base':calc(h,n,cut,t,64,[(.1,.5,.5),(.1,1.5,1.5)],True),'refined':calc(h,n,cut,t,96,[(.1,.5,.5),(.1,1.5,1.5)],True)}),flush=True)
 else: main()
