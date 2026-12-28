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

def donor(h,n,cut,t):
 f=fft.fftfreq(n,1/n);r=fft.rfftfreq(n,1/n);k=np.meshgrid(f,f,r,indexing='ij',sparse=True);l=sum(x*x for x in k);w=np.full((1,1,n//2+1),2.);w[...,0]=w[...,-1]=1.
 specE=np.sum(abs(h)**2,axis=0)*w;U=float(specE.sum());Z=float((specE*l).sum())
 inv=lambda q:fft.irfftn(q,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=3)
 fr=lambda q:fft.rfftn(q,axes=(-3,-2,-1),norm='forward',workers=3)
 assert 3*cut<n
 u=inv(h);adv=np.zeros_like(u)
 for i in range(3):adv-=u[i]*inv(1j*k[i]*h)
 ah=fr(adv);tangent_spec=2*w*np.real(np.sum(np.conj(h)*ah,axis=0))-2*nu*l*specE
 div=np.sum([(k[i]*h[i]) for i in range(3)],axis=0)
 out=[]
 for label in ('fixed','sample_record_dynamic'):
  for S0 in (3.,6.,12.):
   S=S0 if label=='fixed' or t==0. else S0*(Z/M0)**.1*(100.010016/U)**.5
   sel=l>S*S
   out.append(dict(label=label,S0=S0,S=S,E_H=float(np.sum(specE[sel])),Z_H=float(np.sum((l*specE)[sel])),fixed_cut_instant_tangent=float(np.sum(tangent_spec[sel])),nonlinear=float(np.sum((tangent_spec+2*nu*l*specE)[sel])),viscous=float(-2*nu*np.sum((l*specE)[sel]))))
 return dict(t=t,U=U,Z=Z,Z_div=float((w*abs(div)**2).sum()),Eprime=float(tangent_spec.sum()),rows=out)
if __name__=='__main__':
 for item in [None]+spec:
  h,n,cut,t=init() if item is None else load(*item)
  print('DONOR',json.dumps(donor(h,n,cut,t)),flush=True);del h;gc.collect()
