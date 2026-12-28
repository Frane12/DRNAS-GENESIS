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
def diag(h,n,cut,t,pad):
 f=fft.fftfreq(n,1/n).astype(int);z=np.arange(n//2+1)
 a=np.zeros((3,pad,pad,pad//2+1),complex)
 ids=np.argwhere(np.any(h!=0,axis=0));a[:,f[ids[:,0]]%pad,f[ids[:,1]]%pad,ids[:,2]]=h[:,ids[:,0],ids[:,1],ids[:,2]]
 assert np.sum(np.any(a!=0,axis=0))==len(ids)
 f=fft.fftfreq(pad,1/pad);r=fft.rfftfreq(pad,1/pad);k=np.meshgrid(f,f,r,indexing='ij',sparse=True);l=sum(x*x for x in k);w=np.full((1,1,pad//2+1),2.);w[...,0]=w[...,-1]=1.
 mom=np.sum(abs(a)**2,axis=0)*w;U=float(mom.sum());Z=float((mom*l).sum());A=float((mom*l*l).sum());del mom
 inv=lambda q:fft.irfftn(q,s=(pad,pad,pad),axes=(-3,-2,-1),norm='forward',workers=3)
 fr=lambda q:fft.rfftn(q,axes=(-3,-2,-1),norm='forward',workers=3)
 u=inv(a);speed=np.sqrt(np.sum(u*u,axis=0));Y=float(np.mean(speed**3)/3)
 ph=np.zeros(l.shape,complex)
 for i in range(3):
  for j in range(i,3):ph-=(1 if i==j else 2)*k[i]*k[j]*fr(u[i]*u[j])
 ph=np.divide(ph,l,out=np.zeros_like(ph),where=l>0);p=inv(ph)
 gradcost=ampcost=Wp=0.;adv=np.zeros_like(u)
 for j in range(3):
  gu=inv(1j*k[j]*a);ds=np.sum(u*gu,axis=0);ds=np.divide(ds,speed,out=np.zeros_like(ds),where=speed>0)
  gradcost+=float(np.mean(speed*np.sum(gu*gu,axis=0)));ampcost+=float(np.mean(speed*ds*ds));Wp+=float(np.mean(p*u[j]*ds));adv-=u[j]*gu
 D3=nu*(gradcost+ampcost)
 pg=0.
 for i in range(3):
  gp=inv(1j*k[i]*ph);pg-=float(np.mean(speed*u[i]*gp));adv[i]-=gp
 visc=-nu*inv(l*a);viscY=float(np.mean(speed*np.sum(u*visc,axis=0)));fullY=float(np.mean(speed*np.sum(u*(adv+visc),axis=0)));del visc
 nh=fr(adv);nh[:,l>cut*cut]=0;nat=inv(nh);nativeY=float(np.mean(speed*np.sum(u*nat,axis=0)))+viscY;gal=nativeY-fullY
 return dict(t=t,n=n,pad=pad,cut=cut,U=U,Z=Z,A=A,Y=Y,D3=D3,D_grad=nu*gradcost,D_amp=nu*ampcost,Wp=Wp,Wp_grad=pg,viscY=viscY,fullY=fullY,nativeY=nativeY,GalCorr=gal,full_identity_error=fullY+D3-Wp,pressure_error=pg-Wp,visc_error=viscY+D3,w=1/(1+np.log(Z/M0)),weighted_D3=D3/(1+np.log(Z/M0)),weighted_Wp=Wp/(1+np.log(Z/M0)))
def main():
 all=[]
 for j,item in enumerate([None]+spec):
  try:
   h,n,cut,t=init() if item is None else load(*item)
   pad=fft.next_fast_len(max(32,4*cut+2));pad=2*((pad+1)//2)
   pad2=2*((fft.next_fast_len(max(pad+8,int(1.125*pad)))+1)//2)
   r=diag(h,n,cut,t,pad); rr=diag(h,n,cut,t,pad2);all.append(rr)
   print('D3_ACTUAL_SAMPLE',json.dumps(dict(base=r,refined=rr,difference={k:rr[k]-r[k] for k in ('Y','D3','Wp','nativeY','GalCorr')})),flush=True)
   del h;gc.collect()
  except Exception as e: print('D3_ABSTAIN',j,str(e),flush=True);break
 if len(all)>1:
  t=np.array([r['t'] for r in all]);integ={k:float(np.trapezoid([r[k] for r in all],x=t)) for k in ('D3','Wp','weighted_D3','weighted_Wp','nativeY','GalCorr')}
  dy=all[-1]['Y']-all[0]['Y'];integ['deltaY']=dy;integ['unweighted_sparse_quadrature_defect']=dy+integ['D3']-integ['Wp']-integ['GalCorr']
  print('D3_SPARSE_SUMMARY',json.dumps(dict(samples=len(all),scope='sparse actual prefix only, numerical quadrature without continuous error enclosure; monotone samples only; no full first stage',values=integ)),flush=True)
if __name__=='__main__':main()
