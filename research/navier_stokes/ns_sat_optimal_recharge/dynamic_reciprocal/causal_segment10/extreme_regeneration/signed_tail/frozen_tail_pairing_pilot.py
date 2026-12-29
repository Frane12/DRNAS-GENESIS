"""Frozen field, float64, discrete FFT only. No continuous certification."""
import numpy as np
from scipy import fft
import zipfile,io,hashlib,sys,json
from pathlib import Path
from math import sqrt
NU=1e-8;U0=100.010016;Z0=1348.250064;B=sqrt(42633232353520000/10**12)
D=(3,4,2)
PINS={
'primary':('0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06','9fc75e2c3770fa7a96a1a7655ad5193c9d918eecce60e8a7c1d60dc17320382f',1650.9854438508935),
'spatial':('74260996bd7ef00491fcb5689001322aee621be390e6e3af6a55bb944eadec05','386200e37d284bfd4f39f5bf19004b1758bc67fa11ae67c683e2d2725ac4ebd9',1650.985443850894)}
def dot(a,b):return np.einsum('i...,i...->...',a,b)
def norm(a):return np.sqrt(dot(a,a))
def measure(lane,n):
 sha,field_sha,M=PINS[lane]; path=Path(lane+'.zip')
 assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
 with zipfile.ZipFile(path) as z:
  a=np.load(io.BytesIO(z.read('sample_03000000.npz')));coeff,k=a['u'],a['k']
  assert hashlib.sha256(np.ascontiguousarray(coeff).view(np.uint8)).hexdigest()==field_sha==str(a['sha'])
  assert float(a['t'])==.03 and float(a['nu'])==NU
 shape=tuple(n//d for d in D)
 assert np.max(np.abs(k))*4<n and all(s%2==0 for s in shape)
 fr=lambda a:fft.rfftn(a,axes=(-3,-2,-1),norm='forward',workers=3)
 inv=lambda a:fft.irfftn(a,s=shape,axes=(-3,-2,-1),norm='forward',workers=3)
 freq=[np.rint(fn(s,1/s))*d for fn,s,d in zip((fft.fftfreq,fft.fftfreq,fft.rfftfreq),shape,D)]
 # Measurement cutoff uses actual frequency magnitudes, not zeroed Nyquist labels.
 phys2=sum(x*x for x in np.meshgrid(*freq,indexing='ij',sparse=True))
 for s,k0 in zip(shape,freq):k0[s//2]=0
 ks=np.meshgrid(*freq,indexing='ij',sparse=True);l=sum(x*x for x in ks)
 il=np.divide(1.,l,out=np.zeros_like(l),where=l>0)
 def Q(a):
  h=sum(x*y for x,y in zip(ks,a))*il
  return np.stack([x*h for x in ks])
 ah=np.zeros((3,*l.shape),complex);loc=tuple((k[:,j]//d)%shape[j] for j,d in enumerate(D))
 ah[(slice(None),*loc)]=coeff
 u=inv(ah);A=[inv(1j*x*ah) for x in ks];del ah
 G=sum(a*v for a,v in zip(A,u));g=norm(G);safe=np.where(g>0,g,1.);e=G/safe
 U=dot(u,u).mean();a2=sum(dot(a,a) for a in A);Z=a2.mean();z=1+Z/Z0
 F=B/4*((M/Z0)**.4*z+z**1.25*(U0/U)**.25)
 speed=dot(u,u)>U0*z**.75
 small=(a2<=Z0);del a2
 gh=fr(G);b2=np.zeros_like(g);tan2=np.zeros_like(g);dr=[];grad=[]
 for x in ks:
  dg=inv(1j*x*gh);gr=dot(e,dg);tr=dg-e*gr
  bb=dg/(B+g)+(np.log1p(g/B)/safe-1/(B+g))*tr
  b2+=dot(bb,bb);tan2+=dot(tr,tr);dr.append(gr);grad.append(tr)
 high=b2>Z0/U0;fast=(~high)&speed;active=g>F
 log=np.log1p(np.maximum(g-F,0)/(B+F));rho=np.array(dr)*active/(B+g);eu=dot(e,u);ru=dot(rho,u)
 Vrad=eu*rho;Wrad=ru*e;Va=np.zeros_like(u);Wa=np.zeros_like(u)
 for j,tr in enumerate(grad):
  bt=log/safe*tr;Wa+=bt*u[j];Va[j]=dot(bt,u)
 del grad,tr,bt,rho,dr,A,b2
 # Discrete Parseval: rFFT z non-boundary frequencies have multiplicity 2.
 mult=np.ones(shape[-1]//2+1);mult[1:-1]=2
 def energy(a):return np.sum(np.abs(a)**2,axis=0)*mult
 limits=[24,48,72,96,120,150,180,210,240,300]
 masks=[phys2>L*L for L in limits]
 sumabs=lambda a:float(np.sum(a))
 def tails(v):
  return [sumabs(v[m]) for m in masks]
 out={'lane':lane,'n':n,'shape':shape,'U':U,'Z':Z,'F':F,'gmax':g.max(),
      'active':int(active.sum()),'high_active':int((active&high).sum()),'fast_active':int((active&fast).sum()),'caps':{}}
 for name,cap,mask in [('low',B*z**.2,high),('cap',B*z**.5,fast)]:
  Y=G*np.minimum(1,cap/safe);yh=fr(Y)
  ey=energy(yh);alt=energy(gh-yh)
  d={'threshold':cap,'capped_nodes':int((g>cap).sum()),'cap_energy':sumabs(ey),'excess_energy':sumabs(alt),'components':{}}
  for term,V,W in [('rad',Vrad,Wrad),('ang',Va,Wa)]:
   v=fr(V*mask);w=fr(W*mask)
   dh=v-Q(v)-Q(w)
   ed=energy(dh);evw=energy(v)+energy(w)
   pairing=np.real(np.sum(yh*np.conj(dh),axis=0))*mult
   direct=float(np.mean(dot(inv(yh-Q(yh)),V*mask)-dot(inv(Q(yh)),W*mask)))
   full=sumabs(pairing);assert abs(full-direct)<1e-10
   rows=[]
   for L,yt,at,dt,vt,act in zip(limits,tails(ey),tails(alt),tails(ed),tails(evw),tails(pairing)):
    old=sqrt(yt*sumabs(evw));prod=sqrt(yt*dt);local=sqrt(yt*vt)
    assert abs(act)<=prod+1e-13
    # alt tail is equal only when cutoff contains the full support of G.
    rows.append({'L':L,'Y_tail2':yt,'excess_tail2':at,'D_tail2':dt,'VW_tail2':vt,'old':old,'product':prod,'local_product':local,'signed_tail':act})
   d['components'][term]={'full':full,'direct':direct,'test_energy':sumabs(ed),'unprojected_test_energy':sumabs(evw),'rows':rows}
   del v,w,dh,ed,evw,pairing
  out['caps'][name]=d
  del Y,yh,ey,alt
 return out
if __name__=='__main__':
 results=[]
 for lane in ('primary','spatial'):
  for n in map(int,sys.argv[1:] or [480]):
   r=measure(lane,n);results.append(r)
   print(lane,n,'active',r['high_active'],r['fast_active'],flush=True)
   for cap,d in r['caps'].items():
    for comp,e in d['components'].items():
     print(cap,comp,'full',e['full'],'Yexcess2',d['excess_energy'],[(x['L'],x['old'],x['product'],x['signed_tail']) for x in e['rows'] if x['L'] in [48,96,150,210]],flush=True)
   Path('pilot.json').write_text(json.dumps(results,indent=2))
