"""Reproduce the native MAC grouped donor phase/amplitude diagnostic from public N160 bytes.
No execution of attached source code; MAC definitions reproduced explicitly from the inspected record.
"""
import urllib.request,zipfile,io,hashlib,numpy as np,sys,json
from scipy import fft
URL='https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798010715193-160x3-1798011006219.zip'
if len(sys.argv)>1:
 d=open(sys.argv[1],'rb').read()
else:d=urllib.request.urlopen(URL,timeout=120).read()
sha=hashlib.sha256(d).hexdigest()
assert sha=='9d191c1ed6100b7e6e0b3cf72d3cf623875b337f61883dfe9a9ca06abaaa4c4a'
z=zipfile.ZipFile(io.BytesIO(d));del d
N=160;h=2*np.pi/N;nu=.004;w=np.rint(fft.fftfreq(N)*N)
q=[np.arange(81)[None,None,:],w[None,:,None],w[:,None,None]]
rho=np.sqrt(sum(x*x for x in q));s=[2*np.sin(x*h/2)/h for x in q];lam=sum(x*x for x in s);W=np.where((q[0]==0)|(q[0]==80),1,2);phase=[np.exp(-.5j*h*x) for x in q]
def FT(u):return fft.rfftn(u,axes=(-3,-2,-1),norm='forward',workers=4)
def inv(a):return fft.irfftn(a,axes=(-3,-2,-1),norm='forward',workers=4)
def project(a):
 b=[a[i]*phase[i] for i in range(3)];d=sum(x*y for x,y in zip(s,b))/np.where(lam==0,1,lam)
 return np.array([(b[i]-d*s[i])*phase[i].conj() for i in range(3)]),1j*(-d)
def shift(u,i):return u+np.roll(u,-1,2-i)
mask=rho<16;weight=2*W*lam
bands=[('all',np.ones_like(mask)),('L',mask),('H',~mask)]
def raw(a,b=None):
 out=np.zeros_like(a)
 for i in range(3):
  for j in range(i,3):
   if b is None:f=shift(a[i],j)*shift(a[j],i)*(-.25/h)
   else:f=(shift(a[i],j)*shift(b[j],i)+shift(b[i],j)*shift(a[j],i))*(-.25/h)
   out[i]+=f-np.roll(f,1,2-j)
   if i!=j:out[j]+=f-np.roll(f,1,2-i)
 return FT(out)
def sv(a):return np.sqrt(np.sum(np.abs(a)**2,axis=0))
rows=[];direction_rows=[]
steps=list(map(int,sys.argv[2:])) if len(sys.argv)>2 else [375,573,574,1980]
for step in steps:
 u0=np.frombuffer(z.read('state.f32' if step==1980 else f'lab/field_{step}.f32'),dtype='<f4').reshape(4,N,N,N)[:3].astype(float); uh,_=project(FT(u0));del u0
 u=inv(uh);uL=inv(uh*mask);uH=u-uL;n,p=project(raw(u));vh=n-nu*lam*uh;v=inv(vh);vL=inv(vh*mask);vH=v-vL
 nL,_=project(raw(uL));nH,_=project(raw(uH));dn,_=project(raw(u,v));dnL,_=project(raw(uL,vL));dnH,_=project(raw(uH,vH));Au=sv(uh)
 for label,nn,dd in [('total',n,dn),('LL',nL,dnL),('HH',nH,dnH),('mixed',n-nL-nH,dn-dnL-dnH)]:
  c=np.sum(uh.conj()*nn,axis=0);cp=np.sum(vh.conj()*nn+uh.conj()*dd,axis=0);amp=Au*sv(nn);mabs=np.abs(c)
  unit=np.divide(c,mabs,out=np.zeros_like(c),where=mabs>0); ar=(unit.conj()*cp).real*unit.real; zr=np.where(mabs==0,cp.real,0);pr=cp.real-ar-zr
  for band,b in bands:
   sm=lambda a:float(np.sum(weight[b]*a[b]));P,C,A=sm(c.real),sm(mabs),sm(amp)
   rows.append(dict(step=step,donor=label,band=band,P=P,C=C,A=A,pol=C/A if A else None,coh=P/C if C else None,Pprime=sm(cp.real),amprate=sm(ar),phaserate=sm(pr),zero_rate=sm(zr)))
 if step==573:
  # RAW polynomial extension used by the supplied study, for source attribution.
  # At solenoidal u the modal contraction equals its projected version, but the
  # directional derivatives differ for off-manifold convection and pressure directions.
  rawfull=raw(u);rawL=raw(uL);rawH=raw(uH)
  raw_groups={'total':rawfull,'LL':rawL,'HH':rawH,'mixed':rawfull-rawL-rawH}
  for label,H in [('convection',rawfull),('pressure',n-rawfull),('viscosity',-nu*lam*uh)]:
   hh=inv(H);hL=inv(H*mask);hH=hh-hL
   dd=raw(u,hh);ddL=raw(uL,hL);ddH=raw(uH,hH)
   for name,C,D in [('total',rawfull,dd),('LL',rawL,ddL),('HH',rawH,ddH),('mixed',raw_groups['mixed'],dd-ddL-ddH)]:
    c=np.sum(uh.conj()*C,axis=0);cp=np.sum(H.conj()*C+uh.conj()*D,axis=0);a=np.abs(c)
    unit=np.divide(c,a,out=np.zeros_like(c),where=a>0);ar=(unit.conj()*cp).real*unit.real;zr=np.where(a==0,cp.real,0);pr=cp.real-ar-zr
    for band,b in bands:
     sm=lambda x:float(np.sum(weight[b]*x[b]))
     direction_rows.append(dict(step=step,extension='raw_C',direction=label,donor=name,band=band,Pprime=sm(cp.real),amprate=sm(ar),phaserate=sm(pr),zero_rate=sm(zr)))
  del rawfull,rawL,rawH
 del uh,u,v,uL,vL,uH,vH,n,nL,nH,dn,dnL,dnH,vh
print(json.dumps(dict(raw_sha256=sha,nu=nu,N=N,cut=16,scope='native periodic MAC',rows=rows,raw_direction_rows=direction_rows),indent=2))
