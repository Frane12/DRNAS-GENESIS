"""Quadratic-brake full-state H jets, no time integration.
Z=||omega||²; all native/MAC inputs reused.
Exact orthogonal test support 2K for y=u_tt (not truncation of physical dynamics).
"""
import sys,json,hashlib,io,zipfile,subprocess
import numpy as np
from scipy import fft
def fetch(url,sha):
 raw=subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','240',url])
 assert hashlib.sha256(raw).hexdigest()==sha
 return raw
def avg(x):return float(np.mean(x))
def keys(n,mobile):
 a=fft.fftfreq(n,1/n).round();b=fft.rfftfreq(n,1/n).round()
 return [b[None,None,:],a[None,:,None],a[:,None,None]] if mobile else [a[:,None,None],a[None,:,None],b[None,None,:]]
def cross(a,b,i):
 j=(i+1)%3;l=(i+2)%3
 return a[j]*b[l]-a[l]*b[j]
def prepare_mobile(raw):
 n=raw.shape[-1];K=n//3-1;h=2*np.pi/n;ks=keys(n,True);k2=sum(x*x for x in ks)
 mul=np.where((ks[0]==0)|(ks[0]==n/2),1.,2.)/n**6
 hh=[fft.rfftn(raw[i].astype(float),workers=2) for i in range(3)]
 e=.5*sum(abs(x)**2 for x in hh)*mul; lam=sum(4*np.sin(x*h/2)**2/h**2 for x in ks)
 mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(x)<=K for x in ks)))
 lost=[float(np.sum(e[~mask]*lam[~mask]**j)/np.sum(e*lam**j)) for j in (0,1,2)]
 for i in range(3):hh[i]*=mask;hh[i]*=np.exp(-.5j*h*ks[i])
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
def jets(h,K,nu,mobile,full_y=False):
 n=h[0].shape[0]
 m=fft.next_fast_len((6 if full_y else 5)*K+2)
 while m%2:m=fft.next_fast_len(m+1)
 assert m>5*K
 ks=keys(m,mobile);k2=sum(x*x for x in ks);last=ks[0] if mobile else ks[2]
 mult=np.where((last==0)|(last==m/2),1.,2.)/m**6
 def inv(x):return fft.irfftn(x,s=(m,m,m),workers=2)
 def fw(x):return fft.rfftn(x,workers=2)
 def sip(a,b):return float(np.sum((a.conj()*b).real*mult))
 def curlh(h,i):return 1j*cross(ks,h,i)
 def proj(v):
  lk=sum(ks[i]*v[i] for i in range(3))
  lk=np.divide(lk,k2,out=lk,where=k2>0);lk[0,0,0]=0
  for i in range(3):v[i]-=ks[i]*lk
 def support(K0):
  return np.logical_and.reduce(np.broadcast_arrays(*(abs(x)<=K0 for x in ks)))
 uh=[embed(x,n,K,m) for x in h]
 E=.5*sum(sip(x,x) for x in uh);Z=sum(sip(x,k2*x) for x in uh);D=nu*sum(sip(k2*x,k2*x) for x in uh)
 u=[inv(x) for x in uh];om=[inv(curlh(uh,i)) for i in range(3)];c=[inv(k2*x) for x in uh]
 wh=[fw(cross(u,om,i)) for i in range(3)];proj(wh)
 mm=support(2*K);leak=0.
 for i in range(3):
  wh[i]-=nu*k2*uh[i]
  leak+=sip(wh[i]*~mm,wh[i]*~mm);wh[i]*=mm
 assert leak<1e-18*max(1.,sum(sip(x,x) for x in wh))
 W=.5*sum(sip(x,x) for x in wh);H=sum(sip(k2*uh[i],wh[i]) for i in range(3))
 dw=sum(sip(x,k2*x) for x in wh);Dprime=2*nu*sum(sip(k2*uh[i],k2*wh[i]) for i in range(3))
 w=[inv(x) for x in wh];cw=[inv(curlh(wh,i)) for i in range(3)]
 # Full quadratic advection of w (cubic in u), before Leray.
 yh=[fw(cross(u,cw,i)+cross(w,om,i)) for i in range(3)]
 proj(yh)
 ymm=support(3*K) if full_y else mm
 for i in range(3):
  yh[i]-=nu*k2*wh[i]
  # Retain exactly all test-coupled modes; with m>5K aliases cannot enter |k_i|<=2K.
  yh[i]*=ymm
 Hp=dw+sum(sip(k2*uh[i],yh[i]) for i in range(3))
 Wp=sum(sip(wh[i],yh[i]) for i in range(3))
 Hp_kin=sum(sip(k2*uh[i],yh[i]) for i in range(3))
 extra=2*sum(avg(c[i]*cross(w,cw,i)) for i in range(3))
 # Independent direct z_t check only on small padded grids, to avoid memory/runtimes.
 direct=None
 if m<=192:
  yr=[inv(x) for x in yh];cy=[inv(curlh(yh,i)) for i in range(3)]
  # Test against c only; pressure gradient orthogonal.
  direct=3*sum(sip(k2*wh[i],yh[i]) for i in range(3))
  for i in range(3):
   zh=fw(cross(u,cy,i)+cross(yr,om,i)+2*cross(w,cw,i))-nu*k2*yh[i]
   direct+=sip(k2*uh[i],zh)
   del zh
  del yr,cy
 del w,cw
 ux=[fw(cross(c,u,i)) for i in range(3)]
 Hpp=extra
 for i in range(3):
  a=3*k2*wh[i]+curlh(ux,i)+fw(cross(om,c,i))-nu*k2*k2*uh[i]
  Hpp+=sip(yh[i],a)
  del a
 if direct is not None:assert abs(Hpp-direct)<1e-9*max(1.,abs(Hpp),abs(direct)),(Hpp,direct)
 b=nu*Z/E; A=2*E/(nu*Z*Z)
 Q=A*H;Qp=A*Hp-b*Q*(2*Q+1)
 Qpp=A*Hpp-2*b*(1+3*Q)*Qp-b*b*Q*(1+2*Q)*(2+3*Q)
 phi=max(H,0)/(2*Z*Z);jp=max(H,0)**2/Z**3;phip=Hp/(2*Z*Z)-2*jp if H>0 else 0
 return dict(n=n,K=K,pad=m,y_full_support=full_y,E=E,Z=Z,D=D,Dprime=Dprime,H=H,Hprime=Hp,Hsecond=Hpp,Hsecond_direct=direct,Hsecond_defect=None if direct is None else Hpp-direct,
             W=W,Wprime=Wp,Q=Q,Qprime=Qp,Qsecond=Qpp,Phi=phi,Phiprime=phip,Jprime=jp,
             b=b,A=A,quadratic_w_leakage=leak,Psi=W+nu*H+1.5*nu*D,Psi_prime=Wp+nu*Hp+1.5*nu*Dprime)

def native_history(z,meta):
 import pandas as pd
 csv=z.read('history.csv')
 if 'csv_sha' in meta:assert hashlib.sha256(csv).hexdigest()==meta['csv_sha']
 d=pd.read_csv(io.BytesIO(csv),usecols=['k','t','energy_mean','enstrophy_mean','D','P_mac','Y','resolution_flag'])
 t=d.t.to_numpy(float);E=d.energy_mean.to_numpy(float);Z=2*d.enstrophy_mean.to_numpy(float);H=d.P_mac.to_numpy(float)-d.D.to_numpy(float);flag=d.resolution_flag.to_numpy()
 assert np.all(np.diff(t)>0) and np.all(Z>0)
 nu=meta['nu'];Q=2*E*H/(nu*Z**2);Phi=np.maximum(H,0)/(2*Z**2)
 h1=t[1:-1]-t[:-2];h2=t[2:]-t[1:-1]
 def fd(x):
  d1=(x[1:-1]-x[:-2])/h1;d2=(x[2:]-x[1:-1])/h2
  return (h2*d1+h1*d2)/(h1+h2),2*(d2-d1)/(h1+h2)
 qp,qpp=fd(Q);hp,hpp=fd(H)
 tol=max(1e-30,1e-8*float(np.max(np.abs(H))))
 signs=np.where(H>tol,1,np.where(H<-tol,-1,0))
 runs=[];a=0
 for i in range(1,len(signs)+1):
  if i==len(signs) or signs[i]!=signs[a]:
   if signs[a]!=0:
    runs.append(dict(sign=int(signs[a]),i=int(a),j=int(i-1),t0=float(t[a]),t1=float(t[i-1]),samples=int(i-a),all_flag0=bool(np.all(flag[a:i]==0)),flag0_samples=int(np.sum(flag[a:i]==0))))
   a=i
 sustained=[r for r in runs if r['samples']>=3]
 refill=[]
 for i in range(2,len(sustained)):
  a,b,c=sustained[i-2:i+1]
  if [a['sign'],b['sign'],c['sign']]==[1,-1,1]:
   refill.append(dict(first=a,negative=b,refeed=c,all_three_runs_flag0=a['all_flag0'] and b['all_flag0'] and c['all_flag0']))
 def point(i):
  r=dict(i=int(i),k=int(d.k.iloc[i]),t=float(t[i]),Q=float(Q[i]),Phi=float(Phi[i]),E=float(E[i]),Z=float(Z[i]),H=float(H[i]),flag=int(flag[i]))
  if 0<i<len(t)-1:r.update(Qprime_fd=float(qp[i-1]),Qsecond_fd=float(qpp[i-1]),Hprime_fd=float(hp[i-1]),Hsecond_fd=float(hpp[i-1]))
  return r
 positive=H[1:-1]>tol; cand=positive&(qp>0)&(qpp>=0);valid=(flag[:-2]==0)&(flag[1:-1]==0)&(flag[2:]==0)
 ids=np.flatnonzero(cand)+1; vids=np.flatnonzero(cand&valid)+1
 def extrema(ids):
  if not len(ids):return None
  i=int(ids[np.argmax(qp[ids-1])]);return point(i)
 # Report complete native history trends, not model-based H jets.
 return dict(type='native_history',source=meta['source'],n=meta['n'],nu=nu,source_sha256=meta['source_sha256'],csv_sha=hashlib.sha256(csv).hexdigest(),
   rows=len(t),flag0_rows=int(np.sum(flag==0)),t0=float(t[0]),t1=float(t[-1]),H_tol=tol,Q_initial=point(0),Q_max=point(int(np.argmax(Q))),Q_min=point(int(np.argmin(Q))),Q_final=point(len(t)-1),Phi_max=point(int(np.argmax(Phi))),
   H_sign_runs=runs,H_sustained_refills=refill,Hpositive_Qrising_fd_count=int(np.sum(positive&(qp>0))),candidate_positive_curvature_fd_count=len(ids),candidate_flag0_triplet_count=len(vids),strongest_fd_candidate=extrema(ids),strongest_flag0_fd_candidate=extrema(vids),native_H_Y_defect=float(np.max(abs(H-d.Y.to_numpy(float)))))

def main():
 kind=sys.argv[1]
 meta=json.loads(sys.argv[2])
 if kind=='native':
  raw=fetch(meta['url'],meta['zip_sha'])
  with zipfile.ZipFile(io.BytesIO(raw)) as z:field=z.read('lane/latest-anchor.npz')
  del raw
  assert hashlib.sha256(field).hexdigest()==meta['source_sha256']
  with np.load(io.BytesIO(field),allow_pickle=False) as ck:h=ck['h'];n=int(ck['n']);t=float(ck['t']);nu=float(ck['nu'])
  del field
  r=jets(h,63,nu,False);r.update(t=t,source=meta['source'],source_sha256=meta['source_sha256'],source_kind='verified N192 native checkpoint')
 elif kind=='mobile':
  raw=fetch(meta['url'],meta['source_sha256'])
  with zipfile.ZipFile(io.BytesIO(raw)) as z:
   print(json.dumps(native_history(z,meta)),flush=True)
   for row in meta['fields']:
    a=np.frombuffer(z.read(row['field']),dtype='<f4').reshape(4,meta['n'],meta['n'],meta['n'])
    hh,K,mdata=prepare_mobile(a);del a
    r=jets(hh,K,meta['nu'],True,full_y=meta['n']<=96);del hh
    r.update(t=row['t'],field=row['field'],source=meta['source'],source_sha256=meta['source_sha256'],source_kind='phase-aligned Leray-projected continuum interpolant of MAC FP32 faces',native_flag=row['flag'],MAC_logged_H=row['logged_H'],MAC_logged_Z=row['Z'],**mdata)
    print(json.dumps(r),flush=True)
  return
 elif kind=='history':
  raw=fetch(meta['csv_url'],meta['csv_sha']);class_ = type('CSVReader',(),{'read':lambda self,name:raw})
  print(json.dumps(native_history(class_(),meta)),flush=True);return
 elif kind=='static':
  env={'__name__':'witness'};exec(compile(meta['script'],meta['source'],'exec'),env)
  h=env['initial'](meta['n'])*meta['n']**3 # exact rational Fourier coefficients use norm=forward in source
  r=jets(h,(meta['n']-1)//3,env['NU'],False,True)
  r.update(t=0.,source=meta['source'],source_kind='existing exact rational Fourier initialization (FP64 readout)')
 else:raise ValueError(kind)
 print(json.dumps(r),flush=True)
if __name__=='__main__':main()
