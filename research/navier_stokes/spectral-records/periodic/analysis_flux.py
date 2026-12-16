"""Balances at each first-hit record, with integral accuracy and moment checks."""
import numpy as np, pathlib,csv,json
from scipy.integrate import simpson
from math import sqrt,pi
P=pathlib.Path(__file__).parent.resolve()
def tail(x):return np.cumsum(x[::-1])[::-1]
def write(name,rows):
 with (P/(name+'.csv')).open('w',newline='') as f:
  wr=csv.DictWriter(f,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)
def analyze(file):
 ar=np.load(file);t=ar['t'];e=ar['e'];p=ar['p'];nu=float(ar['nu'])
 k2=np.arange(e.shape[1]);k=np.sqrt(k2);Y=2*e@k2;Z=2*e@(k2**2)
 assert np.all(np.diff(t)>0) and np.max(np.abs(p.sum(1)))<1e-10
 ids=[0,*np.flatnonzero(ar['hit'])];assert len(ids)==4
 res=[]; profiles=[]
 for n,(s,b) in enumerate(zip(ids,ids[1:])):
  y=Y[b]-Y[s];assert abs(y-1.02*2**n)<1e-10
  z=Z[b];bound=y**1.5/sqrt(24*z)
  de=e[b]-e[s];ts=t[s:b+1]
  assert np.min(np.diff(Y[s:b+1]))>=-1e-3 or n==0
  # all possible sharp cuts, then piecewise-linear knots of K times the ramp
  active=k[(k>0)&((e[s]+e[b])>0)]
  J=tail(de); sharp=k*J
  for eps in (0.,.25,1.):
   if eps==0:
    j=np.argmax(sharp); kk=k[j];mask=(k2>=j)*1.;fac=1.
   else:
    grid=np.unique(np.r_[active,active/(1+eps)])
    # Exact shell sums for K*(r-K)/(eps*K) on K<r<(1+eps)*K.
    l=np.searchsorted(k,grid,side='right');h=np.searchsorted(k,(1+eps)*grid,side='right')
    F=np.r_[J,0.];G=np.r_[tail(k*de),0.]
    val=grid*F[h]+(G[l]-G[h]-grid*(F[l]-F[h]))/eps
    kk=grid[val.argmax()];mask=np.clip((k/kk-1)/eps,0,1)
    assert abs(kk*np.dot(mask,de)-val.max())<1e-11
    fac=sqrt(3/((1+eps)**2+(1+eps)+1))
   start=e[s]@mask;end=e[b]@mask;gain=end-start;amount=kk*gain
   assert amount>0 and amount>=bound*fac-2e-10
   flux=p[s:b+1]@mask
   dissip=2*nu*(e[s:b+1]@(k2*mask))
   Pnet=simpson(flux,x=ts);V=simpson(dissip,x=ts)
   pos=np.trapezoid(np.maximum(flux,0),x=ts);ret=np.trapezoid(np.maximum(-flux,0),x=ts)
   err=Pnet-V-gain
   S=np.sum(e[s:b+1],axis=1); deall=S[0]-S[-1]
   assert abs(err)<1e-4 and abs(deall-nu*simpson(Y[s:b+1],x=ts))<1e-6
   res.append(dict(run=file.stem,block=n+1,eps=eps,t0=ts[0],t1=ts[-1],Y0=Y[s],Y1=Y[b],Z1=z,
    K=kk,Ksq=kk*kk,begin=start,end=end,increment=gain,weighted=amount,lower=bound*fac,
    ratio=amount/(bound*fac),fraction_new=gain/end,nu=nu,Pi_int=Pnet,loss=V,positive_trap=pos,
    back_trap=ret,net_error=err,loss_total=deall,resolved_min=flux.min(),resolved_peak=flux.max()))
   for ti,fl,vs,ee in zip(ts,flux,dissip,e[s:b+1]@mask):
    profiles.append(dict(run=file.stem,block=n+1,eps=eps,K=kk,t=ti,flux=fl,dissipation=vs,tail=ee))
 return res,profiles
if __name__=='__main__':
 rr=[];pp=[]
 for file in sorted(P.glob('hold*.npz')):
  a,b=analyze(file);rr+=a;pp+=b
  print(file.stem,[(r['block'],round(r['K'],4),round(r['weighted'],6),round(r['fraction_new'],5)) for r in a])
 if rr:
  write('records',rr);write('profiles',pp)
  print('max residual',max(abs(r['net_error']) for r in rr))
