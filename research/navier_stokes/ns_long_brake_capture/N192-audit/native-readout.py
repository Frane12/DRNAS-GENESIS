"""Independent FP64 spectral and full signed tangent on last accepted rank3 NPZ only."""
import sys,json,hashlib,zipfile,io,subprocess
import numpy as np
from scipy import fft
def avg(x):return float(np.mean(x))
def cross(a,b,i):
 j=(i+1)%3;l=(i+2)%3
 return a[j]*b[l]-a[l]*b[j]
def keys(n):
 k=np.fft.fftfreq(n,1/n).round();z=np.fft.rfftfreq(n,1/n).round()
 return [k[:,None,None],k[None,:,None],z[None,None,:]]
def embed(u,n,K,m):
 q=np.zeros((m,m,m//2+1),complex)
 for x,X in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
  for y,Y in [(slice(0,K+1),slice(0,K+1)),(slice(n-K,n),slice(m-K,m))]:
   q[X,Y,:K+1]=u[x,y,:K+1]
 return q
def audit(h,n,K,nu):
 m=4*K+2;ks=keys(m);k2=sum(x*x for x in ks);mul=np.where((ks[2]==0)|(ks[2]==m/2),1.,2.)
 def inv(x):return fft.irfftn(x,s=(m,m,m),norm='forward',workers=2)
 def fw(x):return fft.rfftn(x,norm='forward',workers=2)
 def inner(a,b):return float(np.sum((a.conj()*b).real*mul))
 def curlh(h,i):return 1j*cross(ks,h,i)
 uh=[embed(x,n,K,m) for x in h];wh=[curlh(uh,i) for i in range(3)]
 u=[inv(x) for x in uh];om=[inv(x) for x in wh]
 E=.5*sum(inner(x,x) for x in uh);Z=sum(inner(x,k2*x) for x in uh);A=sum(inner(k2*x,k2*x) for x in uh);D=nu*A
 tail=np.logical_or.reduce(np.broadcast_arrays(*(abs(x)>=np.ceil(.8*K) for x in ks)))
 outside=np.logical_or.reduce(np.broadcast_arrays(*(abs(x)>K for x in ks)))
 tail_D=sum(inner(k2*x,k2*x*tail) for x in uh)/A
 div=inner(sum(ks[i]*uh[i] for i in range(3)),sum(ks[i]*uh[i] for i in range(3)))/Z
 leak=sum(inner(x*outside,x*outside) for x in uh)/(2*E)
 lh=[fw(cross(u,om,i)) for i in range(3)]
 kl=sum(ks[i]*lh[i] for i in range(3));kl=np.divide(kl,k2,out=kl,where=k2>0);kl[0,0,0]=0
 p=-1j*kl-fw(.5*sum(x*x for x in u))
 b=[lh[i]-ks[i]*kl for i in range(3)]
 for v in b:v[0,0,0]=0
 P=sum(inner(k2*uh[i],b[i]) for i in range(3));H=P-D;B=sum(inner(v,v) for v in b)
 B_out=sum(inner(v*outside,v*outside) for v in b)/B
 w=[b[i]-nu*k2*uh[i] for i in range(3)]
 del b,lh,kl
 Pstrain=Ppressure=Pvisc=0.
 for i in range(3):
  S_om=sum(om[j]*inv(1j*ks[j]*uh[i]) for j in range(3))
  Pstrain+=avg(S_om*S_om)
  Pvisc+=2*nu*avg(inv(-k2*wh[i])*S_om)
  for j in range(3):
   Ppressure-=avg(om[i]*om[j]*inv(-ks[i]*ks[j]*p))
   Pvisc+=nu*avg(om[i]*om[j]*inv(-k2*1j*ks[j]*uh[i]))
 Dp=2*nu*sum(inner(k2*uh[i],k2*w[i]) for i in range(3))
 wr=[inv(x) for x in w];cw=[inv(curlh(w,i)) for i in range(3)]
 Hp_direct=sum(inner(x,k2*x) for x in w)-nu*sum(inner(k2*uh[i],k2*w[i]) for i in range(3))
 for i in range(3):
  Hp_direct+=avg(inv(k2*uh[i])*(cross(wr,om,i)+cross(u,cw,i)))
 Hp=Pstrain+Ppressure+Pvisc-Dp
 Q=2*E*H/(nu*Z*Z);Qp=2*E*Hp/(nu*Z*Z)-nu*Z/E*Q*(2*Q+1)
 Kex=H-nu*Z*Z/(2*E)
 return dict(E=E,Z=Z,A=A,B=B,P=P,D=D,H=H,Hprime=Hp,Hprime_direct=Hp_direct,Pprime_strain=Pstrain,Pprime_pressure=Ppressure,Pprime_visc=Pvisc,Dprime=Dp,Q=Q,Qprime=Qp,K_excess=Kex,tail_D=tail_D,B_out=B_out,div=div,mask_leak=leak)

from pathlib import Path
p=Path(sys.argv[1])
for id,lane in [(17758674033,'low-half'),(17758943244,'visc-primary')]:
 with zipfile.ZipFile(p/(str(id)+'.zip')) as z:
  report=json.loads(z.read(lane+'/report.json'));segment=report['segments'][-1];tag='segment_%02d'%(len(report['segments'])-1)
  field=z.read(lane+'/'+tag+'_accepted.npz');assert hashlib.sha256(field).hexdigest()==segment['checkpoint_sha256']
  with np.load(io.BytesIO(field),allow_pickle=False) as ck:
   h=ck['u']; n=int(ck['n']);K=int(ck['cut']);nu=float(ck['nu']);t=float(ck['t']);J=float(ck['J']);eloss=float(ck['E_loss']);E0=float(ck['E0'])
  del field
  r=audit(h,n,K,nu);del h
  r.update(t=t,n=n,K=K,nu=nu,J=J,E_loss=eloss,E0=E0)
  expected={k:float(v) for k,v in segment['accepted_last'].items() if k not in ('gate_pass','gate_reason')}
  expected['K_excess']=expected['H']-nu*expected['Z']**2/(2*expected['E'])
  errs={k:abs(r[k]-expected[k])/max(1.,abs(expected[k])) for k in ('E','Z','A','B','P','D','H','Hprime','Hprime_direct','Pprime_strain','Pprime_pressure','Pprime_visc','Dprime','Q','Qprime','K_excess','tail_D','B_out','J','E_loss')}
  assert max(errs.values())<2e-8,errs
  assert r['mask_leak']<1e-25 and r['div']<1e-24 and r['tail_D']<1e-4 and r['B_out']<1e-4
  print(json.dumps(dict(id=id,lane=lane,checkpoint_sha=segment['checkpoint_sha256'],readout=r,scaled_abs_errors=errs)),flush=True)
