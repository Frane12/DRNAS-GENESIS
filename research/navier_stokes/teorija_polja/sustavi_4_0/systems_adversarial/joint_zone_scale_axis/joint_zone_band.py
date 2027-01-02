"""One history, material labels, full spectral shell cross matrices, signed global transfers.
Replicate k5_history.py accepted steps, event bisection and sample times exactly; no pressure cohort rerun.
"""
import numpy as np,json,sys,time,os
from scipy import fft
from scipy.ndimage import map_coordinates
N=int(sys.argv[1]);dt=float(sys.argv[2]);out=sys.argv[3]
nu=.0001;K=(N-1)//3;shape=(N,N,N);n2=N**3
f=np.rint(fft.fftfreq(N)*N);j=np.arange(N//2+1);k=np.array(np.broadcast_arrays(f[:,None,None],f[None,:,None],j[None,None,:]))
k2=np.sum(k*k,axis=0);mask=np.all(abs(k)<=K,axis=0);inv=np.zeros_like(k2);inv[k2>0]=1/k2[k2>0]
def hat(x):return fft.rfftn(x,axes=(-3,-2,-1),workers=2)*mask
def real(x):return fft.irfftn(x,s=shape,axes=(-3,-2,-1),workers=2)
def project(x):return (x-k*np.sum(k*x,axis=0)*inv)*mask
def grad(x):return np.stack([real(1j*k[a]*x) for a in range(3)],axis=-4)
def curl(x):return 1j*np.cross(k,x,axisa=0,axisb=0,axisc=0)
def rhs(u):
 v=real(u);w=real(curl(u));return project(hat(np.cross(v,w,axisa=0,axisb=0,axisc=0)))-nu*k2*u,v
def ip(v,p):
 v=np.asarray(v);sh=v.shape[:-3];v=v.reshape((-1,*shape));coords=p*N/(2*np.pi)
 return np.stack([map_coordinates(z,coords,order=3,mode='grid-wrap',prefilter=True) for z in v]).reshape((*sh,p.shape[-1]))
def step(u,p,h):
 k1,v1=rhs(u);l1=ip(v1,p)
 k2,v2=rhs(u+h*k1/2);l2=ip(v2,p+h*l1/2)
 k3,v3=rhs(u+h*k2/2);l3=ip(v3,p+h*l2/2)
 k4,v4=rhs(u+h*k3);l4=ip(v4,p+h*l3)
 return u+h*(k1+2*k2+2*k3+k4)/6,p+h*(l1+2*l2+2*l3+l4)/6
def ustep(u,h):
 a=rhs(u)[0];b=rhs(u+h*a/2)[0];c=rhs(u+h*b/2)[0];d=rhs(u+h*c)[0]
 return u+h*(a+2*b+2*c+d)/6
def Z(u):return .5*np.mean(np.sum(real(curl(u))**2,axis=0))
raw=np.load('nemesis_refine/opt09.npz');u=np.zeros((3,*k2.shape),complex)
for mode,value in zip(raw['modes'].T,raw['a'].T):
 if np.any(value):u[:,mode[0]%N,mode[1]%N,mode[2]]=value*n2
u=project(u);lab=np.load('nemesis_refine/labels.npz');p=lab['x'].T.copy();weights=np.stack([lab['weights']*(lab['labels']==i) for i in range(3)])
kn=np.sqrt(k2);rad=[(0,5),(5,8),(8,15),(15,1e9)]; masks=np.array([(kn>=lo)&(kn<hi)&mask for lo,hi in rad])
sector=(abs(k[0])>=8).astype(int)+2*(abs(k[1])>=8).astype(int)+4*(abs(k[2])>=8).astype(int)
secmask=[(sector==i)&mask for i in range(8)]
def sym(m):return (m+m.swapaxes(-1,-2))/2
def M(a,b):return sym(np.einsum('rn,bin,cjn->rbcij',weights,a,b,optimize=True))
def mat(a,b):return sym(a.reshape(3,-1)@b.reshape(3,-1).T/n2)
def pmat(a,b):return sym(np.einsum('rn,in,jn->rij',weights,a,b,optimize=True))
def direct_global(v,w,vband,wband,advV,advW,st,pForce):
 # pairwise conservative transfer tensors, ordered target b receiving from donor c.
 G=np.stack([mat(a,a)/2 for a in wband]); A=np.stack([mat(a,a)/2 for a in vband])
 TG=np.array([[mat(b,-c) for c in advW] for b in wband])
 TK=np.array([[mat(b,-c) for c in advV] for b in vband])
 SG=np.stack([mat(b,st) for b in wband]); PK=np.stack([mat(b,pForce) for b in vband])
 return G,A,TG,TK,SG,PK
def diag(u,p,t,event):
 ud,v=rhs(u);wh=curl(u);wt=curl(ud);w=real(wh);A=grad(u);S=(A+A.swapaxes(0,1))/2;st=np.einsum('ijxyz,jxyz->ixyz',S,w)
 q=hat(np.einsum('ijxyz,jixyz->xyz',A,A));pForce=real(-1j*k*q*inv)
 vl=ip(v,p);wl=ip(w,p);al=ip(real(wt),p)+np.einsum('ijn,jn->in',ip(grad(wh),p),vl);afull=ip(st+nu*real(-k2*wh),p)
 ubh=[u*m for m in masks];wbh=[wh*m for m in masks];vb=[real(a) for a in ubh];wb=[real(a) for a in wbh]
 advU=[];advW=[];wlab=[];ulab=[];aW=[];aU=[];cw=[];cu=[]
 # Pairwise physical advective transfer (full product). Volume gradients partner matched with interpolation at labels.
 for b in range(4):
  gu=grad(ubh[b]);gw=grad(wbh[b]);advU.append(np.sum(gu*v,axis=1));advW.append(np.sum(gw*v,axis=1))
  wlab.append(ip(wb[b],p));ulab.append(ip(vb[b],p))
  cw.append(np.einsum('ijn,jn->in',ip(gw,p),vl));cu.append(np.einsum('ijn,jn->in',ip(gu,p),vl))
  aW.append(ip(real(wt*masks[b]),p)+cw[-1]);aU.append(ip(real(ud*masks[b]),p)+cu[-1])
 wlab=np.stack(wlab);ulab=np.stack(ulab);aW=np.stack(aW);aU=np.stack(aU)
 Gbc=M(wlab,wlab)/2;Kbc=M(ulab,ulab)/2
 Bbc=(M(aW,wlab)+M(wlab,aW))/2;Kpbc=(M(aU,ulab)+M(ulab,aU))/2
 # actual band material rate split: stretch/filter, material commutator, viscosity
 ath=hat(sum(advW));sh=hat(st)
 stl=np.stack([ip(real(sh*m),p) for m in masks]);cl=np.stack([cw[b]-ip(real(ath*masks[b]),p) for b in range(4)]);dl=np.stack([ip(real(-nu*k2*h),p) for h in wbh]);rl=aW-stl-cl-dl
 split=lambda a:(M(a,wlab)+M(wlab,a))/2
 BGs,BGc,BGv,BGr=map(split,[stl,cl,dl,rl])
 Gg,Kg,TG,TK,SG,PK=direct_global(v,w,vb,wb,advU,advW,st,pForce)
 DG=np.stack([mat(b,real(-nu*k2*h)) for b,h in zip(wb,wbh)]);DK=np.stack([mat(b,real(-nu*k2*h)) for b,h in zip(vb,ubh)])
 Gpg=np.stack([mat(b,real(wt*m)) for b,m in zip(wb,masks)]);Kpg=np.stack([mat(b,real(ud*m)) for b,m in zip(vb,masks)])
 # Exact spectral directional sector ledger, independent partition (never add to radial).
 avw=hat(sum(advW));avu=hat(sum(advU));sec=[]
 for m in secmask:
  Wb=real(wh*m);Ub=real(u*m);sec.append(dict(G=(mat(Wb,Wb)/2).tolist(),K=(mat(Ub,Ub)/2).tolist(),Gp=mat(Wb,real(wt*m)).tolist(),Kp=mat(Ub,real(ud*m)).tolist(),Gtransfer=mat(Wb,real(-avw*m)).tolist(),Ktransfer=mat(Ub,real(-avu*m)).tolist(),Gstretch=mat(Wb,st).tolist(),Kpressure=mat(Ub,pForce).tolist(),Gvisc=mat(Wb,real(-nu*k2*wh*m)).tolist(),Kvisc=mat(Ub,real(-nu*k2*u*m)).tolist()))
 # Local sector Gram only at t0 and two threshold endpoints, full ordered cross terms retained.
 if event or t==0:
  sl=np.stack([ip(real(wh*m),p) for m in secmask]);slk=np.stack([ip(real(u*m),p) for m in secmask]);sec_local=dict(G=(M(sl,sl)/2).tolist(),K=(M(slk,slk)/2).tolist())
 else:sec_local=None
 row=dict(t=t,event=event,Z=Z(u),E=float(.5*np.mean(np.sum(v*v,axis=0))),Gbc=Gbc.tolist(),Kbc=Kbc.tolist(),Bbc=Bbc.tolist(),Kpbc=Kpbc.tolist(),BGs=BGs.tolist(),BGc=BGc.tolist(),BGv=BGv.tolist(),BGr=BGr.tolist(),Gglobal=Gg.tolist(),Kglobal=Kg.tolist(),TG=TG.tolist(),TK=TK.tolist(),SG=SG.tolist(),PK=PK.tolist(),DG=DG.tolist(),DK=DK.tolist(),Gpg=Gpg.tolist(),Kpg=Kpg.tolist(),sectors=sec,sector_local=sec_local,local_full_G=pmat(wl,wl).tolist(),local_full_B=pmat(wl,al).tolist(),local_full_phys_B=pmat(wl,afull).tolist(),
 G_cross_closure=float(np.max(abs(Gbc.sum(axis=(1,2))-pmat(wl,wl)/2))),B_cross_closure=float(np.max(abs(Bbc.sum(axis=(1,2))-pmat(wl,al)))),
 B_split_closure=float(np.max(abs(Bbc-BGs-BGc-BGv-BGr))),TG_antisym=float(np.max(abs(TG+TG.swapaxes(0,1)))),TK_antisym=float(np.max(abs(TK+TK.swapaxes(0,1)))), Gglobal_closure=float(np.max(abs(Gpg-TG.sum(axis=1)-SG-DG))),Kglobal_closure=float(np.max(abs(Kpg-TK.sum(axis=1)-PK-DK))),
 local_quad_residual=(Gbc.sum(axis=(0,1,2))-Gg.sum(axis=0)).tolist(),local_rate_residual=(Bbc.sum(axis=(0,1,2))-Gpg.sum(axis=0)).tolist())
 # local_full_G above is twice G (explicitly fix for storage)
 row['local_full_G']=(np.array(row['local_full_G'])/2).tolist()
 return row
data=dict(N=N,dt=dt,nu=nu,radial=rad,sector_def='bits x,y,z abs(ki)>=8, unique mode ownership',rows=[])
def save(t,event):
 row=diag(u,p,t,event);data['rows'].append(row);tmp=out+'.tmp';json.dump(data,open(tmp,'w'));os.replace(tmp,out)
 print(N,dt,round(t,6),event,'Z',row['Z'],'cross',row['G_cross_closure'],'global',row['Gglobal_closure'],'anti',row['TG_antisym'],flush=True)
t=0;z0=Z(u);target=2*z0;nextsample=.025;records=[];save(0,0)
while t<.65-1e-10 and len(records)<2:
 h=min(dt,.65-t,nextsample-t)
 if h<1e-11:nextsample+=.025;continue
 trial=step(u,p,h);event=0
 if Z(trial[0])>=target:
  lo=0;hi=h
  for _ in range(23):
   mid=(lo+hi)/2
   if Z(ustep(u,mid))>=target:hi=mid
   else:lo=mid
  h=hi;trial=step(u,p,h);event=len(records)+1
 u,p=trial;t+=h
 if event or t>=nextsample-1e-10:save(t,event)
 if t>=nextsample-1e-10:nextsample+=.025
 if event:records.append(t);target*=2
print('COMPLETE',N,dt,records,flush=True)
