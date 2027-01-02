"""Dyadic diagnostic of native FFTW snapshots; full radial tensor exchange on same fields, original material labels.
No trajectory reset. k0=1, bands b=0 <=1, b>=1 2^(b-1)<|k|<=2^b.
"""
import os,sys,json,numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
fname=sys.argv[1];out=sys.argv[2]; workers=int(os.getenv("WORKERS","2"))
with open(fname,'rb') as f:
 N,n=np.fromfile(f,np.int32,2); t=np.fromfile(f,np.float64,1)[0]; N=int(N);n=int(n);P=N//2+1;a=np.fromfile(f,np.complex128,3*N*N*P).reshape(3,N,N,P);x=np.fromfile(f,np.float64,n*3).reshape(n,3)
nu=1e-4;K=(N-1)//3;shape=(N,)*3
f=np.rint(fft.fftfreq(N)*N);j=np.arange(P);k=np.array(np.broadcast_arrays(f[:,None,None],f[None,:,None],j[None,None,:]));q=np.sum(k*k,0);mask=np.max(abs(k),0)<=K;inv=np.divide(1.,q,out=np.zeros_like(q),where=q>0);wtg=np.full(q.shape,2.);wtg[:,:,0]=1;wtg[:,:,-1]=1 if N%2==0 else 2
hat=lambda z:fft.rfftn(z,axes=(-3,-2,-1),norm='forward',workers=workers)*mask
real=lambda z:fft.irfftn(z,s=shape,axes=(-3,-2,-1),norm='forward',workers=workers)
project=lambda z:(z-k*np.sum(k*z,axis=0)*inv)*mask
curl=lambda z:1j*np.cross(k,z,axisa=0,axisb=0,axisc=0)
def ip(z,pts):
 z=np.asarray(z);sh=z.shape[:-3];z=z.reshape((-1,*shape));return np.array([map_coordinates(c,pts.T*N/(2*np.pi),order=3,mode='grid-wrap',prefilter=True) for c in z]).T.reshape(len(pts),*sh)
def inner(a,b):return float(np.sum(wtg*np.real(np.sum(a.conj()*b,axis=0))))
def sym(z):return (z+z.swapaxes(-1,-2))/2
def M(a,b,sel):
 aa=a[:,sel];bb=b[:,sel];return sym(((aa.conj()*wtg[sel])@bb.T).real)
labels=np.load('labels.npz');W=np.stack([labels['weights']*(labels['labels']==i) for i in range(3)])
assert n==len(labels['weights'])
def localM(a,b):return sym(np.einsum('rn,bni,cnj->rbcij',W,a,b,optimize=True))
raw=np.load('opt09.npz');u0=np.zeros_like(a)
for mode,val in zip(raw['modes'].T,raw['a'].T):
 if np.any(val):u0[:,mode[0]%N,mode[1]%N,mode[2]]=val
u0=project(u0);Q0=np.linalg.eigh(M(curl(u0),curl(u0),mask)/2)[1]
nb=int(np.ceil(np.log2(np.sqrt(3)*K)))+1;band=np.zeros(q.shape,int)
for b in range(1,nb):band[(q>4**(b-1))&(q<=4**b)]=b
masks=[mask&(band==b) for b in range(nb)];B=np.arange(nb);lc=np.zeros(q.shape);lc[q>0]=.5*np.log2(q[q>0])
v=real(a);wh=curl(a);w=real(wh);R=project(hat(np.cross(v,w,axisa=0,axisb=0,axisc=0)))-nu*q*a;wt=curl(R)
adv=np.zeros_like(v);st=np.zeros_like(v);up=ip(v,x);Ap=np.zeros((len(x),3,3));Gw=np.zeros_like(Ap)
# Physical RHS evaluated at markers with independent factors, no product interpolation.
for i in range(3):
 gu=real(1j*k[i]*a);gw=real(1j*k[i]*wh);st+=w[i]*gu;adv+=v[i]*gw
 Ap[:,:,i]=ip(gu,x);Gw[:,:,i]=ip(gw,x)
ah=hat(adv);sh=hat(st);vis=-nu*q*wh;Z0=inner(wh,wh)/2;E=inner(a,a)/2;mass=.5*wtg*np.sum(abs(wh)**2,axis=0);emass=.5*wtg*np.sum(abs(a)**2,axis=0)
Zb=np.array([mass[m].sum() for m in masks]);p=Zb/Z0;L=float(B@p);Lc=float(np.sum(mass*lc)/Z0);KL=float(2*Lc+np.log2(E/Z0));nz=(mass>0)&(emass>0);KL_direct=float(np.sum(mass[nz]/Z0*np.log2((mass[nz]/Z0)/(emass[nz]/E))))
TV=np.array([[np.trace(M(wh,z,m)) for m in masks] for z in (-ah,sh,vis)]);Ld=TV@(B-L)/Z0;rate=np.array([np.trace(M(wh,wt,m)) for m in masks])
# Global normalized shell Fisher/Hellinger rate; exact on current Galerkin curve.
pd=(rate-p*rate.sum())/Z0
F_shell=.25*np.sum(np.divide(pd*pd,p,out=np.zeros_like(p),where=p>0))
wb=np.array([ip(real(wh*m),x) for m in masks]);Gbc=localM(wb,wb)/2;Glocal=Gbc.sum(axis=(1,2));Gglob=np.array([M(wh,wh,m)/2 for m in masks]);cross=Gbc.sum(axis=0).sum(axis=(0,1))-Gglob.sum(0)
gd=np.array([Gbc[:,b,b] for b in range(nb)]).swapaxes(0,1);share=np.einsum('ij,rbik,kj->rbj',Q0,gd,Q0);share=np.maximum(share,0);share/=share.sum()
# Per-band pairwise antisymmetric transport and cross material rate.
T=np.empty((nb,nb,3,3));ab=[]
for c,m in enumerate(masks):
 wc=wh*m;ac=np.zeros_like(v);cp=np.zeros_like(up)
 for i in range(3):
  g=real(1j*k[i]*wc);ac+=v[i]*g;cp+=up[:,i,None]*ip(g,x)
 ac=hat(ac);ab.append(ip(real(wt*m),x)+cp)
 for b,mb in enumerate(masks):T[b,c]=M(wh,-ac,mb)
ab=np.array(ab);Bbc=(localM(ab,wb)+localM(wb,ab))/2;wp=wb.sum(0);direct=ip(real(wt),x)+np.einsum('pij,pj->pi',Gw,up);S=(Ap+Ap.swapaxes(1,2))/2;physical=np.einsum('pij,pj->pi',S,wp)+ip(real(vis),x)
Bk=sym(np.einsum('rn,ni,nj->rij',W,wp,direct));Bp=sym(np.einsum('rn,ni,nj->rij',W,wp,physical));Ttr=np.trace(T,axis1=-2,axis2=-1);diff=B[:,None]-B[None,:]
# Full material diagnostic under quadrature internally normalized with its own diagonal total, not global exact.
zquad=float(np.einsum('rn,bni,bni->',W,wb,wb)/2);zqprime=float(np.einsum('rn,bni,bni->',W,wb,ab));alpha=zqprime/(2*zquad);normaldot=ab-alpha*wb
F_joint_quad=float(np.einsum('rn,bni,bni->',W,normaldot,normaldot)/(2*zquad))
# local directional share rates (internal quadrature)
wr=np.einsum('bni,ij->bnj',wb,Q0);ar=np.einsum('bni,ij->bnj',ab,Q0);pqr=np.einsum('rn,bni,bni->rbi',W,wr,ar)/zquad-share*zqprime/zquad
F_share_quad=.25*np.sum(np.divide(pqr*pqr,share,out=np.zeros_like(share),where=share>0))
row=dict(N=N,t=t,Z=Z0,E=E,Zb=Zb.tolist(),p=p.tolist(),L=L,Lc=Lc,JensenGap=KL/2,KL=KL,KL_direct=KL_direct,Lprime= float(rate@(B-L)/Z0),Lprime_terms=Ld.tolist(),rate_b=rate.tolist(),T_S_V=TV.tolist(),Gglobal=Gglob.tolist(),localGbc=Gbc.tolist(),localG=Glocal.tolist(),local_share=share.tolist(),local_quad_residual=cross.tolist(),rhs_error=inner(wt-sh+ah-vis,wt-sh+ah-vis)**.5,rate_closure=float(np.max(abs(rate-TV.sum(0)))),tailD=float(np.sum(q*mass*(np.max(abs(k),axis=0)>.8*K))/np.sum(q*mass)),T=T.tolist(),S=np.array([M(wh,sh,m) for m in masks]).tolist(),V=np.array([M(wh,vis,m) for m in masks]).tolist(),T_antisym=float(np.max(abs(T+T.swapaxes(0,1)))),T_closure=float(np.max(abs(Ttr.sum(1)-TV[0]))),Lprime_Tpair=float(np.sum(diff*Ttr)/(2*Z0)),localBbc=Bbc.tolist(),local_Bk=Bk.tolist(),local_Bphys=Bp.tolist(),local_Bclosure=float(np.max(abs(Bbc.sum(axis=(1,2))-Bk))),F_shell=F_shell,F_joint_quad=F_joint_quad,F_share_quad=F_share_quad,zquad=zquad,Lviscov=float(-2*nu*(np.sum(mass*q*band)/Z0-L*np.sum(mass*q)/Z0)))
# actual Eulerian jerk on retained path; nondimensional normalization carried explicitly.
R2=project(hat(np.cross(real(R),w,axisa=0,axisb=0,axisc=0)+np.cross(v,real(wt),axisa=0,axisb=0,axisc=0)))-nu*q*R
wtt=curl(R2);Zp=inner(wh,wt);Zpp=inner(wt,wt)+inner(wh,wtt)
Npp=sum(b*(inner(wt*m,wt*m)+inner(wh*m,wtt*m)) for b,m in enumerate(masks))
row['Lpp']=(Npp-L*Zpp-2*row['Lprime']*Zp)/Z0
# pressure Hessian and gradient from same retained q source; full padded continuum pressure not claimed.
Ach=np.array([real(1j*k[i]*a) for i in range(3)]).swapaxes(0,1)
qh=hat(np.einsum('ijxyz,jixyz->xyz',Ach,Ach));ph=qh*inv;press_term=np.zeros_like(w)
for i in range(3):
 gp=real(1j*k[i]*ph);press_term+=gp*real(1j*k[i]*wh)
 for l in range(3):press_term[l]-=real(-k[l]*k[i]*ph)*w[i]
pt=hat(press_term);row['Lpp_pressure_retained_source']=inner((band-L)*wh,pt)/Z0
json.dump(row,open(out,'w'));print(N,t,'L',L,'terms',Ld,'Hspeed',F_shell,'quad',F_joint_quad,'rhs',row['rhs_error'],'anti',row['T_antisym'],'pressure jerk',row['Lpp_pressure_retained_source'],flush=True)
