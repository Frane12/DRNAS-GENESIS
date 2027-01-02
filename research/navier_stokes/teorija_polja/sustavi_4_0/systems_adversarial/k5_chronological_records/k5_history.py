"""K5 opt09 chronological pressure cohorts through two actual Z records.
Full unforced Galerkin 3DNS; source masks on same flow, fresh injection by zone/record.
Independent advected original Sobol receiver labels. No physical reset.
"""
import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
import json,sys,time
from pathlib import Path
N=int(sys.argv[1]); dt=float(sys.argv[2]); output=Path(sys.argv[3])
nu=.0001; anchor=0; end=.65; K=(N-1)//3
axes=(-3,-2,-1); shape=(N,N,N); n2=N**3
f=fft.fftfreq(N)*N; f=np.rint(f); j=np.arange(N//2+1)
k=np.array(np.broadcast_arrays(f[:,None,None],f[None,:,None],j[None,None,:]))
k2=np.sum(k*k,axis=0); mask=np.all(abs(k)<=K,axis=0); inv=np.zeros_like(k2); inv[k2>0]=1/k2[k2>0]
sy=[(a,b,-k[a]*k[b]*inv)for a in range(3)for b in range(a,3)]
def hat(x):return fft.rfftn(x,axes=axes)*mask
def real(x):return fft.irfftn(x,s=shape,axes=axes)
def project(x):return (x-k*np.sum(k*x,axis=0)*inv)*mask
def grad(x):return np.stack([real(1j*k[a]*x) for a in range(3)],axis=-4)
def curl(x):return 1j*np.cross(k,x,axisa=0,axisb=0,axisc=0)
def ustate(u):
 v=real(u); w=real(curl(u)); ud=project(hat(np.cross(v,w,axisa=0,axisb=0,axisc=0)))-nu*k2*u
 return v,w,ud
def pass_rhs(s,v,diff=nu):
 return -hat(np.sum(grad(s)*v,axis=-4))-diff*k2*s
def pressure_fields(s,S,w=None):
 # contraction S:H and Hessian times omega for each scalar field.
 sh=s.shape[:-3]; contr=np.zeros((*sh,*shape)); hw=np.zeros((*sh,3,*shape)) if w is not None else None
 for a,b,sym in sy:
  h=real(s*sym)
  contr+=(1 if a==b else 2)*h*S[a,b]
  if hw is not None:
   hw[...,a,:,:,:]+=h*w[b]
   if a!=b:hw[...,b,:,:,:]+=h*w[a]
 return contr,hw
def makeq(u,ud=None):
 A=grad(u); S=(A+A.swapaxes(0,1))/2
 q=hat(np.einsum('ij...,ji...->...',A,A))
 if ud is None:return q,S
 Ad=grad(ud); qd=2*hat(np.einsum('ij...,ji...->...',A,Ad))
 return q,S,qd,A
x,y,z=np.meshgrid(*[np.arange(N)*2*np.pi/N]*3,indexing='ij')
root=Path(__file__).resolve().parent
raw=np.load(root/'nemesis_refine/opt09.npz')
u=np.zeros((3,*k2.shape),complex)
for mode,value in zip(raw['modes'].T,raw['a'].T):
 if np.any(value):
  assert max(abs(mode))<=K
  u[:,mode[0]%N,mode[1]%N,mode[2]]=value*n2
u=project(u); center=np.array(json.loads(str(raw['meta']))['marker'])
r=sum(1-np.cos(a-b) for a,b in zip([x,y,z],center))
a=.8*np.exp(-r/.17); b=.8*np.exp(-r/.72)
m=np.array([a,b-a,1-b])
labels=np.load(root/'nemesis_refine/labels.npz')
points=labels['x'].T; lab=labels['labels']; weights=labels['weights']
coords=np.array([x,y,z])*N/(2*np.pi); clipmax=0.0; initial_vol=m.mean(axis=(1,2,3))
def after(st):
 u,m,Q=st; v,w,ud=ustate(u); q,S,qd,A=makeq(u,ud)
 # 0..2 old at t=0, 3..5 produced through first record, 6..8 during second.
 base=pass_rhs(Q,v); sc,_=pressure_fields(np.concatenate((Q,q[None])),S)
 base-=2*hat(sc[:-1])
 fresh=qd-pass_rhs(q,v)+2*hat(sc[-1])
 base[-3:]+=hat(m*real(fresh))
 return ud,base
def interp(v,c):
 return np.stack([map_coordinates(z,c,order=3,mode='grid-wrap',prefilter=True) for z in v])
def advect_mask(m,h,vm,ve):
 global clipmax
 c=coords-h*N/(4*np.pi)*ve
 c=coords-h*N/(2*np.pi)*interp(vm,c)
 a=interp(m,c); clipmax=max(clipmax,float(np.maximum(-a,a-1).max()))
 a=np.clip(a,0,1); return a/a.sum(axis=0)
def ip(v,pp):
 return interp(v,pp*N/(2*np.pi))
def step(st,h):
 u,m,Q,pp=st; y=(u,Q)
 def rhs(y,m):return after((y[0],m,y[1]))
 def add(y,k,h):return tuple(a+h*b for a,b in zip(y,k))
 k1=rhs(y,m); y2=add(y,k1,h/2);v0=real(u);v2=real(y2[0]);p1=ip(v0,pp)
 m2=advect_mask(m,h/2,(v0+v2)/2,v2)
 k2=rhs(y2,m2);y3=add(y,k2,h/2);v3=real(y3[0]);p2=ip(v2,pp+h*p1/2)
 m3=advect_mask(m,h/2,(v0+v3)/2,v3)
 k3=rhs(y3,m3);y4=add(y,k3,h);v4=real(y4[0]);p3=ip(v3,pp+h*p2/2)
 m4=advect_mask(m,h,v3,v4)
 k4=rhs(y4,m4);p4=ip(v4,pp+h*p3)
 yn=tuple(a+h*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(y,k1,k2,k3,k4))
 mn=advect_mask(m,h,v3,real(yn[0]))
 pn=pp+h*(p1+2*p2+2*p3+p4)/6
 return (yn[0],mn,yn[1],pn)
def zval(u):
 return .5*np.mean(np.sum(real(curl(u))**2,axis=0))
def ustep(u,h):
 f=lambda v:ustate(v)[2]
 a=f(u);b=f(u+h*a/2);c=f(u+h*b/2);d=f(u+h*c)
 return u+h*(a+2*b+2*c+d)/6
rows=[]; start=time.monotonic()
def sample(t,u,m,Q,pp,event=0):
 v,w,ud=ustate(u); q,S,qd,A=makeq(u,ud); mu=m
 c,hw=pressure_fields(np.concatenate((Q,q[None])),S,w)
 # source, receiving zone, component, signed contraction (global diag of P')
 tensor=-np.einsum('aixyz,jxyz,rxyz->arij',hw,w,mu,optimize=True)/n2
 tensor=(tensor+tensor.swapaxes(-1,-2))/2
 vals=np.diagonal(tensor,axis1=-2,axis2=-1)
 aq=real(q); err=np.sqrt(np.mean(real(Q.sum(axis=0)-q)**2)); ref=np.sqrt(np.mean(aq**2))

 # independently derive full q forcing from physical strain, vorticity, diffusion
 P=np.einsum('i...,ij...,j...->...',w,S,w)
 trS3=np.einsum('ij...,jk...,ki...->...',S,S,S)
 # exact finite Galerkin defect computed as discrepancy, not an omitted term
 S_hat=hat(S); w_hat=curl(u)
 ds=sum(np.sum(real(1j*k[i]*S_hat)**2,axis=(0,1)) for i in range(3))
 dw=sum(np.sum(real(1j*k[i]*w_hat)**2,axis=0) for i in range(3))
 f_phys=hat(-2*trS3-1.5*P-2*nu*ds+nu*dw)
 f_exact=qd-pass_rhs(q,v)+2*hat(c[-1])
 resid=np.sqrt(np.mean(real(f_exact-f_phys)**2)); fres=np.sqrt(np.mean(real(f_exact)**2))
 E=.5*np.mean(np.sum(v*v,axis=0)); Z=.5*np.mean(np.sum(w*w,axis=0))
 wt=real(curl(ud)); a=wt+np.sum(grad(curl(u))*v,axis=1)
 G=np.einsum('rxyz,ixyz,jxyz->rij',mu,w,w,optimize=True)/(2*n2)
 B=np.einsum('rxyz,ixyz,jxyz->rij',mu,w,a,optimize=True)/n2; B=(B+B.swapaxes(-1,-2))/2
 # Independent sharp material receiver on the original transported Sobol labels.
 wp=ip(w,pp); ap=ip(a,pp)
 wlab=np.stack([weights*(lab==j) for j in range(3)])
 Gp=np.einsum('rn,in,jn->rij',wlab,wp,wp)/2
 Bp=np.einsum('rn,in,jn->rij',wlab,wp,ap); Bp=(Bp+Bp.swapaxes(-1,-2))/2
 hwp=np.stack([ip(hwi,pp) for hwi in hw])
 Tp=-np.einsum('ain,jn,rn->arij',hwp,wp,wlab,optimize=True)
 Tp=(Tp+Tp.swapaxes(-1,-2))/2
 ep,Vp=np.linalg.eigh(Gp); sp=np.einsum('rji,rjk,rki->ri',Vp,Bp,Vp)
 # intensity vs redirection pointwise on same labels; zeros use direct polynomial jet.
 rho2=np.sum(wp*wp,axis=0); alpha=np.divide(np.sum(wp*ap,axis=0),rho2,out=np.zeros_like(rho2),where=rho2>0)
 Ip=np.einsum('rn,in,jn,n->rij',wlab,wp,wp,alpha,optimize=True)
 Op=Bp-Ip
 # Exact projected-field second material jet, plus continuum pressure & viscosity and projection remainder.
 u2=project(hat(np.cross(real(ud),w,axisa=0,axisb=0,axisc=0)+np.cross(v,wt,axisa=0,axisb=0,axisc=0)))-nu*k2*ud
 acc=real(ud)+np.einsum('ij...,j...->i...',A,v)
 wh=curl(u);gwh=grad(wh)
 beta=real(curl(u2))+2*np.sum(grad(curl(ud))*v,axis=1)+np.sum(gwh*acc,axis=1)
 for i in range(3):
  for j in range(i,3):
   beta+=(1 if i==j else 2)*v[i]*v[j]*real(-k[i]*k[j]*wh)
 Sp=np.einsum('ij...,j...->i...',S,w)
 lapw=real(-k2*wh);lapS=real(-k2*hat(S))
 DtLapw=real(-k2*curl(ud))+np.sum(grad(-k2*wh)*v,axis=1)
 bv=nu*(np.einsum('ij...,j...->i...',lapS,w)+np.einsum('ij...,j...->i...',S,lapw)+DtLapw)
 bpp=ip(beta,pp); bvp=ip(bv,pp)
 def moment(x,y):
  o=np.einsum('rn,in,jn->rij',wlab,x,y,optimize=True);return (o+o.swapaxes(-1,-2))/2
 FullBp=moment(ap,ap)+moment(wp,bpp); ViscBp=moment(wp,bvp)
 ProjBp=FullBp-moment(ap,ap)-Tp[-1]-ViscBp
 eig=np.linalg.eigvalsh(G); ev=np.linalg.eigh(G)[1]; slopes=np.einsum('rji,rjk,rki->ri',ev,B,ev)
 d2=np.sum(real(-k2*u)**2); edge=np.max(abs(k),axis=0)>=(K*2/3)
 tail=np.sum(real(-k2*u*edge)**2)/d2
 row=dict(t=t,E=E,Z=Z,tail=tail,mask_min=float(mu.min()),mask_clip_max=clipmax,mask_volume_drift=(mu.mean(axis=(1,2,3))-initial_vol).tolist(),mask_sum=float(np.max(abs(mu.sum(axis=0)-1))),q_relative_error=err/ref,event=event,particle_G=Gp.tolist(),particle_Bprime=FullBp.tolist(),particle_Bprime_aa=moment(ap,ap).tolist(),particle_Bprime_visc=ViscBp.tolist(),particle_Bprime_projection=ProjBp.tolist(),particle_B=Bp.tolist(),particle_I=Ip.tolist(),particle_O=Op.tolist(),particle_slopes=sp.tolist(),particle_pressure_tensor=Tp.tolist(),particle_eig=ep.tolist(),forcing_defect_relative=resid/fres,pressure=vals.tolist(),pressure_tensor=tensor.tolist(),pressure_sum=vals.sum(axis=-1).tolist(),G=G.tolist(),B=B.tolist(),eig=eig.tolist(),slopes=slopes.tolist())
 rows.append(row);output.write_text(json.dumps(dict(N=N,K=K,dt=dt,nu=nu,anchor=anchor,rows=rows)))
 print(N,dt,round(t,5),'record',event,'Z',round(Z,5),'qerr',err/ref,'A cohorts',np.round(vals[:-1,0].sum(axis=-1),4),'tail',tail,'secs',round(time.monotonic()-start,1),flush=True)
q,S=makeq(u);old=hat(m*real(q));Q=np.zeros((6,*q.shape),complex);Q[:3]=old
st=(u,m,Q,points);t=0;records=[]; Z0=zval(u);target=Z0*2;nextsample=.025
sample(0,*st)
while t<end-1e-10 and len(records)<2:
 h=min(dt,end-t,nextsample-t)
 if h<1e-11:nextsample+=.025;continue
 trial=step(st,h);znew=zval(trial[0]); event=0
 if znew>=target:
  lo=0.;hi=h
  for _ in range(23):
   mid=(lo+hi)/2
   if zval(ustep(st[0],mid))>=target:hi=mid
   else:lo=mid
  h=hi;trial=step(st,h);event=len(records)+1
 st=trial;t+=h
 if event or t>=nextsample-1e-10:sample(t,*st,event=event)
 if t>=nextsample-1e-10:nextsample+=.025
 if event:
  records.append(t);target*=2
  if len(records)==1:
   u,m,Q,pp=st;st=(u,m,np.concatenate([Q,np.zeros_like(Q[:3])]),pp)
print('COMPLETE',N,dt,'records',records,'t',t,'Z',zval(st[0]),flush=True)
