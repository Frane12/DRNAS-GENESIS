"""One-way diagnostic on actual unforced, dealiasing Fourier Galerkin 3DNS.
Old q at anchor t0 split into A/B/C; new q from exact residual.
Last-hop old A feedback via A/B/C tracked by passive evolution, no reset of u.
All scalars projected to same retained Fourier space; finite periodic experiment.
"""
import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
import json,sys,time
from pathlib import Path
N=int(sys.argv[1]); dt=float(sys.argv[2]); output=Path(sys.argv[3])
nu=.035; anchor=2.6; end=3.35; K=(N-1)//3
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
f=2.8*np.exp(np.cos(x)+np.cos(y)-2)*(1+.8*np.cos(z))
u=project(hat(np.array([-f*np.sin(y)-1.1*np.sin(x)*np.cos(z)+.7*np.sin(z),f*np.sin(x)-1.1*np.cos(z)*np.sin(y)+.7*np.cos(z),1.1*(np.cos(x)+np.cos(y))*np.sin(z)])))
r=2-np.cos(x)-np.cos(y)
a=.8*np.exp(-3*r); b=.8*np.exp(-.6*r)
m=np.array([a,b-a,1-b]); Q=None
coords=np.array([x,y,z])*N/(2*np.pi); clipmax=0.0; initial_vol=m.mean(axis=(1,2,3))
def before(st):
 u,m=st; v,w,ud=ustate(u); return (ud,)
def after(st):
 u,m,Q=st; v,w,ud=ustate(u); q,S,qd,A=makeq(u,ud)
 # 0..2 old A/B/C full, 3 fresh full, 4 old A passive, 5..7 last feedback via zone A/B/C
 base=pass_rhs(Q,v); sc,_=pressure_fields(np.concatenate((Q[:4],q[None])),S)
 base[:4]-=2*hat(sc[:4])
 fresh=qd-pass_rhs(q,v)+2*hat(sc[4])
 base[3]+=fresh
 base[5:8]+=-2*hat(m*sc[0])
 return ud,base
def interp(v,c):
 return np.stack([map_coordinates(z,c,order=3,mode='grid-wrap',prefilter=True) for z in v])
def advect_mask(m,h,vm,ve):
 global clipmax
 c=coords-h*N/(4*np.pi)*ve
 c=coords-h*N/(2*np.pi)*interp(vm,c)
 a=interp(m,c); clipmax=max(clipmax,float(np.maximum(-a,a-1).max()))
 a=np.clip(a,0,1); return a/a.sum(axis=0)
def step(st,h,F):
 u,m,*q=st; y=(u,*q)
 def rhs(y,m):return F((y[0],m,*y[1:]))
 def add(y,k,h):return tuple(a+h*b for a,b in zip(y,k))
 k1=rhs(y,m); y2=add(y,k1,h/2);v0=real(u);v2=real(y2[0])
 m2=advect_mask(m,h/2,(v0+v2)/2,v2) if q else m
 k2=rhs(y2,m2);y3=add(y,k2,h/2);v3=real(y3[0])
 m3=advect_mask(m,h/2,(v0+v3)/2,v3) if q else m
 k3=rhs(y3,m3);y4=add(y,k3,h);v4=real(y4[0])
 m4=advect_mask(m,h,v3,v4) if q else m
 k4=rhs(y4,m4)
 yn=tuple(a+h*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(y,k1,k2,k3,k4))
 mn=advect_mask(m,h,v3,real(yn[0]))
 return (yn[0],mn,*yn[1:])
rows=[]; start=time.monotonic()
def sample(t,u,m,Q):
 v,w,ud=ustate(u); q,S,qd,A=makeq(u,ud); mu=m
 c,hw=pressure_fields(np.concatenate((Q,q[None])),S,w)
 # source, receiving zone, component, signed contraction (global diag of P')
 tensor=-np.einsum('aixyz,jxyz,rxyz->arij',hw,w,mu,optimize=True)/n2
 tensor=(tensor+tensor.swapaxes(-1,-2))/2
 vals=np.diagonal(tensor,axis1=-2,axis2=-1)
 aq=real(q); err=np.sqrt(np.mean(real(Q[:4].sum(axis=0)-q)**2)); ref=np.sqrt(np.mean(aq**2))
 hoperr=np.sqrt(np.mean(real(Q[0]-Q[4:].sum(axis=0))**2))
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
 eig=np.linalg.eigvalsh(G); ev=np.linalg.eigh(G)[1]; slopes=np.einsum('rji,rjk,rki->ri',ev,B,ev)
 d2=np.sum(real(-k2*u)**2); edge=np.max(abs(k),axis=0)>=(K*2/3)
 tail=np.sum(real(-k2*u*edge)**2)/d2
 row=dict(t=t,E=E,Z=Z,tail=tail,mask_min=float(mu.min()),mask_clip_max=clipmax,mask_volume_drift=(mu.mean(axis=(1,2,3))-initial_vol).tolist(),mask_sum=float(np.max(abs(mu.sum(axis=0)-1))),q_relative_error=err/ref,hop_error=hoperr,forcing_defect_relative=resid/fres,pressure=vals.tolist(),pressure_tensor=tensor.tolist(),pressure_sum=vals.sum(axis=-1).tolist(),G=G.tolist(),B=B.tolist(),eig=eig.tolist(),slopes=slopes.tolist())
 rows.append(row);output.write_text(json.dumps(dict(N=N,K=K,dt=dt,nu=nu,anchor=anchor,rows=rows)))
 print(N,dt,round(t,4),'Z',round(Z,5),'qerr',err/ref,'A old+fresh',np.round(vals[:4,0].sum(axis=-1),5),'A last-hop',np.round(vals[4:8,0].sum(axis=-1),5),'tail',tail,'secs',round(time.monotonic()-start,1),flush=True)
st=(u,m); t=0
while t<anchor-1e-10:
 h=min(dt,anchor-t);st=step(st,h,before);t+=h
u,m=st;q,S=makeq(u);old=hat(m*real(q));Q=np.zeros((8,*q.shape),complex);Q[:3]=old;Q[4]=old[0]
st=(u,m,Q);sample(t,*st)
for terminal in np.arange(anchor+.05,end+.00001,.05):
 while t<terminal-1e-10:
  h=min(dt,terminal-t);st=step(st,h,after);t+=h
 sample(t,*st)
