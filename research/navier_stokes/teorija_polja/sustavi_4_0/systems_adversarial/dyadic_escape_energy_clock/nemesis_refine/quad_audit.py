"""Nested-half material quadrature at saved native actual record state.
Same material history, no new label advection; controls sample-volume convergence, not independent seed."""
import sys,json,numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
fname,out=sys.argv[1:3]
with open(fname,'rb') as f:
 N,n=np.fromfile(f,np.int32,2); t=np.fromfile(f,np.float64,1)[0]; N=int(N);n=int(n);P=N//2+1;u=np.fromfile(f,np.complex128,3*N*N*P).reshape(3,N,N,P);x=np.fromfile(f,np.float64,n*3).reshape(n,3)
K=(N-1)//3;nu=.0001
f=np.rint(fft.fftfreq(N)*N);k=np.array(np.broadcast_arrays(f[:,None,None],f[None,:,None],np.arange(P)[None,None,:]));q=np.sum(k*k,0);mask=np.max(abs(k),0)<=K;inv=np.divide(1.,q,out=np.zeros_like(q),where=q>0)
real=lambda z:fft.irfftn(z,s=(N,)*3,axes=(-3,-2,-1),norm='forward',workers=1)
hat=lambda z:fft.rfftn(z,axes=(-3,-2,-1),norm='forward',workers=1)*mask
project=lambda z:(z-k*np.sum(k*z,axis=0)*inv)*mask
curl=lambda z:1j*np.cross(k,z,axisa=0,axisb=0,axisc=0)
def ip(v):
 sh=v.shape[:-3];v=v.reshape(-1,N,N,N);return np.array([map_coordinates(c,x.T*N/(2*np.pi),order=3,mode='grid-wrap',prefilter=True) for c in v]).T.reshape(len(x),*sh)
lab=np.load('labels.npz');wl=lab['weights'];lab=lab['labels'];W=np.stack([wl*(lab==i) for i in range(3)]);W0=np.zeros_like(W);W1=np.zeros_like(W)
for i in range(3):
 ids=np.where(lab==i)[0];j=len(ids)//2;W0[i,ids[:j]]=2*W[i,ids[:j]];W1[i,ids[j:]]=2*W[i,ids[j:]]
v=real(u);wh=curl(u);w=real(wh);ut=project(hat(np.cross(v,w,axisa=0,axisb=0,axisc=0)))-nu*q*u
wp=ip(w);up=ip(v);At=np.stack([ip(real(1j*k[i]*u)) for i in range(3)],axis=-1);Gw=np.stack([ip(real(1j*k[i]*wh)) for i in range(3)],axis=-1)
a0=np.einsum('nij,nj->ni',(At+At.transpose(0,2,1))/2,wp)+nu*ip(real(-q*wh));ak=ip(real(curl(ut)))+np.einsum('nij,nj->ni',Gw,up)
def gram(weights,a,b):
 A=np.einsum('rn,ni,nj->rij',weights,a,b);return (A+A.transpose(0,2,1))/2
rows=[]
for ww in [W,W0,W1]:rows.append(dict(G=(gram(ww,wp,wp)/2).tolist(),B0=gram(ww,wp,a0).tolist(),Bk=gram(ww,wp,ak).tolist()))
data=dict(N=N,t=t,rows=rows,max_half_G=max(float(np.max(abs(np.array(y['G'])-np.array(rows[0]['G'])))) for y in rows[1:]),max_half_B0=max(float(np.max(abs(np.array(y['B0'])-np.array(rows[0]['B0'])))) for y in rows[1:]))
json.dump(data,open(out,'w'));print(N,t,'half G',data['max_half_G'],'B0',data['max_half_B0'],[np.trace(y['B0'],axis1=-2,axis2=-1).tolist() for y in rows],flush=True)
