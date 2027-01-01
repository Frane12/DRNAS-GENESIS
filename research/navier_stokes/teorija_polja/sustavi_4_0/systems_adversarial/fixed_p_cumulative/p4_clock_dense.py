import os,sys,json,zipfile,io,argparse
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft
def replay(zip_path,N,stride=6):
 z=zipfile.ZipFile(zip_path); ref=np.genfromtxt(io.BytesIO(z.read(f'data/n{N}.csv')),names=True,delimiter=',')
 initial=np.loadtxt(io.BytesIO(z.read('data/initial.tsv'))); K=(N-1)//3; nu=.01
 n=np.rint(fft.fftfreq(N)*N).astype(int); k=np.array(np.meshgrid(n,n,n,indexing='ij')); k2=np.sum(k*k,axis=0); mask=np.max(abs(k),axis=0)<=K
 inv=np.divide(1,k2,out=np.zeros_like(k2,dtype=float),where=k2!=0)
 I=lambda a:fft.ifftn(a,axes=(-3,-2,-1),workers=2,norm='forward').real
 F=lambda a:fft.fftn(a,axes=(-3,-2,-1),workers=2,norm='forward')
 dot=lambda a,b:np.sum(a*b,axis=0)
 def proj(a):return (a-k*dot(k,a)*inv)*mask
 def curl(a):return 1j*np.cross(k,a,axis=0)
 u=np.zeros(k.shape,complex)
 for x,y,z0,a,b,c,d,e,f in initial:
    ix,iy,iz=map(int,(x,y,z0));v=np.array([a+1j*b,c+1j*d,e+1j*f])
    u[:,ix%N,iy%N,iz%N]=v
    if ix>0:u[:,-ix%N,-iy%N,-iz%N]=v.conj()
 u=proj(u)
 def rhs(u):return proj(F(np.cross(I(u),I(curl(u)),axis=0)))-nu*k2*u
 M=fft.next_fast_len(4*K+1); pn=np.rint(fft.fftfreq(M)*M).astype(int); pk=np.array(np.meshgrid(pn,pn,pn,indexing='ij')); L=np.sum(pk*pk,axis=0)
 pinv=np.divide(1,L,out=np.zeros_like(L,dtype=float),where=L!=0); nz=L!=0; ox=np.where(abs(n)<=K)[0]; px=n[ox]%M
 def up(a):
    b=np.zeros(a.shape[:-3]+(M,M,M),complex);b[...,px[:,None,None],px[None,:,None],px[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return b
 pI=I;pF=F;pk2=L
 def diag(u,t,idx):
    wph=curl(u); du=rhs(u); dwh=curl(du)
    ddu=proj(F(np.cross(I(du),I(wph),axis=0)+np.cross(I(u),I(dwh),axis=0)))-nu*k2*du
    w=pI(up(wph)); wt=pI(up(dwh)); wtt=pI(up(curl(ddu)))
    m=dot(w,w); r=dot(w,wt); I4=float((m*m).mean())
    mu=float((m*r).mean()/I4)
    accel=float((2*r*r+m*(dot(wt,wt)+dot(w,wtt))).mean()/I4-4*mu*mu)
    W=I4**.25; B=nu**(-.6)*W**1.6; g=mu/B; Fn=accel/B**2
    return dict(i=idx,t=float(t),Z=float(m.mean()/2),W=W,B=B,mu=mu,accel=accel,g=g,Fnorm=Fn,lognorm=float(np.log(W)),g_clock_deriv=Fn-1.6*g*g)
 times=ref['t'];hit=np.flatnonzero(ref['Z']>=2000);end=int(hit[0]) if len(hit) else len(times)-1;rows=[]
 for i in range(end+1):
    if i%stride==0 or i==end:
        row=diag(u,times[i],i);rows.append(row)
        if i%12==0 or i==end:print(N,i,row['Z'],row['g'],row['Fnorm'],flush=True)
    if i==end:break
    dt=times[i+1]-times[i]
    a=u+dt*rhs(u);a=.75*u+.25*(a+dt*rhs(a));u=(u+2*(a+dt*rhs(a)))/3
 return dict(N=N,K=K,pad=M,nu=nu,stride=stride,end=end,rows=rows)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('zip');p.add_argument('--N',type=int);p.add_argument('--out');p.add_argument('--stride',type=int,default=1);a=p.parse_args();r=replay(a.zip,a.N,a.stride);json.dump(r,open(a.out,'w'),indent=2)

