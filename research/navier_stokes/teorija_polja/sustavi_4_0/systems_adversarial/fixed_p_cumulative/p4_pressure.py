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
 M=4*K+1; pn=np.rint(fft.fftfreq(M)*M).astype(int); pk=np.array(np.meshgrid(pn,pn,pn,indexing='ij')); L=np.sum(pk*pk,axis=0)
 pinv=np.divide(1,L,out=np.zeros_like(L,dtype=float),where=L!=0); nz=L!=0; ox=np.where(abs(n)<=K)[0]; px=n[ox]%M
 def up(a):
    b=np.zeros(a.shape[:-3]+(M,M,M),complex);b[...,px[:,None,None],px[None,:,None],px[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return b
 Q=fft.next_fast_len(8*K+1); qn=np.rint(fft.fftfreq(Q)*Q).astype(int); qk=np.array(np.meshgrid(qn,qn,qn,indexing='ij')); qx=n[ox]%Q
 def upq(a):
    b=np.zeros(a.shape[:-3]+(Q,Q,Q),complex);b[...,qx[:,None,None],qx[None,:,None],qx[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return b
 def diag(u,t,idx):
    v=I(up(u)); T=F(v[:,None]*v[None]); Tk=np.einsum('ij...,j...->i...',T,pk)
    p=-dot(Tk,pk)*pinv; C=np.cross(pk,Tk,axis=0)*pinv
    nh=pk*np.sqrt(pinv); tn=Tk*np.sqrt(pinv); scalar=-p
    plane=T-nh[:,None]*tn[None,:]-tn[:,None]*nh[None,:]+scalar*nh[:,None]*nh[None,:]
    zero=float(np.sum(abs(T[...,0,0,0])**2));plane[...,0,0,0]=0
    norm=lambda x:float(np.sum(abs(x)**2))
    credit=float(np.mean(dot(v,v)**2));pnorm=norm(p);cnorm=norm(C);pl=norm(plane)
    del v,T,Tk,C,nh,tn,scalar,plane
    w=I(upq(curl(u))); m=dot(w,w); I4=float(np.mean(m*m)); W=I4**.25; B=nu**(-.6)*W**1.6
    f=np.zeros((Q,Q,Q),complex)
    for i in range(3):
      for j in range(i,3):
        f+=qk[i]*qk[j]*F(m*w[i]*w[j]/I4)*(1 if i==j else 2)
    fn=norm(f)
    # Exact overlap: canonical p has support <=2K, full current <=4K.
    qi=pn%Q; cross=float(np.real(np.sum(np.conj(p)*f[qi[:,None,None],qi[None,:,None],qi[None,None,:]])))
    qk2=np.sum(qk*qk,axis=0); trace_current=qk2*F(m*m/I4)/3; dev=f-trace_current
    fn_dev=norm(dev); fn_cross=float(np.real(np.sum(np.conj(f)*dev)))
    cross_dev=float(np.real(np.sum(np.conj(p)*dev[qi[:,None,None],qi[None,:,None],qi[None,None,:]])))
    del f,trace_current,dev,qk2
    v=I(upq(u)); wtp=upq(curl(rhs(u))); wmat=I(wtp); whp=upq(curl(u))
    gradnorm=np.zeros_like(m);gmw2=np.zeros_like(m)
    for j in range(3):
      dw=I(1j*qk[j]*whp)
      gradnorm+=dot(dw,dw);gmw2+=dot(w,dw)**2;wmat+=dw*v[j]
      del dw
    lap=I(-np.sum(qk*qk,axis=0)*whp);lm=2*dot(w,lap)+2*gradnorm
    fm=dot(w,wmat);bm=.5*nu*(lm+4*np.divide(gmw2,m,out=np.zeros_like(m),where=m>1e-40));km=fm-bm
    mean=lambda q:float(np.mean(q)/I4)
    muf=mean(m*fm);mub=mean(m*bm);muk=mean(m*km)
    V=4*(mean(fm*fm)-muf*muf);V_K=4*(mean(km*km)-muk*muk)
    cross_K=8*(mean(km*bm)-muk*mub);curvature=4*mean(bm*bm)
    return dict(i=idx,t=float(t),Z=float(m.mean()/2),I4=I4,B=B,P4=cross,P4dev=cross_dev,f4norm=fn,f4devnorm=fn_dev,f4cross=fn_cross,credit=credit,pnorm=pnorm,Cnorm=cnorm,plane=pl,zero=zero,stress_res=credit-pnorm-2*cnorm-pl-zero,
                mu=muf,mean_b=mub,mean_K=muk,V=V,V_K=V_K,cross_K=cross_K,curvature=curvature,variance_split_res=V-V_K-cross_K-curvature)
 times=ref['t'];hit=np.flatnonzero(ref['Z']>=2000);end=int(hit[0]) if len(hit) else len(times)-1;rows=[]
 for i in range(end+1):
    if i%stride==0 or i==end:
        row=diag(u,times[i],i);rows.append(row);print(N,Q,i,row['Z'],row['P4'],row['f4norm'],row['stress_res'],flush=True)
    if i==end:break
    dt=times[i+1]-times[i]
    a=u+dt*rhs(u);a=.75*u+.25*(a+dt*rhs(a));u=(u+2*(a+dt*rhs(a)))/3
 return dict(N=N,K=K,pad_stress=M,pad_current=Q,nu=nu,stride=stride,end=end,rows=rows)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('zip');p.add_argument('--N',type=int);p.add_argument('--out');p.add_argument('--stride',type=int,default=6);a=p.parse_args();r=replay(a.zip,a.N,a.stride);json.dump(r,open(a.out,'w'),indent=2)
