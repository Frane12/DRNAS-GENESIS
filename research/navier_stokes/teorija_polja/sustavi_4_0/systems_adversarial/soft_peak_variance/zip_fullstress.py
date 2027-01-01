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
 def diag(u,t,i):
    v=I(up(u)); om=I(up(curl(u))); X=float(np.mean(dot(om,om))); w=om/np.sqrt(X)
    A=I(1j*up(u)[:,None]*pk[None]);S=(A+A.swapaxes(0,1))/2; Sw=np.einsum('ij...,j...->i...',S,w)
    alpha=float(np.mean(dot(w,Sw))); Gw=I(1j*up(curl(u))[:,None]*pk[None])/np.sqrt(X)
    Kap=float(np.mean(np.sum(Gw*Gw,axis=(0,1))))
    d=nu*(I(-L*up(curl(u)))/np.sqrt(X)+Kap*w); D=float(np.mean(dot(d,d)))
    T=F(v[:,None]*v[None]); Tk=np.einsum('ij...,j...->i...',T,pk)
    p=-dot(Tk,pk)*pinv; C=np.cross(pk,Tk,axis=0)*pinv
    # pressure Hessian and receiver, independently computed from actual w.
    H=I(-pk[:,None]*pk[None]*p); pressure=float(-np.mean(np.einsum('i...,ij...,j...->...',w,H,w)))
    nh=pk*np.sqrt(pinv); tn=Tk*np.sqrt(pinv); scalar=-p
    plane=T-nh[:,None]*tn[None,:]-tn[:,None]*nh[None,:]+scalar*nh[:,None]*nh[None,:]
    zero=float(np.sum(abs(T[...,0,0,0])**2));plane[...,0,0,0]=0
    norm=lambda x:float(np.sum(abs(x)**2))
    credit=float(np.mean(dot(v,v)**2));pnorm=norm(p);cnorm=norm(C);pl=norm(plane)
    fw=I(np.einsum('i...,j...,ij...->...',pk,pk,F(w[:,None]*w[None])))
    fw2=float(np.mean(fw*fw)); pp=float(np.mean(I(p)*fw))
    comp=float(-np.mean(np.einsum('ij...,ai...,aj...->...',S,Gw,Gw)))
    R2=float(np.mean(dot(Sw-alpha*w,Sw-alpha*w)))
    R=R2+pressure-.5*alpha**2+2*nu*comp-2*D
    transport=float(-np.mean(dot(d,I(C)))/(nu*np.sqrt(X)))
    return dict(i=i,t=float(t),Z=X/2,Z_ref=float(ref['Z'][i]),alpha=alpha,P_full=pp,fw2=fw2,D_X=D/(nu*nu*X),credit=credit,pnorm=pnorm,Cnorm=cnorm,plane=pl,zero=zero,R=R,stress_error=credit-pnorm-2*cnorm-pl-zero,pressure_error=pp-pressure,transport_error=transport-alpha)
 times=ref['t']; hit=np.flatnonzero(ref['Z']>=2000);end=int(hit[0]) if len(hit) else len(times)-1; rows=[]
 for i in range(end+1):
    if i%stride==0 or i==end:
        row=diag(u,times[i],i);rows.append(row);print(N,i,row['Z'],row['Z_ref'],row['stress_error'],flush=True)
    if i==end:break
    dt=times[i+1]-times[i]
    a=u+dt*rhs(u);a=.75*u+.25*(a+dt*rhs(a));u=(u+2*(a+dt*rhs(a)))/3
 ar=lambda key:np.array([r[key] for r in rows]);tt=ar('t'); a=tt[-1]-tt; integ=lambda x:float(np.trapezoid(x,x=tt))
 P=integ(a*ar('P_full'));Ftest=integ(a*a*ar('fw2'));Ap=integ(ar('alpha'));DX=integ(ar('D_X'));credit=integ(ar('credit'));pl=integ(ar('plane'));zero=integ(ar('zero'))
 summary=dict(N=N,rows=len(rows),end=end,Z_end=rows[-1]['Z'],Pweighted=2*P,Rweighted=2*integ(a*ar('R')),cs_gap=credit-pl-zero-P*P/Ftest-2*Ap*Ap/DX,credit=credit,max_Zrel=float(np.max(abs(ar('Z')-ar('Z_ref'))/ar('Z_ref'))),max_stress_error=float(np.max(abs(ar('stress_error')))),max_pressure_error=float(np.max(abs(ar('pressure_error')))),max_transport_error=float(np.max(abs(ar('transport_error')))))
 return dict(summary=summary,rows=rows)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('zip');p.add_argument('--N',type=int);p.add_argument('--out');p.add_argument('--stride',type=int,default=6);a=p.parse_args();r=replay(a.zip,a.N,a.stride);json.dump(r,open(a.out,'w'),indent=2);print(r['summary'])
