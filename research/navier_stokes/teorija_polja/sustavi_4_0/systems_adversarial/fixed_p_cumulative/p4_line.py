import os,sys,json,zipfile,io,argparse
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft
def replay(zip_path,N,stride=6,padfactor=8):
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
 M=fft.next_fast_len(padfactor*K+1); pn=np.rint(fft.fftfreq(M)*M).astype(int); pk=np.array(np.meshgrid(pn,pn,pn,indexing='ij')); L=np.sum(pk*pk,axis=0)
 pinv=np.divide(1,L,out=np.zeros_like(L,dtype=float),where=L!=0); nz=L!=0; ox=np.where(abs(n)<=K)[0]; px=n[ox]%M
 def up(a):
    b=np.zeros(a.shape[:-3]+(M,M,M),complex);b[...,px[:,None,None],px[None,:,None],px[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return b
 pI=I;pF=F;pk2=L
 def phat(u):
    v=pI(up(u)); p=np.zeros(L.shape,complex)
    for i in range(3):
      for j in range(i,3):p-=pF(v[i]*v[j])*pk[i]*pk[j]*pinv*(1 if i==j else 2)
    return p
 def diag(u,t,idx):
    wp=up(curl(u)); w=pI(wp); m=dot(w,w); weight=m*m; I4=float(weight.mean())
    W=I4**.25; B=nu**(-.6)*W**1.6
    invm=np.divide(1,m,out=np.zeros_like(m),where=m>0)
    # g = (omega dot grad) omega; dotwg = omega dot g.
    g=np.zeros_like(w); full_grad=np.zeros_like(m); mag_grad=np.zeros_like(m)
    for j in range(3):
        dw=pI(1j*pk[j]*wp)
        g+=w[j]*dw
        full_grad+=dot(dw,dw); mag_grad+=dot(w,dw)**2
    dotwg=dot(w,g); radial=dotwg**2*invm
    Dlong=nu*float((3*radial).mean()/I4)
    Dbend=nu*float((dot(g,g)-radial).mean()/I4)
    Dpar=Dlong+Dbend
    Dtotal=nu*float((m*full_grad+2*mag_grad).mean()/I4)
    Dperp=Dtotal-Dpar
    p=phat(u); gp=pI(1j*pk*p); wgp=dot(w,gp); ggp=dot(g,gp)
    Plong=float((3*dotwg*wgp).mean()/I4)
    Pbend=float((m*ggp-dotwg*wgp).mean()/I4)
    P=Plong+Pbend
    Ph=0.
    for i in range(3):
        for j in range(i,3):
            Ph-=float((m*w[i]*w[j]*pI(-pk[i]*pk[j]*p)).mean()/I4)*(1 if i==j else 2)
    Gamma_long=float((3*m*wgp*wgp).mean()/I4)
    Gamma_bend=float((m*m*dot(gp,gp)-m*wgp*wgp).mean()/I4)
    Gamma=Gamma_long+Gamma_bend
    cap=np.sqrt(Gamma*Dpar/nu)
    # on the completed finite prefix, a = t_end-t. lambda = 1/2.
    a=ref['t'][end]-t; lam=.5; c=1-lam
    capacity=lam**2*a*a*Gamma/(4*c*nu)
    # Compute residual square directly in omega-weighted variables,
    # avoiding division by rho itself at zeros.
    d=lam*a/(2*c*nu)
    # Weighted longitudinal vectors in common sqrt(m)-scaled representation.
    sqrtm=np.sqrt(m); invsqrt=np.divide(1,sqrtm,out=np.zeros_like(m),where=m>0)
    residual_long=c*nu*float((3*(dotwg*invsqrt-d*sqrtm*wgp)**2).mean()/I4)
    # weighted curvature m*kappa = g-w*(dotwg/m); weighted P_perp grad p.
    bend=g-w*(dotwg*invm); pressure_perp=m*gp-w*wgp
    residual_bend=c*nu*float(dot(bend-d*pressure_perp,bend-d*pressure_perp).mean()/I4)
    lhs=lam*a*P-c*Dpar
    return dict(i=idx,t=float(t),Z=float(m.mean()/2),Zref=float(ref['Z'][idx]),W=W,B=B,Dlong=Dlong,Dbend=Dbend,Dpar=Dpar,Dtotal=Dtotal,Dperp=Dperp,Plong=Plong,Pbend=Pbend,P=P,Ph=Ph,P_res=P-Ph,Gamma_long=Gamma_long,Gamma_bend=Gamma_bend,Gamma=Gamma,cap=float(cap),ratio=float(P/cap),a=float(a),square_capacity=capacity,square_residual_long=residual_long,square_residual_bend=residual_bend,square_lhs=float(lhs),square_error=float(lhs-capacity+residual_long+residual_bend),Dpar_frac=Dpar/Dtotal)
 times=ref['t'];hit=np.flatnonzero(ref['Z']>=2000);end=int(hit[0]) if len(hit) else len(times)-1;rows=[]
 for i in range(end+1):
    if i%stride==0 or i==end:
        row=diag(u,times[i],i);rows.append(row);print(N,M,i,row['Z'],row['W'],row['B'],row['P'],row['P_res'],row['Dpar_frac'],row['square_error'],flush=True)
    if i==end:break
    dt=times[i+1]-times[i]
    a=u+dt*rhs(u);a=.75*u+.25*(a+dt*rhs(a));u=(u+2*(a+dt*rhs(a)))/3
 return dict(N=N,K=K,pad=M,nu=nu,stride=stride,end=end,rows=rows)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('zip');p.add_argument('--N',type=int);p.add_argument('--out');p.add_argument('--stride',type=int,default=6);p.add_argument('--padfactor',type=int,default=8);a=p.parse_args();r=replay(a.zip,a.N,a.stride,a.padfactor);json.dump(r,open(a.out,'w'),indent=2)

