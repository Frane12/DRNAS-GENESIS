import os,sys,json,zipfile,io,argparse
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy import fft
def replay(zip_path,N,stride=6,padfactor=6,centerfile=None):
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
 # Physical observation centers: select two distinct intense initial sites,
 # then advance with the same full velocity, not by choosing future maxima.
 x=2*np.pi*np.arange(M)/M
 X=np.meshgrid(x,x,x,indexing='ij',sparse=True)
 wi=pI(up(curl(u))); m0=dot(wi,wi)
 first=np.unravel_index(m0.argmax(),m0.shape)
 c0=np.array([x[i] for i in first])
 dr2=sum((np.arctan2(np.sin(X[j]-c0[j]),np.cos(X[j]-c0[j])))**2 for j in range(3))
 second=np.unravel_index(np.where(dr2>(np.pi/2)**2,m0,-1).argmax(),m0.shape)
 centers0=np.array([c0,[x[i] for i in second]])
 # Freeze centers to a common continuous coordinate precision and use material
 # velocity in their evolution; the masks are observation zones, not material sets.
 if centerfile: centers0=np.array(json.load(open(centerfile))['centers0'])
 centers=centers0.copy(); del wi,m0,dr2
 def center_vel(u,centers):
    out=[]
    for c in centers:
        ex,ey,ez=[np.exp(1j*n*cj) for cj in c]
        v=np.einsum('ixyz,x,y,z->i',u,ex,ey,ez,optimize=True).real
        out.append(v)
    return np.array(out)
 def softmask(c,kappa):
    sin=[np.sin(X[j]-c[j]) for j in range(3)]
    cos=[np.cos(X[j]-c[j]) for j in range(3)]
    a=np.exp(-kappa*sum(1-z for z in cos))
    gr=np.array([-kappa*a*z for z in sin]); lap=a*(kappa*kappa*sum(z*z for z in sin)-kappa*sum(cos))
    return a,gr,lap
 def diag(u,t,idx,centers):
    wph=up(curl(u)); w=pI(wph); v=pI(up(u)); m=dot(w,w); weight=m*m; I4=float(weight.mean())
    wt=pI(up(curl(rhs(u)))); wmat=wt.copy()
    mag=np.zeros_like(m); grad=np.zeros_like(m); adv_w=np.zeros_like(w)
    for j in range(3):
      dw=pI(1j*pk[j]*wph); adv_w+=v[j]*dw; mag+=dot(dw,w)**2; grad+=dot(dw,dw)
    wmat+=adv_w
    dwlap=pI(-L*wph)
    fnum=m*dot(w,wmat)
    aeul=m*dot(w,wt)
    lapnum=nu*(m*(grad+dot(w,dwlap))+2*mag)
    anum=fnum-lapnum
    mu=float(aeul.mean()/I4)
    ar=np.divide(anum,m,out=np.zeros_like(m),where=m>0)
    # a_N is the actual Galerkin material reaction, including projection residual.
    # independently reconstruct a_N from strain, dissipation and that residual.
    stretch=np.zeros_like(w); upu=up(u)
    for j in range(3):stretch+=w[j]*pI(1j*pk[j]*upu)
    err=wmat-stretch-nu*dwlap
    anum2=m*dot(w,stretch)-nu*(m*grad+2*mag)+m*dot(w,err)
    physical_res=float(np.mean(abs(anum-anum2))/I4)
    D_rad=3*nu*float(mag.mean()/I4)
    V=4*float(((ar-mu*m)**2).mean()/I4)
    gamma=weight/I4
    avg=lambda y:float(np.mean(gamma*y))
    # independent local density identity and flux partition
    av_g=np.zeros_like(m)
    for j in range(3):av_g+=4*m*dot(w,pI(1j*pk[j]*wph))*v[j]
    transport_density_err=float(np.mean(abs(fnum-aeul-av_g/4))/I4)
    all_masks=[]
    for mode,c,cv in [('fixed',centers0,np.zeros_like(centers0)),('moving',centers,center_vel(u,centers))]:
      for kappa in (2.,4.):
        A,ga,La=softmask(c[0],kappa); B,gb,Lb=softmask(c[1],kappa)
        at=-np.einsum('i...,i->...',ga,cv[0]); bt=-np.einsum('i...,i->...',gb,cv[1])
        out=[]
        for fa,fb in [(1,0),(0,1),(1,1),(0,0)]:
          a0=A if fa else 1-A; b0=B if fb else 1-B
          sa=1 if fa else -1; sb=1 if fb else -1
          chi=a0*b0; gg=sa*ga*b0+sb*gb*a0
          motion=sa*at*b0+sb*bt*a0
          lap=sa*La*b0+sb*Lb*a0+2*sa*sb*dot(ga,gb)
          q=avg(chi); ai=float((chi*anum).mean()/I4/q)
          adv=avg(dot(gg,v)); mot=avg(motion); dif=nu*avg(lap)
          react=4*q*(ai-mu); qprime=4*float((chi*(aeul-mu*weight)).mean()/I4)+mot
          within=4*float((chi*(ar-ai*m)**2).mean()/I4)
          between=4*q*(ai-mu)**2; from_flux=(qprime-adv-mot-dif)**2/(4*q)
          naive=qprime*qprime/(4*q)
          out.append(dict(q=q,ai=ai,qprime=qprime,mask_motion=mot,fluid_advection=adv,diffusion=dif,reaction=react,balance_res=qprime-mot-adv-dif-react,within=within,between=between,from_flux=from_flux,naive=naive))
        agg={k:float(sum(r[k] for r in out)) for k in ['q','qprime','mask_motion','fluid_advection','diffusion','reaction','within','between','from_flux','naive']}
        agg['variance_res']=V-agg['within']-agg['between']
        agg['between_res']=agg['between']-agg['from_flux']
        agg['diff_fisher']=sum(r['diffusion']**2/r['q'] for r in out)
        agg['diff_cap']=nu*16/3*(4*kappa)*D_rad
        all_masks.append(dict(mode=mode,kappa=kappa,rows=out,agg=agg))
    W=I4**.25; Bc=nu**(-.6)*W**1.6
    return dict(i=idx,t=float(t),Z=float(m.mean()/2),Zref=float(ref['Z'][idx]),W=W,B=Bc,mu=mu,a_mean=float(anum.mean()/I4),V=V,D_rad=D_rad,physical_res=physical_res,transport_density_err=transport_density_err,centers=centers.tolist(),masks=all_masks)
 times=ref['t'];hit=np.flatnonzero(ref['Z']>=2000);end=int(hit[0]) if len(hit) else len(times)-1;rows=[]
 for i in range(end+1):
    if i%stride==0 or i==end:
        row=diag(u,times[i],i,centers);rows.append(row);mrow=row['masks'][2]['agg'];print(N,M,i,row['Z'],row['V'],mrow['between'],mrow['naive'],mrow['between_res'],flush=True)
    if i==end:break
    dt=times[i+1]-times[i]
    # coupled stage-aligned SSPRK3 velocity and material centers
    u0=u; c0=centers
    u1=u0+dt*rhs(u0); c1=c0+dt*center_vel(u0,c0)
    u2=.75*u0+.25*(u1+dt*rhs(u1)); c2=.75*c0+.25*(c1+dt*center_vel(u1,c1))
    u=(u0+2*(u2+dt*rhs(u2)))/3; centers=(c0+2*(c2+dt*center_vel(u2,c2)))/3
 return dict(N=N,K=K,pad=M,nu=nu,stride=stride,end=end,centers0=centers0.tolist(),rows=rows)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('zip');p.add_argument('--N',type=int);p.add_argument('--out');p.add_argument('--stride',type=int,default=6);p.add_argument('--padfactor',type=int,default=6);p.add_argument('--centerfile');a=p.parse_args();r=replay(a.zip,a.N,a.stride,a.padfactor,a.centerfile);json.dump(r,open(a.out,'w'),indent=2)

