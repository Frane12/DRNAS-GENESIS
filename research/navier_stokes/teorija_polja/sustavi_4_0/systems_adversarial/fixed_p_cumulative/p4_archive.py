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
 M=fft.next_fast_len(6*K+1); pn=np.rint(fft.fftfreq(M)*M).astype(int); pk=np.array(np.meshgrid(pn,pn,pn,indexing='ij')); L=np.sum(pk*pk,axis=0)
 pinv=np.divide(1,L,out=np.zeros_like(L,dtype=float),where=L!=0); nz=L!=0; ox=np.where(abs(n)<=K)[0]; px=n[ox]%M
 def up(a):
    b=np.zeros(a.shape[:-3]+(M,M,M),complex);b[...,px[:,None,None],px[None,:,None],px[None,None,:]]=a[...,ox[:,None,None],ox[None,:,None],ox[None,None,:]];return b
 pI=I;pF=F;pk2=L
 def phat(u):
    v=pI(up(u)); p=np.zeros(L.shape,complex)
    for i in range(3):
      for j in range(i,3):p-=pF(v[i]*v[j])*pk[i]*pk[j]*pinv*(1 if i==j else 2)
    return p
 from scipy.special import spherical_jn
 srad=np.sqrt(pk2)*np.pi/3; far=np.ones_like(srad); maskp=srad>0; far[maskp]=3*spherical_jn(1,srad[maskp])/srad[maskp]
 def diag(u,t,idx):
    vec=lambda a:np.moveaxis(a,0,-1)
    mat=lambda a:np.moveaxis(a,(0,1),(-2,-1))
    dot=lambda a,b:np.einsum('...i,...i->...',a,b)
    mv=lambda A,b:np.einsum('...ij,...j->...i',A,b)
    grad=lambda a:mat(np.array([[pI(1j*pk[j]*a[i]) for j in range(3)] for i in range(3)]))
    sym=lambda A:(A+A.swapaxes(-1,-2))*.5
    uP=up(u); wh=1j*np.cross(k,u,axis=0); wp=up(wh); du=rhs(u); duP=up(du); dwh=1j*np.cross(k,du,axis=0); wtp=up(dwh)
    ddu=proj(F(np.cross(I(du),I(wh),axis=0)+np.cross(I(u),I(dwh),axis=0)))-nu*k2*du
    wttp=up(1j*np.cross(k,ddu,axis=0)); v=vec(pI(uP)); vt=vec(pI(duP)); w=vec(pI(wp)); wt=vec(pI(wtp)); wtt=vec(pI(wttp))
    A=grad(uP); At=grad(duP); S=sym(A); Gw=grad(wp)
    p=phat(u); pt=np.zeros_like(p)
    for i in range(3):
        for j in range(i,3):
            pt-=pF(vt[...,i]*v[...,j]+v[...,i]*vt[...,j])*pk[i]*pk[j]*pinv*(1 if i==j else 2)
    H=mat(np.array([[pI(-pk[i]*pk[j]*p) for j in range(3)] for i in range(3)]))
    Hfar=mat(np.array([[pI(-pk[i]*pk[j]*p*far) for j in range(3)] for i in range(3)]))
    force_H=-mv(H,w); force_far=-mv(Hfar,w); force_near=force_H-force_far
    del H,Hfar
    dxw=nu*vec(pI(-pk2*wp)); D=nu*sym(grad(-pk2*uP))
    r=up(du)+pF(np.moveaxis(mv(A,v),-1,0))+1j*pk*p+nu*pk2*uP
    rt=up(ddu)+pF(np.moveaxis(mv(At,v)+mv(A,vt),-1,0))+1j*pk*pt+nu*pk2*duP
    ehat=1j*np.cross(pk,r,axis=0); e=vec(pI(ehat)); et=vec(pI(1j*np.cross(pk,rt,axis=0)))
    vmat=vt+mv(A,v); wmat=wt+mv(Gw,v)
    wmat_full=mv(S,w)+dxw+e; closure1=float(np.max(abs(wmat-wmat_full)))
    force_projection=mv(sym(grad(r)),w)+mv(S,e)+et+mv(grad(ehat),v)
    force_visc_S=mv(D,w)
    force_visc_v=mv(S,dxw)
    force_visc_acc=nu*(vec(pI(-pk2*wtp))+mv(grad(-pk2*wp),v))
    wmat2_full=force_H+force_visc_S+force_visc_v+force_visc_acc+force_projection
    wmat2=wtt+2*mv(grad(wtp),v)+mv(Gw,vmat)
    for i in range(3):
        for j in range(i,3):
            wmat2+=vec(pI(-pk[i]*pk[j]*wp))*(v[...,i]*v[...,j]*(1 if i==j else 2))[...,None]
    closure2=float(np.max(abs(wmat2-wmat2_full)))
    m=dot(w,w); mmax=m.max(); invm=np.divide(1,m,out=np.zeros_like(m),where=m>1e-40)
    f=dot(w,wmat)*invm; ft=dot(w,wt)*invm
    acc=(dot(wmat,wmat)+dot(w,wmat2))*invm-2*f*f
    acct=(dot(wt,wt)+dot(w,wtt))*invm-2*ft*ft
    sources={'turning':dot(wmat,wmat)*invm-f*f,'radial_square':-f*f,
             'pressure_near':dot(w,force_near)*invm,'pressure_far':dot(w,force_far)*invm,
             'visc_strain':dot(w,force_visc_S)*invm,'visc_vortex':dot(w,force_visc_v)*invm,
             'visc_acceleration':dot(w,force_visc_acc)*invm,'projection':dot(w,force_projection)*invm}

    p4=m*m; I4=float(p4.mean()); X=float(m.mean()); W=I4**.25; B=nu**(-.6)*W**1.6
    avg=lambda x:float(np.mean(p4*x)/I4)
    fp=avg(f); ftp=avg(ft); var=4*avg((f-fp)**2); vart=4*avg((ft-ftp)**2)
    ma=avg(acc); ea=avg(acct); sa={name:avg(val) for name,val in sources.items()}
    wSw=dot(w,mv(S,w)); axial=float(np.mean(m*wSw)/I4)
    gmw=np.einsum('...ji,...j->...i',Gw,w); gmw2=dot(gmw,gmw)
    fisher=float(4*np.mean(gmw2)/I4)
    directional=float(np.mean(m*np.sum(Gw*Gw,axis=(-2,-1))-gmw2)/I4)
    traceS=float(np.mean(p4*np.sum(S*S,axis=(-2,-1)))/(3*I4))
    traceW=-float(np.mean(m*p4)/(6*I4))
    traceDev=sa['pressure_near']+sa['pressure_far']-traceS-traceW
    projection_first=avg(dot(w,e)*invm)
    physical_first=axial-.75*nu*fisher-nu*directional+projection_first
    q=1.6; normal=fp/B; Fnorm=(ma+var)/(B*B)
    return dict(i=idx,t=float(t),Z=X/2,Zref=float(ref['Z'][idx]),I4=I4,W=W,B=B,lognorm=float(np.log(W)),mu=fp,mu_euler=ftp,mu_physics=physical_first,mu_res=fp-physical_first,first_res=fp-ftp,material_accel=ma,variance=var,acceleration=ma+var,euler_accel=ea+vart,second_res=ma+var-ea-vart,physical_source_res=ma-sum(sa.values()),closure1=closure1,closure2=closure2,sources=sa,axial=axial,magnitude_loss=.75*nu*fisher,direction_loss=nu*directional,projection_first=projection_first,traceS=traceS,traceW=traceW,traceDev=traceDev,trace_min=I4/(6*X),trace_ratio=(-traceW)/(I4/(6*X)),g=normal,Fnorm=Fnorm,g_clock_deriv=Fnorm-q*normal*normal,
                normalized_sources={k:v/(B*B) for k,v in sa.items()})
 times=ref['t'];hit=np.flatnonzero(ref['Z']>=2000);end=int(hit[0]) if len(hit) else len(times)-1;rows=[]
 for i in range(end+1):
    if i%stride==0 or i==end:
        row=diag(u,times[i],i);rows.append(row);print(N,M,i,row['Z'],row['W'],row['B'],row['g'],row['Fnorm'],row['second_res'],flush=True)
    if i==end:break
    dt=times[i+1]-times[i]
    a=u+dt*rhs(u);a=.75*u+.25*(a+dt*rhs(a));u=(u+2*(a+dt*rhs(a)))/3
 return dict(N=N,K=K,pad=M,nu=nu,stride=stride,end=end,rows=rows)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('zip');p.add_argument('--N',type=int);p.add_argument('--out');p.add_argument('--stride',type=int,default=6);a=p.parse_args();r=replay(a.zip,a.N,a.stride);json.dump(r,open(a.out,'w'),indent=2)
