
"""Signed adaptive transverse/parallel exchange, physical full-field quadrature."""
import numpy as np
from scipy import fft
import json,sys,hashlib,csv,os,math
KS=[[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[1,1,1]]
X=[0,-1000,-3000,-1000,1000,-2000,-1000,-2000,2000,-2000,-4000,-4000,-2000,-1000,-3000,2000,1000,-2000,-1000,-4000,3000,1000,1000,3000]
def cross(a,b):return np.stack([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
def dot(a,b):return np.sum(a*b,axis=0)
def phys(a):return fft.ifftn(a,axes=(-3,-2,-1),norm='forward').real
def hat(a):return fft.fftn(a,axes=(-3,-2,-1),norm='forward')
def raw(N):
 u=np.zeros((3,N,N,N),complex)
 for j,ki in enumerate(KS):
  k=np.array(ki);p=np.cross(k,[1,0,0]);p=p if p@p else np.cross(k,[0,1,0]);q=np.cross(k,p)
  z=(X[4*j]*p+X[4*j+1]*q+1j*(X[4*j+2]*p+X[4*j+3]*q))/1000
  u[:,*(k%N)]=z;u[:,*((-k)%N)]=z.conjugate()
 return u
def pad(u,M):
 N=u.shape[-1];assert M>=N and N%2==M%2==0
 if M==N:return u.copy()
 z=np.zeros((3,M,M,M),complex);q=M//2-N//2
 z[:,q:q+N,q:q+N,q:q+N]=fft.fftshift(u,axes=(1,2,3))
 return fft.ifftshift(z,axes=(1,2,3))
def data(uh,M):
 uh=pad(uh,M);kk=fft.fftfreq(M)*M;k=np.stack(np.meshgrid(kk,kk,kk,indexing='ij'));k2=np.sum(k*k,axis=0);inv=np.zeros_like(k2);np.divide(1,k2,out=inv,where=k2>0)
 u=phys(uh);oh=1j*cross(k,uh);o=phys(oh);u2=dot(u,u);r2=dot(o,o);g=dot(u,o);L=cross(u,o);L2=dot(L,L)
 grad=np.empty((3,3,M,M,M));go=np.empty_like(grad)
 for j in range(3):grad[:,j]=phys(1j*k[j]*uh);go[:,j]=phys(1j*k[j]*oh)
 Som=np.einsum('ijxyz,jxyz->ixyz',(grad+grad.swapaxes(0,1))/2,o,optimize=True)
 os=dot(o,Som);alpha=np.divide(os,r2,out=np.zeros_like(r2),where=r2>0)
 src=np.einsum('ijxyz,jixyz->xyz',grad,grad,optimize=True);ph=hat(src)*inv
 gp=np.stack([phys(1j*k[j]*ph) for j in range(3)]);up=dot(u,gp);op=dot(o,gp)
 # exact polynomial / ratio representation for paired rotation: 2g(v·Sω)
 R=2*g*dot(u,Som)-2*alpha*g*g
 Ppar=-2*g*op;Ptr=-2*r2*up-Ppar
 gu2=np.sum(grad*grad,axis=(0,1));go2=np.sum(go*go,axis=(0,1))
 dL2=np.zeros_like(r2);dg2=np.zeros_like(r2);mixL=np.zeros_like(r2);mixg=np.zeros_like(r2);mixeta=np.zeros_like(r2);ograd_e=np.zeros_like(r2)
 for j in range(3):
  a,b=grad[:,j],go[:,j];cx=cross(a,b);mixL+=dot(L,cx);mixg+=dot(a,b)
  dL=cross(a,o)+cross(u,b);dL2+=dot(dL,dL)
  dg=dot(a,o)+dot(u,b);dg2+=dg*dg
  de=dot(u,a);dr2=2*dot(o,b);mixeta+=2*de*dr2;ograd_e+=o[j]*de
 pressure_resid=float(np.max(np.abs(phys(-k2*ph)+src)))
 # independent unprojected Cχ pressure/strain contraction and g² transport
 Cchi_poly=2*dot(L,-cross(gp,o)+cross(u,Som))
 Qg_poly=2*g*(ograd_e-op)
 return dict(M=M,u2=u2,r2=r2,g=g,L2=L2,alpha=alpha,os=os,R=R,Ptr=Ptr,Ppar=Ppar,up=up,gu2=gu2,go2=go2,dL2=dL2,dg2=dg2,mixL=mixL,mixg=mixg,mixeta=mixeta,Cchi_poly=Cchi_poly,Qg_poly=Qg_poly,pressure_resid=pressure_resid,A=float(np.mean(dot(phys(k2*uh),phys(k2*uh)))),P=float(np.mean(os)))
def rates(a,mask):
 b=np.where(mask,a,0)
 return dict(signed=float(np.mean(b)),positive=float(np.mean(np.maximum(b,0))),negative_magnitude=float(np.mean(np.maximum(-b,0))))
def reduce(d,nu,Mp,label,t):
 M=d['M'];u2,r2,g,L2,alpha,os,R,Ptr,Ppar,up=[d[k] for k in ['u2','r2','g','L2','alpha','os','R','Ptr','Ppar','up']]
 E=float(np.mean(u2)/2);Z=float(np.mean(r2));A=d['A'];P=d['P'];H=P-nu*A;d0=nu*Z*Z/(2*E);K=H-d0
 # Mp is exact t0, or sampled record from actual trajectory/readout.
 N=Mp/E;ell=2*nu*nu*N/E;chi=L2-ell*r2;eta=(u2-ell)*r2
 B=chi>0;C=eta>0;CB=C&~B
 Bstock=float(np.mean(np.maximum(chi,0))/N**2);Cstock=float(np.mean(np.maximum(eta,0))/N**2);Pstock=Cstock-Bstock
 Pstock2=float(np.mean(np.minimum(g*g,np.maximum(eta,0)))/N**2)
 deformB=2*alpha*chi;deformg=2*alpha*g*g;deformC=2*(u2-ell)*os
 Dch_mix=-4*nu*d['mixL'];Dch_gradL=-2*nu*d['dL2'];Dch_threshold=2*nu*ell*d['go2']
 Dg_mix=-4*nu*g*d['mixg'];Dg_grad=-2*nu*d['dg2']
 Deta_u=-2*nu*r2*d['gu2'];Deta_o=-2*nu*(u2-ell)*d['go2'];Deta_mixed=-2*nu*d['mixeta']
 Dchi=Dch_mix+Dch_gradL+Dch_threshold;Dg=Dg_mix+Dg_grad;Deta=Deta_u+Deta_o+Deta_mixed
 Qchi=deformB+Ptr-R+Dchi;Qg=deformg+Ppar+R+Dg;Qeta=deformC+Ptr+Ppar+Deta
 # independently evaluate the transverse polynomial form and helicity transport
 Qchip=d['Cchi_poly']-2*ell*os+Dchi;Qgp=d['Qg_poly']+Dg
 def err(a,b):
  return float(np.max(np.abs(a-b))),float(np.max(np.abs(a-b))/max(1.,np.max(np.abs(a)),np.max(np.abs(b))))
 regionB=dict(
   deform_chi=rates(deformB,B),deform_g=rates(deformg,B),deform_eta=rates(deformC,B),
   rotation_transverse=rates(-R,B),rotation_parallel=rates(R,B),
   pressure_transverse=rates(Ptr,B),pressure_parallel=rates(Ppar,B),pressure_total=rates(Ptr+Ppar,B),
   diffusion_chi_mixed=rates(Dch_mix,B),diffusion_chi_gradL=rates(Dch_gradL,B),diffusion_chi_threshold=rates(Dch_threshold,B),diffusion_chi_total=rates(Dchi,B),
   diffusion_g_mixed=rates(Dg_mix,B),diffusion_g_grad=rates(Dg_grad,B),diffusion_g_total=rates(Dg,B),
   diffusion_eta_u=rates(Deta_u,B),diffusion_eta_o=rates(Deta_o,B),diffusion_eta_mixed=rates(Deta_mixed,B),diffusion_eta_total=rates(Deta,B),
   Qchi=rates(Qchi,B),Qg=rates(Qg,B),Qeta=rates(Qeta,B))
 regionCB=dict(deform=rates(deformC,CB),pressure=rates(Ptr+Ppar,CB),diff_u=rates(Deta_u,CB),diff_o=rates(Deta_o,CB),diff_mixed=rates(Deta_mixed,CB),diff_total=rates(Deta,CB),Qeta=rates(Qeta,CB))
 # sample record derivative and normalization; boundary loss not evaluated for nu>0
 record=(abs(Mp-E*Z)<=1e-8*Mp and K>0)
 rho=2*K/Z if record else 0
 gamma=nu*Z/E
 ellprime=ell*(rho+2*gamma)
 thetas={}
 for th in [0.,.5,1.]:
  stock=(1-th)*Bstock+th*Cstock
  interior=((1-th)*regionB['Qchi']['signed']+th*(regionB['Qeta']['signed']+regionCB['Qeta']['signed']))/N**2
  normal=2*(rho+gamma)*stock
  cutoff=ellprime*((1-th)*np.mean(np.where(B,r2,0))+th*np.mean(np.where(C,r2,0)))/N**2
  thetas[str(th)]=dict(stock=stock,interior=interior,normalization=normal,cutoff=cutoff,net_before_boundary=interior-normal-cutoff)
 return dict(label=label,t=t,nu=nu,M=M,E=E,Z=Z,A=A,P=P,H=H,K=K,Mp=Mp,N=N,ell=ell,record_sample=record,S_B=Bstock,S_parallel=Pstock,S_C=Cstock,B_volume=float(np.mean(B)),CB_volume=float(np.mean(CB)),C_volume=float(np.mean(C)),B_enstrophy_fraction=float(np.mean(np.where(B,r2,0))/Z),CB_enstrophy_fraction=float(np.mean(np.where(CB,r2,0))/Z),region_B=regionB,region_CminusB=regionCB,thetas=thetas,residuals=dict(eta_identity=err(eta,chi+g*g),Pstock_identity=abs(Pstock-Pstock2),Qchi_polynomial=err(Qchi,Qchip),Qg_polynomial=err(Qg,Qgp),Qeta_sum=err(Qeta,Qchi+Qg),diffusion_sum=err(Deta,Dchi+Dg),rotation_sum=float(np.max(np.abs(-R+R))),B_subset_C_violations=int(np.count_nonzero(B&~C)),poisson=d['pressure_resid']))
def snapshot(path,M,label):
 z=np.load(path,allow_pickle=False);n=int(z['n']);t=float(z['t']);nu=float(z['nu']);u=hat(fft.irfftn(z['u'],s=(n,n,n),axes=(-3,-2,-1),norm='forward'))
 csvpath=path.replace('_accepted.npz','.csv')
 with open(csvpath) as f: rows=[r for r in csv.DictReader(f) if float(r['t'])<=t+1e-12 and r['gate_pass'].lower()=='true']
 Mp=max(float(r['E'])*float(r['Z']) for r in rows)
 d=data(u,M);result=reduce(d,nu,Mp,label,t)
 result['source']=os.path.basename(path);result['source_sha256']=hashlib.sha256(open(path,'rb').read()).hexdigest();result['record_basis']='max of archived accepted samples only; no continuous maximum certified'
 last=rows[-1];assert abs(result['E']-float(last['E']))<1e-8 and abs(result['Z']-float(last['Z']))<1e-7
 return result
if __name__=='__main__':
 for M in [64,96,128]:
  d=data(raw(8),M)
  for nu in [0.,67/116700,.05]:
   print(json.dumps(reduce(d,nu,221*966,'INITIAL',0.),separators=(',',':')),flush=True)
 for file,label in [('rank3_32half_accepted.npz','NS_low'),('rank3_48_accepted.npz','NS_low'),('rank3_visc48_accepted.npz','NS_.05')]:
  path=os.path.join(sys.argv[1],file)
  for M in [96,128]:
   print(json.dumps(snapshot(path,M,label),separators=(',',':')),flush=True)
