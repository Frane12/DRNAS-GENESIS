"""Archive-only energy transfers, RAW08 fixed cuts; T3 means, snapshot derivatives only."""
import numpy as np, scipy.fft as ft, zipfile, io, json, hashlib, sys
from pathlib import Path
nu=.015; rho=1/16; d=31/32; edges=[0,4,8,16,np.inf]; Ks=[8,16,32]
def audit(path):
 p=Path(path); z=zipfile.ZipFile(p); assert z.testzip() is None; buf=z.read('fourier-checkpoints.npz'); f=np.load(io.BytesIO(buf)); out=[]
 for name in f.files:
  U=f[name]; n=U.shape[1]; k=ft.fftfreq(n,1/n); kk=[k[:,None,None],k[None,:,None],k[None,None,:]]; k2=sum(x*x for x in kk); mag=np.sqrt(k2); masks=[(mag>=a)&(mag<b) for a,b in zip(edges[:-1],edges[1:])]; vol=n**3
  scale=1 # archive stores normalized Fourier coefficients
  inv=lambda a:ft.ifftn(a,axes=(-3,-2,-1),workers=2).real*vol
  fft=lambda a:ft.fftn(a,axes=(-3,-2,-1),workers=2)/vol
  u=inv(U); modal=np.sum(abs(U)**2,axis=0); E=float(.5*modal.sum()); Y=float((k2*modal).sum()); div=sum(kk[j]*U[j] for j in range(3)); divrel=float(np.linalg.norm(div.ravel())/np.sqrt(Y));
  T=np.zeros((len(masks),len(masks))); total=np.zeros_like(U)
  for j,m in enumerate(masks):
   Nj=np.zeros_like(U)
   for c in range(3):
    a=np.zeros_like(u[0]);
    for l in range(3): a+=u[l]*inv(1j*kk[l]*U[c]*m)
    Nj[c]=-fft(a)
   total+=Nj
   work=np.real(np.sum(np.conj(U)*Nj,axis=0))
   T[:,j]=[work[m2].sum() for m2 in masks]
   del Nj,a,work
  N=np.zeros_like(U)
  for c in range(3):
   for l in range(3): N[c]-=1j*kk[l]*fft(u[c]*u[l])
  work=np.real(np.sum(np.conj(U)*N,axis=0)); support=modal>modal.max()*1e-28
  rhs_diff=float(np.linalg.norm((N-total)[:,support].ravel())/max(np.linalg.norm(N[:,support].ravel()),1e-300));
  Eband=[float(.5*modal[m].sum()) for m in masks]; Yband=[float((k2*modal)[m].sum()) for m in masks]; Jband=[float(work[m].sum()) for m in masks]; cuts=[]
  for K in Ks:
   b=(mag>=K/2); W=np.clip((k2-K*K)/(3*K*K),0,1); B=float(.5*modal[b].sum()); F=float(.5*(W*modal).sum()); DB=float((k2*modal)[b].sum()); DF=float((k2*modal*W).sum()); JB=float(work[b].sum()); JF=float((work*W).sum()); Z=F-rho*B; P=JF-rho*JB-nu*(DF-rho*DB)+d*nu*K*K*Z
   C=JF-rho*JB-nu*(DF-(F/B)*DB) if B else None
   x=k2/(K*K); q=F/B if B else 0.; V=float((modal*b*(W-q)**2).sum()/(2*B)) if B else 0.
   R=float((modal*b*(rho*np.maximum(1-x,0)+(1-rho)*np.maximum(x-4,0))).sum()/(2*B)) if B else 0.
   lamstar=(2+6*rho)*nu*K*K; Jg=JF-rho*JB; nonlinear_damp=6*nu*K*K*Z*Z/B if B else 0.
   var_damp=6*nu*K*K*B*V; shelf_damp=2*nu*K*K*B*R
   shelf_defect=abs(P-(Jg-(lamstar-d*nu*K*K)*Z-nonlinear_damp-var_damp-shelf_damp))
   cuts.append(dict(K=K,B=B,F=F,q=F/B if B else None,JB=JB,JF=JF,DB=DB,DF=DF,Z=Z,P=P,C=C,P_le_C=bool(P<=C+1e-11) if B and Z>0 else None,critical=K*B/nu**2,V=V,R=R,nonlinear_damp=nonlinear_damp,var_damp=var_damp,shelf_damp=shelf_damp,shelf_defect=shelf_defect,Jg=Jg))
  row=dict(name=name,n=n,E=E,Y=Y,scale=scale,divrel=divrel,transfer=T.tolist(),Eband=Eband,Yband=Yband,Jband=Jband,max_antisym=float(np.max(abs(T+T.T))),max_row_defect=float(np.max(abs(T.sum(1)-Jband))),sum_work=float(work.sum()),rhs_relative_support=rhs_diff,cut=cuts)
  out.append(row); print(n,name,'E,Y',E,Y,'anti',row['max_antisym'],'row',row['max_row_defect'],'P',[(c['K'],c['q'],c['P']) for c in cuts],flush=True)
 return dict(path=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),npz_sha256=hashlib.sha256(buf).hexdigest(),rows=out)
if __name__=='__main__':
 out=[audit(x) for x in sys.argv[1:]]; Path(__file__).with_name('checkpoint_energy_transfer_results.json').write_text(json.dumps(dict(scope='Archive-only snapshots, no temporal window or R3 certificate; T3 means',edges=['0','4','8','16','inf'],nu=nu,rho=rho,d=d,archives=out),indent=2)+'\n')
