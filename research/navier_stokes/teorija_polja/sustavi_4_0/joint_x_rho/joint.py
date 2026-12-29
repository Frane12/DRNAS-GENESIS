#!/usr/bin/env python3
"""Read three actual record Fourier fields and dense native-time reverse-action ledgers."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
from scipy import fft
from scipy.integrate import simpson
VOLUME=(2*np.pi)**3
def grid(n):
 a=fft.fftfreq(n,1/n);b=fft.rfftfreq(n,1/n)
 k=np.array(np.broadcast_arrays(a[:,None,None],a[None,:,None],b[None,None,:]))
 l=np.sum(k*k,axis=0);m=(np.max(abs(k),axis=0)<n/3)&(l>0);wt=np.full(l.shape,2.);wt[:,:,0]=1;wt[:,:,-1]=1
 return k,l,m,wt
def inner(a,b,w):return float(np.sum(w*np.sum((a.conj()*b).real,axis=0)))
def norm2(a,w):return inner(a,a,w)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load_npz(base):
 F=np.load(str(base)+'_fields.npz'); h=np.load(str(base)+'_history.npz')
 n=int(F['n']);nu=float(F['nu']);ids=F['state_index'].astype(int);t=h['t']; hist=h['hist']; us=F['u']
 assert len(ids)==3 and np.max(np.abs(F['times']-t[ids]))<1e-12
 return n,nu,t,ids,us,hist[:,3].sum(1),[sha(str(base)+'_fields.npz'),sha(str(base)+'_history.npz')]
def load_cxx(base):
 base=Path(base);p=dict(s.split('=',1) for s in (base/'parameters.txt').read_text().splitlines() if '=' in s);n=int(p['N']);K=int(p['K']);nu=float(p['nu'])
 h=np.genfromtxt(base/'history.csv',delimiter=',',names=True);rec=np.genfromtxt(base/'records.csv',delimiter=',',names=True);ids=rec['k'].astype(int)
 def u(path):
  a=np.fromfile(path,dtype='<c16').reshape(2*K+1,2*K+1,K+1,4)
  U=np.zeros((3,n,n,n//2+1),complex);q=np.arange(-K,K+1)%n;ix=np.ix_(q,q,np.arange(K+1))
  for i,j in enumerate((2,1,0)):U[i][ix]=a[:,:,:,j] # [kz,ky,kx], vector order z,y,x
  return U
 files=[base/f'record_{i}.f64' for i in range(3)]
 return n,nu,h['t'],ids,np.array([u(p) for p in files]),h['R2'],[sha(p) for p in files+[base/'history.csv',base/'records.csv']]
def calc(label,input):
 n,nu,t,ids,F,R2,hsh=input;k,l,mask,wt=grid(n);rad=np.sqrt(l);a,x,y=F; s,m,b=map(int,ids);D=t[m]-t[s];H=t[b]-t[m]
 assert np.all(np.diff(t)>0)
 def mass(z):return np.sum(abs(z)**2,axis=0)
 def proj(g):return (g-k*np.sum(k*g,axis=0)/np.where(l,l,1))*mask
 def fft3(v):return fft.rfftn(v,axes=(-3,-2,-1),norm='forward',workers=1)
 def inv(v):return fft.irfftn(v,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=1)
 def cross(a,b):return np.cross(a,b,axisa=0,axisb=0,axisc=0)
 N=proj(fft3(cross(inv(y),inv(1j*cross(k,y)))));R=N-2*nu*l*y;v=N-nu*l*y
 def C(x,y,h):
  lam=nu*l;p=np.exp(-lam*h);w=np.divide(2*lam,-np.expm1(-2*lam*h),out=np.ones_like(lam)/h,where=l>0);d=x-p*y
  return w*mass(d),-p*w*d
 Csm,_=C(a,x,D);Cmt,r_m=C(x,y,H);Cst,r_s=C(a,y,D+H)
 Jdiff=Csm+Cmt-Cst
 lam=nu*l; den=-np.expm1(-2*lam*(D+H));ac=np.divide(np.exp(-lam*D)*(-np.expm1(-2*lam*H)),den,out=np.ones_like(lam)*H/(D+H),where=l>0);bc=np.divide(np.exp(-lam*H)*(-np.expm1(-2*lam*D)),den,out=np.ones_like(lam)*D/(D+H),where=l>0)
 fac=np.divide(lam,np.tanh(lam*D),out=np.ones_like(lam)/D,where=l>0)+np.divide(lam,np.tanh(lam*H),out=np.ones_like(lam)/H,where=l>0);J=fac*mass(x-ac*a-bc*y)
 assert abs(np.sum(wt*(J-Jdiff)))<1e-10
 dJ=mass(R-r_s)-mass(R-r_m);dr=r_m-r_s
 ad=-4*nu*l*np.sum((y.conj()*dr).real,axis=0);ref=mass(r_s)-mass(r_m)
 assert np.max(abs(dJ-(2*np.sum((N.conj()*dr).real,axis=0)+ad+ref)))<1e-10
 A1=float(np.trapezoid(R2[s:m+1],t[s:m+1]));A2=float(np.trapezoid(R2[m:b+1],t[m:b+1]));A=A1+A2
 A_sim=float(simpson(R2[s:b+1],x=t[s:b+1]));Aprime=norm2(R,wt)
 assert abs(Aprime-R2[b])<1e-10
 Zs,Zm,Zb=[float(np.sum(wt*l*mass(z))) for z in F]; e0=A1/(nu*Zs); e1=A2/(nu*Zm);delta=A/(nu*Zm)
 def normalized(volume):
  z=Zm*volume; aA=A*volume; Hscaled=z*z*H/nu**3;kref=z/nu**2;Lambda=kref*(delta/Hscaled**3)**.2;w=nu*z*H
  weights=np.minimum(1,l/Lambda**2);dsq=float(np.sum(wt*weights*mass(x)))*volume
  low=float(np.sum(wt*weights*mass(x)*(l<Lambda**2)))*volume;f=low/dsq
  X2=delta/w*dsq; rate=(1-.4*f)*Aprime/A+(-1+1.2*f)/H
  return dict(volume=volume,Zm=z,Hscaled=Hscaled,Lambda=Lambda,X2=X2,low_fraction=f,X2_derivative=X2*rate,dlog_X2=rate,D2=dsq,threshold_lambda=delta*(1+np.log(1/delta)),slow_cutoff_available=False if delta>=np.e else None)
 norms={'mean':normalized(1),'integral':normalized(VOLUME)}
 # Independently form all four actual quadratic donor contributions in advection form.
 Kcut=4.;L=y*(rad<=Kcut);Hi=y-L
 pa=[inv(L),inv(Hi)]
 grad=[np.array([[inv(1j*k[j]*z[i]) for j in range(3)] for i in range(3)]) for z in (L,Hi)]
 Ns={}
 for ia,sa in enumerate(('L','H')):
  for ib,sb in enumerate(('L','H')):
   adv=-np.einsum('j...,ij...->i...',pa[ia],grad[ib])
   Ns[sa+sb]=proj(fft3(adv))
 Nerr=norm2(sum(Ns.values())-N,wt)**.5
 assert Nerr<1e-9
 def receiver(name,P):
  w=wt*P; Jm=float(np.sum(w*J)); Jp=float(np.sum(w*dJ));rho=Jm/A;rho_p=(Jp-rho*Aprime)/A
  X2=norms['integral']['X2'];dX=norms['integral']['X2_derivative']
  terms={g:2*inner(v,dr,w) for g,v in Ns.items()};terms['visc']=float(np.sum(w*ad));terms['optimal_reference']=float(np.sum(w*ref))
  pr={g:inner(y,v,w*l) for g,v in Ns.items()};pr['visc']=-nu*norm2(y,w*l*l)
  dy=Jm/A*X2; dp=rho_p*X2+rho*dX
  ep=1e-5
  cplus=C(x,y+ep*v,H+ep)[0]-C(a,y+ep*v,D+H+ep)[0]
  cminus=C(x,y-ep*v,H-ep)[0]-C(a,y-ep*v,D+H-ep)[0]
  fd=float(np.sum(w*(cplus-cminus))/(2*ep))
  return dict(band=name,J=Jm,rho=rho,Jprime=Jp,rhoprime=rho_p,product=dy,product_derivative=dp,reference_derivative_finite_diff=fd,derivative_check=fd-Jp,donor_Jprime=terms,donor_Jprime_error=sum(terms.values())-Jp,instantaneous_enstrophy_half_sources=pr)
 bands=[receiver('all',mask)]
 for lo,hi in [(0,1),(1,2),(2,4),(4,8),(8,16),(16,1000),(1,8),(2,8)]:
  bands.append(receiver(f'{lo}<|k|<={hi}',mask&(rad>lo)&(rad<=hi)))
 result=dict(label=label,N=n,nu=nu,times=t[ids].tolist(),enstrophy=[Zs,Zm,Zb],A=A,A_simpson=A_sim,A1=A1,A2=A2,delta=delta,e0=e0,e1=e1,A_prime=Aprime,C=float(np.sum(wt*Cst)),J_all=float(np.sum(wt*J)),J_identity=float(np.sum(wt*(J-Jdiff))),N_independent_error=Nerr,normalized=norms,bands=bands,sha256=hsh,scope='finite periodic Galerkin pair; slow R3 lemma not applicable',D3_new_debit=False)
 # X as a function of actual right time after the middle, no interpolation of missing full receiver field.
 Avals=np.r_[0,np.cumsum(np.diff(t[s:b+1])*(R2[s:b]+R2[s+1:b+1])/2)]
 curve=[]
 for i in np.linspace(m+1,b,8,dtype=int):
  Ht=t[i]-t[m];delta_t=Avals[i-s]/(nu*Zm);kref=Zm*VOLUME/nu**2;HH=(Zm*VOLUME)**2*Ht/nu**3;Lamb=kref*(delta_t/HH**3)**.2;D2=float(np.sum(wt*np.minimum(1,l/Lamb**2)*mass(x)))*VOLUME
  X2=delta_t/(nu*Zm*VOLUME*Ht)*D2
  curve.append(dict(t=float(t[i]),delta=float(delta_t),Lambda=float(Lamb),X2=float(X2)))
 result['X2_native_samples']=curve
 return result
def main():
 all=[]
 for v in sys.argv[1:]:
  if v.endswith('.npz'):raise SystemExit('Pass NPZ base without suffix.')
  p=Path(v)
  if p.is_dir():source=load_cxx(p);label=p.name
  else:source=load_npz(p);label=p.name
  all.append(calc(label,source)); print(label,all[-1]['delta'],all[-1]['normalized'],file=sys.stderr,flush=True)
 print(json.dumps(all,indent=2))
if __name__=='__main__':main()
