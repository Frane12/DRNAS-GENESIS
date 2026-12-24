"""Full retained Fourier-polynomial mixed viscosity audit, without diagnostic cutoff.
Padding n>4 native cut includes ALL quadratic output modes and makes quartic domain
integrals exact in Fourier algebra (evaluated floating point). Streams symmetric tensors.
Uses two independent forms of mixed heat contribution (product-rule and heat tangent).
"""
import argparse,json,os,hashlib,time,gc
from pathlib import Path
import numpy as np
from scipy import fft
def ks(n):
 f=fft.fftfreq(n,1/n).round();r=fft.rfftfreq(n,1/n).round();return [f[:,None,None],f[None,:,None],r[None,None,:]]
def mean(a):return float(np.mean(a,dtype='d'))
def spec_inner(a,b,n,fac=1):
 w=np.ones(n//2+1);w[1:-1]=2
 return float(np.sum(w[None,None,:]*fac*(a.conj()*b).real,dtype='d'))
def run(path,cut_override=None,n_override=None):
 a=np.load(path);m=int(a['n']);cut0=int(a['cut']);cut=cut0 if cut_override is None else int(cut_override);nu=float(a['nu']);t=float(a['t']);assert cut<=cut0
 old=(a['half'] if 'half' in a else a['u'][:,:,:,:m//2+1]);q0=sum(x*x for x in ks(m))
 Zfull=sum(spec_inner(u,u,m,q0) for u in old);Dfull=nu*sum(spec_inner(u,u,m,q0*q0) for u in old);Efull=.5*sum(spec_inner(u,u,m) for u in old)
 n=int(n_override) if n_override else fft.next_fast_len(4*cut+2);n+=n%2;assert n>4*cut
 k=ks(n);q=sum(x*x for x in k);invq=np.divide(1,q,out=np.zeros_like(q),where=q>0)
 U=np.zeros((3,n,n,n//2+1),complex)
 if n>=m:
  ix=fft.fftfreq(m,1/m).round().astype(int)%n
  U[np.ix_(np.arange(3),ix,ix,np.arange(m//2+1))]=old
 else:
  ix=fft.fftfreq(n,1/n).round().astype(int)%m;z=np.minimum(np.arange(n//2+1),m//2)
  U=np.stack([u[np.ix_(ix,ix,z)] for u in old])
 U*=q<=cut**2;del old,a
 div=sum(kj*uj for kj,uj in zip(k,U));divmax=float(np.max(abs(div)));div*=invq
 for i in range(3):U[i]-=k[i]*div
 del div;gc.collect()
 Z=sum(spec_inner(u,u,n,q) for u in U);D=nu*sum(spec_inner(u,u,n,q*q) for u in U);E=.5*sum(spec_inner(u,u,n) for u in U)
 iv=lambda x:fft.irfftn(x,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=3)
 fw=lambda x:fft.rfftn(x,axes=(-3,-2,-1),norm='forward',workers=3)
 S={};LS={};Q=np.zeros((n,n,n),float);GL=np.zeros_like(Q)
 pairs=[(i,j) for i in range(3) for j in range(i,3)]
 for i,j in pairs:
  # Calculate G_ij, G_ji and their Laplacians from the same full projected field.
  x=iv(1j*k[j]*U[i]);lx=iv(-1j*q*k[j]*U[i])
  if i==j:
   Q+=x*x;GL+=x*lx;S[i,j]=x;LS[i,j]=lx
  else:
   y=iv(1j*k[i]*U[j]);ly=iv(-1j*q*k[i]*U[j])
   Q+=2*x*y;GL+=x*ly+y*lx
   x+=y;x*=.5;lx+=ly;lx*=.5;S[i,j]=x;LS[i,j]=lx;del y,ly
  del x,lx
 del U;gc.collect()
 for i,j in pairs:
  if i!=j:S[j,i]=S[i,j];LS[j,i]=LS[i,j]
 ss=np.zeros_like(Q)
 for i,j in pairs:ss+=(1 if i==j else 2)*S[i,j]**2
 g=2*(ss-Q);V4=mean(g*g);W4=mean(ss*ss)/4;Q2=mean(Q*Q);qmean=mean(Q);Qh=fw(Q);Qh[0,0,0]=0
 gradq=spec_inner(Qh,Qh,n,q);gradK=2/3*gradq
 # Hodge pressure K0, strain A0 and all cross gradients on actual full quadratic modes.
 F0=gradA=crossgrad=gradB=Alap=Klap=0.;TstarAhat=np.zeros_like(Qh);normK=0.;meanBsq=0.
 for i,j in pairs:
  fac=1 if i==j else 2
  Aij=sum(S[i,l]*S[l,j] for l in range(3))
  if i==j:Aij-=ss/3
  Ah=fw(Aij)
  symb=-k[i]*k[j]*invq+(1/3 if i==j else 0)
  Kh=symb*Qh;Kh[0,0,0]=0
  Bh=Ah+Kh
  F0+=.5*fac*spec_inner(Bh,Bh,n);gradB+=fac*spec_inner(Bh,Bh,n,q)
  normK+=fac*spec_inner(Kh,Kh,n);gradA+=fac*spec_inner(Ah,Ah,n,q);crossgrad+=fac*spec_inner(Ah,Kh,n,q)
  meanBsq+=fac*abs(Bh[0,0,0])**2
  TstarAhat+=fac*symb*Ah
  anti=sum(S[i,l]*LS[l,j]+LS[i,l]*S[l,j] for l in range(3))
  # A0, K0 are tracefree, so no trace term needed in the anticommutator pairing.
  Alap+=fac*mean(Aij*anti);Klap+=fac*mean(iv(Kh)*anti)
  del Aij,Ah,Kh,Bh,anti,symb
 del S,LS,ss,g;gc.collect()
 TstarAhat[0,0,0]=0;bA=iv(TstarAhat);Q0=Q-qmean
 qh_pair=-.5*gradq-mean(Q0*GL)
 bAh_pair=-.5*spec_inner(TstarAhat,Qh,n,q)-mean(bA*GL)
 AS_pair=-.5*gradA-.5*Alap
 KS_pair=-.5*crossgrad-.5*Klap
 m_pressure=-2*nu*((2/3)*qh_pair+bAh_pair);m_strain=-2*nu*(AS_pair+KS_pair);mvisc=m_pressure+m_strain;d=nu*gradB
 # Second independent heat tangent identity with q_t^ν=2ν tr(GΔG) and A_t^ν=ν{S,ΔS}^0.
 heat_tangent=nu*(2*mean((bA+(2/3)*Q0)*GL)+Alap+Klap)
 remain=.75*d-mvisc
 terms=dict(pure_strain=nu*(.75*gradA+2*AS_pair),pure_pressure=nu*(.75*gradK+4/3*qh_pair),cross_gradient=1.5*nu*crossgrad,cross_pressure=2*nu*bAh_pair,cross_strain=2*nu*KS_pair)
 pressure_Pprime=4*F0-Q2-V4/12
 data=dict(path=str(path),native_n=m,native_cut=cut0,diagnostic_cut=cut,grid=n,t=t,nu=nu,divmax_before_projection=divmax,E=E,Z=Z,D=D,Efull=Efull,Zfull=Zfull,Dfull=Dfull,Dretained=D/Dfull,Zretained=Z/Zfull,F0=F0,F0_mean_part=.5*meanBsq,Qp=Q2/3,q2=Q2,V4=V4,strain_fourth=W4,pressure_Pprime=pressure_Pprime,gradient_K0_norm2=gradK,gradient_A0_norm2=gradA,gradient_K0_A0_cross=crossgrad,gradient_B0_norm2=gradB,gradient_identity_residual=gradB-gradK-gradA-2*crossgrad,pressure_norm_identity_residual=normK-2/3*Q2,visc_d=d,mixed_visc_pressure=m_pressure,mixed_visc_strain=m_strain,mixed_visc_pair=mvisc,visc_heat_tangent=heat_tangent,visc_heat_residual=heat_tangent-(-d+mvisc),remaining_visc_after_quarter=remain,remaining_visc_terms=terms,remaining_visc_residual=remain-sum(terms.values()),q_mean=qmean)
 for key,scale in [('gradient_identity_residual',gradB),('pressure_norm_identity_residual',normK),('visc_heat_residual',max(abs(d),abs(mvisc))),('remaining_visc_residual',max(abs(d),abs(mvisc)))]:
  assert abs(data[key])<1e-8*max(1.,scale),(key,data[key],scale)
 return data
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('path');p.add_argument('--cut',type=int);p.add_argument('--grid',type=int);p.add_argument('--out');a=p.parse_args();d=run(a.path,a.cut,a.grid)
 if a.out:
  out=Path(a.out);tmp=out.with_suffix('.tmp');tmp.write_text(json.dumps(d,indent=2));os.replace(tmp,out)
 print(json.dumps({k:d[k] for k in ('path','t','grid','Dretained','F0','gradient_B0_norm2','mixed_visc_pair','remaining_visc_after_quarter','visc_heat_residual')},indent=2),flush=True)
