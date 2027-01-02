"""Reconstruct original binary64 supplied modes with exact rational Leray projection.
Generate a numerical trial, then quantize Hermite endpoint potentials, not claim
float trial is exact. NTT verifier computes the actual corrected polynomial residual."""
import numpy as np,sys,json,hashlib
from scipy import fft
from fractions import Fraction as F
from pathlib import Path
K=int(sys.argv[1]) if len(sys.argv)>1 else 15;B=int(sys.argv[2]) if len(sys.argv)>2 else 24;D=1<<B;T=4;N=1
while N<4*K+1:N*=2
h=F(sys.argv[3]) if len(sys.argv)>3 else F(1,400);nu=F(1,10000)
src=Path('opt09.npz');z=np.load(src);raw=z['modes'];vals=z['a'];u=np.zeros((3,2*K+1,2*K+1,2*K+1),complex)
# Original array is a supplied real-FFT half spectrum. At kz=0 there
# can be tiny binary64 conjugacy discrepancies. Reconstruct the exact
# real Fourier polynomial by symmetric averaging, matching the real part
# interpretation. Record every adjustment; no silently discarded data.
rawdict={tuple(map(int,kv)):v.copy() for kv,v in zip(raw.T,vals.T)}
pairs=set()
for kx,v in rawdict.items():
 if np.any(v):pairs.add(kx);pairs.add(tuple(-x for x in kx))
orig={};sym_error=F(0);sym_pairs=0
for kk in pairs:
 if max(map(abs,kk))>K:raise ValueError("input cutoff would discard nonzero supplied mode")
 opp=tuple(-x for x in kk);a0=rawdict.get(kk);b0=rawdict.get(opp)
 if a0 is None:a0=b0.conj()
 af=[(F.from_float(float(w.real)),F.from_float(float(w.imag))) for w in a0]
 if b0 is not None:
  bf=[(F.from_float(float(w.real)),-F.from_float(float(w.imag))) for w in b0]
  av=[((ar+br)/2,(ai+bi)/2) for (ar,ai),(br,bi) in zip(af,bf)]
  delta=sum(abs(ar-cr)+abs(ai-ci) for (ar,ai),(cr,ci) in zip(af,av))
  sym_error+=delta;sym_pairs+=delta!=0;af=av
 orig[kk]=af
 u[(slice(None),)+tuple(x+K for x in kk)]=np.array([complex(float(ar),float(ai)) for ar,ai in af])
assert not any(k==(0,0,0) for k in orig)
k=np.array(np.broadcast_arrays(np.arange(-K,K+1)[:,None,None],np.arange(-K,K+1)[None,:,None],np.arange(-K,K+1)[None,None,:]));q=np.sum(k*k,axis=0)
kf=np.array(np.broadcast_arrays(*[np.rint(fft.fftfreq(N)*N).reshape([1]*j+[-1]+[1]*(2-j)) for j in range(3)]));qf=np.sum(kf*kf,0);idx=np.ix_(*[np.arange(-K,K+1)%N]*3)
def project(a,k,q):
 d=np.divide(np.sum(k*a,0),q,out=np.zeros(q.shape,complex),where=q>0)
 return a-k*d
u=project(u,k,q)
def phys(v):
 a=np.zeros((3,N,N,N),complex);a[(slice(None),)+idx]=v
 return fft.ifftn(a,axes=(1,2,3),norm='forward',workers=1).real
def rhs(v):
 w=1j*np.cross(k,v,axisa=0,axisb=0,axisc=0)
 f=fft.fftn(np.cross(phys(v),phys(w),axisa=0,axisb=0,axisc=0),axes=(1,2,3),norm='forward',workers=1)
 return project(f,kf,qf)[(slice(None),)+idx]-float(nu)*q*v
def quant(v):
 # potentials rounded (numerical nearest not relied on); enforce integer Hermitian v=i k×A.
 A=np.divide(1j*np.cross(k,v,axisa=0,axisb=0,axisc=0),q,out=np.zeros_like(v),where=q>0)
 re=np.rint(D*A.real).astype(np.int64);im=np.rint(D*A.imag).astype(np.int64)
 # exact conjugate symmetry enforced by choosing upper half of lexicographic k
 for x in range(-K,K+1):
  for y in range(-K,K+1):
   for zz in range(-K,K+1):
    if (x,y,zz)<(0,0,0):re[:,x+K,y+K,zz+K]=re[:,-x+K,-y+K,-zz+K];im[:,x+K,y+K,zz+K]=-im[:,-x+K,-y+K,-zz+K]
 # i k×(re+i im), exact integer operations
 ur=-np.cross(k,im,axisa=0,axisb=0,axisc=0);ui=np.cross(k,re,axisa=0,axisb=0,axisc=0)
 return np.stack((ur,ui),axis=-1).transpose(1,2,3,0,4)
f0=rhs(u);v2=u+float(h)/2*f0;f2=rhs(v2);v3=u+float(h)/2*f2;f3=rhs(v3);v4=u+float(h)*f3;f4=rhs(v4)
ub=u+float(h)/6*(f0+2*f2+2*f3+f4);f1=rhs(ub)
a=quant(u);b=quant(ub);d0=quant(float(h)*f0);d1=quant(float(h)*f1)
coeff=np.stack([a,d0,3*(b-a)-2*d0-d1,2*(a-b)+d0+d1])
# Rigorous bound to the exact Leray projection of the supplied IEEE binary rationals.
lam=int(sys.argv[4]) if len(sys.argv)>4 else 8
err=F(0);errH3sq=F(0);errWsq=F(0);initial_E=F(0)
for kv,v in orig.items():
 qv=sum(x*x for x in kv)
 if not qv: raise ValueError("zero mean needed")
 vr=[x[0] for x in v];vi=[x[1] for x in v]
 pr=sum(kv[j]*vr[j] for j in range(3));pi=sum(kv[j]*vi[j] for j in range(3))
 i=tuple(x+K for x in kv)
 for j in range(3):
  real=vr[j]-F(kv[j],qv)*pr; imag=vi[j]-F(kv[j],qv)*pi
  err+=(abs(F(int(a[i+(j,0)]),D)-real)+abs(F(int(a[i+(j,1)]),D)-imag))/max(map(abs,kv))
  errH3sq+=qv**3*((F(int(a[i+(j,0)]),D)-real)**2+(F(int(a[i+(j,1)]),D)-imag)**2)
  errWsq+=(qv**3+lam**6)*((F(int(a[i+(j,0)]),D)-real)**2+(F(int(a[i+(j,1)]),D)-imag)**2)
  initial_E+=(real*real+imag*imag)/2
# Quantization can only introduce coefficients where original support is nonzero.
for kv in np.argwhere(np.any(a!=0,axis=(3,4))):
 assert tuple(int(x-K) for x in kv) in orig
with open('k5_input.bin','wb') as f:
 np.array([K,T,B,N],dtype='<i4').tofile(f);coeff.astype('<i8').tofile(f)
# Round upward to a concise dyadic rational before passing to audit, not a decimal decision.
s=1<<70;upper=F((err.numerator*s+err.denominator-1)//err.denominator,s)
hs=1<<60;hh=(errH3sq.numerator*hs*hs+errH3sq.denominator-1)//errH3sq.denominator
from math import isqrt
root=isqrt(hh);H3upper=F(root+(root*root<hh),hs)
ww=(errWsq.numerator*hs*hs+errWsq.denominator-1)//errWsq.denominator
wroot=isqrt(ww);Wupper=F(wroot+(wroot*wroot<ww),hs)
out=dict(lambda_=lam,initial_W_error_upper=str(Wupper),initial_W_display=float(Wupper),initial_H3_error_upper=str(H3upper),initial_H3_display=float(H3upper),K=K,B=B,nu=str(nu),h=str(h),source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),source_modes=len(orig),source_symmetrized_pairs=sym_pairs,source_symmetry_L1_adjustment_display=float(sym_error),source_convention='exact Hermitian average of supplied real-FFT half spectrum; exact Leray projection',initial_xminus1_error_upper=str(upper),initial_error_display=float(upper),projected_initial_E_display=float(initial_E),reconstruction='exact dyadic Hermite endpoints and scaled slopes; not a claim FFT trial exact')
json.dump(out,open('k5_input.json','w'),indent=2);print(out)
