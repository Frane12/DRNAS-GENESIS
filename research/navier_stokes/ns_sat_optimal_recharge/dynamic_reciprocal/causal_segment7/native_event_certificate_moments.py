"""Exact outward integer moments of actual native IEEE-754 checkpoint coefficients.
No numerical FFT, no inferred spectral-tail error. Rigorous norm bounds for the exact
real solenoidal projection of stored dyadics, then a short constant-center restart.
Does NOT certify original pre-checkpoint velocity or particle history.
"""
from fractions import Fraction as F
from math import comb,factorial
import numpy as np
from pathlib import Path
import argparse,hashlib,json
SCALE=2**44
def expu(x,n=16):
 assert 0<=x<=1
 s=sum((x**j/F(factorial(j)) for j in range(n+1)),F(0))
 return s+x**(n+1)/F(factorial(n+1))/(1-x/F(n+2))
def moment_bins(u):
 assert u.dtype==np.complex128 and u.ndim==4 and u.shape[0]==3 and u.shape[1]==u.shape[2]==u.shape[3]
 n=u.shape[1];assert np.isfinite(u).all()
 k=np.rint(np.fft.fftfreq(n)*n).astype(np.int64)
 assert tuple(k)==tuple(range(n//2))+tuple(range(-n//2,0))  # input even grids
 rmax=3*(n//2);bins=[0]*(rmax+1);count=0
 # Coefficient magnitude <= sum of real/imag component magnitudes.
 # Scaling by exact power of 2 raises exponent without loss; ceiling stays below 2^53.
 y,z=np.meshgrid(abs(k),abs(k),indexing='ij')
 rflat=(y+z).ravel()
 for c in range(3):
  for i in range(n):
   rr=rflat+abs(k[i])
   for v in (u[c,i].real.ravel(),u[c,i].imag.ravel()):
    assert np.max(abs(v))<=32
    a=np.ldexp(abs(v),44);assert (a<2**53).all()
    qa=np.ceil(a).astype(np.int64)
    assert (qa>=0).all()
    for j in range(0,len(rr),8192):
     qv=qa[j:j+8192];rv=rr[j:j+8192]
     assert int(qv.max(initial=0))*len(qv)<2**63
     acc=np.zeros(rmax+1,dtype=np.int64);np.add.at(acc,rv,qv)
     for b in np.nonzero(acc)[0]:bins[int(b)]+=int(acc[b])
    count+=len(v)
 # Count every stored real component including zeros. Conjugate symmetrization and orthogonal Leray
 # projection contract the weighted Euclidean norm; component L1 is a rigorous upper.
 assert count==6*n**3
 return bins
def convmom(A,B,j,extra=0):
 return sum((F(comb(j,k))*A[k]*B[j-k+extra] for k in range(j+1)),F(0))
def curvature(M,nu,rho,W=F(1)):
 # M supplies vector Fourier Euclidean norm moments |k|_1^j, j=0..5.
 N=[nu*M[j+2]+convmom(M,M,j,1) for j in range(4)]
 T=[nu*N[j+2]+convmom(N,M,j,1)+convmom(M,N,j,1) for j in range(2)]
 P=[convmom(M,M,j) for j in range(4)]
 Pt=[2*convmom(N,M,j) for j in range(3)]
 Ptt=[2*convmom(T,M,j)+2*convmom(N,N,j) for j in range(2)]
 U=M[0];acc=P[1]+nu*M[2];ap1=Pt[1]+P[2]*U;ap2=Ptt[1]+2*Pt[2]*U+P[3]*U*U+P[2]*acc
 acc1=ap1+nu*(N[2]+U*M[3])
 d=[2*U,2*acc,2*acc1];np1=d[0]/rho;np2=(4*acc+3*d[0]*d[0]/rho)/rho
 L=[F(13,4),6*np1,6*(np2+np1*np1)]
 dh=2*U;d2h=F(4);d3h=18/W
 e=[2*U*U,2*dh*acc,2*(d2h*acc*acc+dh*acc1)]
 Fp=[2*P[1],2*ap1,2*ap2]
 Ap=[2*dh*P[1],2*(d2h*acc*P[1]+dh*ap1),2*(d3h*acc*acc*P[1]+d2h*acc1*P[1]+2*d2h*acc*ap1+dh*ap2)]
 def second(A,B,C):return A[2]*B[0]*C[0]+A[0]*B[2]*C[0]+A[0]*B[0]*C[2]+2*(A[1]*B[1]*C[0]+A[1]*B[0]*C[1]+A[0]*B[1]*C[1])
 fmax=Ap[0]*L[0]*d[0]+e[0]*L[0]*Fp[0]
 fprime=sum((Ap[1]*L[0]*d[0],Ap[0]*L[1]*d[0],Ap[0]*L[0]*d[1],e[1]*L[0]*Fp[0],e[0]*L[1]*Fp[0],e[0]*L[0]*Fp[1]))
 fpp=second(Ap,L,d)+second(e,L,Fp)
 return dict(M=M,N=N,T=T,P=P,Pt=Pt,Ptt=Ptt,acc=acc,acc1=acc1,rho_lower=rho,L=L,d=d,e=e,Fp=Fp,Ap=Ap,f_abs=fmax,fprime_abs=fprime,curvature_abs=fpp)
def pack(x):
 if isinstance(x,F):return {'exact':str(x),'upper_preview':float(x)}
 if isinstance(x,dict):return {k:pack(v) for k,v in x.items()}
 if isinstance(x,list):return [pack(v) for v in x]
 return x
def audit(path):
 with np.load(path) as a:
  u=a['u'];x=a['x'];n=int(a['n']);t=float(a['t']);nu=F(1,1000);assert abs(float(a['nu'])-.001)<1e-15
  b=moment_bins(u);kk=tuple(np.rint(np.fft.fftfreq(n)*n).astype(int))
  # Native input support has no Nyquist nonzero; verify before reality projection on integer lattice.
  assert not np.any(u[:,n//2,:,:]) and not np.any(u[:,:,n//2,:]) and not np.any(u[:,:,:,n//2])
  field_sha=hashlib.sha256(u.tobytes()).hexdigest();pair_sha=hashlib.sha256(x.tobytes()).hexdigest()
  rho0=max(abs(F(float(x[0,j]))-F(float(x[1,j]))) for j in range(3));assert rho0>0
 sig=F(1,1000);weights=[expu(sig*r) for r in range(len(b))]
 un=[sum((F(v,SCALE)*r**j for r,v in enumerate(b)),F(0)) for j in range(8)]
 delta=F(1,10**8);cases={}
 for m in (0,5):
  weighted=[sum((F(v,SCALE)*(1+r)**m*weights[r]*r**j for r,v in enumerate(b)),F(0)) for j in range(3)]
  V0,V1,V2=weighted;R=nu*V2+V0*V1  # constant exact polynomial residual bound, all modes
  h=min(delta/(4*R),nu/(32*(2*V0+delta)**2),rho0/(4*(un[0]+delta)))
  # Strict barrier via hR<=delta/4 and K*(2V0+delta)<=1/4; restart E_a=0.
  assert h*R<=delta/4 and 2*h/nu*(2*V0+delta)**2<=F(1,16) and 2*h*(un[0]+delta)<=rho0/2
  errmom=[delta if j<=m else delta*factorial(j-m)/sig**(j-m) for j in range(6)]
  M=[un[j]+errmom[j] for j in range(6)]
  C=curvature(M,nu,rho0/2)
  cases[str(m)]={'sigma':sig,'weight_order':m,'center_moments':weighted,'full_constant_residual_upper':R,'restart_error_radius':delta,'restart_safe_step':h,'error_moments':errmom,'curvature':C,
     'inherited_velocity_error_budget_on_this_step':delta-h*R-delta/4}
 return dict(path=path.name,n=n,t=t,field_sha=field_sha,pair_sha=pair_sha,rho_lower_at_restart=rho0,scale=SCALE,exact_shell_numerators=[str(x) for x in b],unweighted_moments=un,cases=cases)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('folder');ap.add_argument('--out',required=True);a=ap.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
 paths=sorted(Path(a.folder).rglob('*.npz'));assert paths
 for p in paths:
  z=audit(p);(out/(p.stem+'.json')).write_text(json.dumps(pack(z),indent=2))
  print('MOMENT_AUDIT',json.dumps({'filename':z['path'],'t':z['t'],'n':z['n'],'field_sha':z['field_sha'],'pair_sha':z['pair_sha'],'M0_to_M5':[float(x) for x in z['unweighted_moments'][:6]],'cases':{m:{'V0':float(c['center_moments'][0]),'restart_h':float(c['restart_safe_step']),'residual_upper':float(c['full_constant_residual_upper']),'curvature_upper':float(c['curvature']['curvature_abs']),'E_a_allow':float(c['inherited_velocity_error_budget_on_this_step'])} for m,c in z['cases'].items()}}),flush=True)
if __name__=='__main__':main()
