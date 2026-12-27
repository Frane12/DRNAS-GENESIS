#!/usr/bin/env python3
"""Frozen CORE512 direct 7+5 raw contractions and exhaustive actual sign mutations.
Periodic Fourier fields; no PDE continuation, no R3 claim, no artificial spectral truncation.
Exact rational moment/triad certificates. Nonpolynomial grid disagreement is numerical, not rigorous interval.
"""
import argparse,json,math,hashlib,itertools,gc
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy import fft
ABS=1e-10; REL=1e-7
NU=[1e-2,1e-4,1e-6,1e-8,0.]
NUS=[F(1,100),F(1,10000),F(1,1000000),F(1,100000000),F(0)]
LEAF=["centered_stretching_variance","physical_directional","mixed_div_FJ","mixed_gradient_q","weighted_strain","Fisher_strain","weighted_vorticity_Hessian","Fisher_Hessian","density_gradient_cross","density_log_gradient","density_square"]
VLEAF=LEAF[6:];MASK=np.asarray([[bool(m&(1<<i)) for i in range(11)] for m in range(1,1<<11) if m.bit_count()>=2],dtype=bool)
MID=np.asarray([m for m in range(1,1<<11) if m.bit_count()>=2],dtype=int)
def canon(x):return json.dumps(x,separators=(',',':'),ensure_ascii=False)
def sha(x):return hashlib.sha256(canon(x).encode()).hexdigest()
def cadd(a,b):return a[0]+b[0],a[1]+b[1]
def cmul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def cscale(a,s):return a[0]*s,a[1]*s
def conj(a):return a[0],-a[1]
def ci_neg(a):return a[1],-a[0]
def cdot(a,b):return tuple(sum(a[i][j]*b[i] for i in range(3)) for j in range(2))
def inn(a,b):return sum(cmul(conj(x),y)[0] for x,y in zip(a,b))
def fmt(x):return str(x.numerator)+'/'+str(x.denominator)
def exact(field):
 assert sha(field['exact_modes'])==field['field_sha']
 M={tuple(k):[tuple(F(s) for s in z) for z in a] for k,a in field['exact_modes']}
 for k,a in M.items():
  assert cdot(a,k)==(0,0) and M[tuple(-x for x in k)]==[conj(z) for z in a]
 U=Z=A=B=F(0);P=GA=E=F(0);terms=[];gterms=[]
 for k,a in M.items():
  k2=sum(x*x for x in k);n=inn(a,a);U+=n;Z+=k2*n;A+=k2*k2*n;B+=k2**3*n
 for p,a in M.items():
  for q,b in M.items():
   k=tuple(p[i]+q[i] for i in range(3))
   if k not in M:continue
   v=[cmul(ci_neg(cdot(a,q)),z) for z in b];e=inn(M[k],v);k2=sum(x*x for x in k);E+=e;P+=k2*e;GA+=k2*k2*e;terms.append(k2*e);gterms.append(k2*k2*e)
 assert E==0
 G=U*A-Z*Z;assert G>=0
 ell=(U*B-Z*A)/G if G else None;pi=(Z*B-A*A)/G if G else None
 if G:
  orth=GA-ell*P;assert G*orth==G*GA-(U*B-Z*A)*P
 else:orth=None
 def ratio(a,s):
  a=sum(abs(x) for x in a)
  return None if s==0 else fmt(a/abs(s))
 chi=[None if not nu else fmt((P-nu*A)*U/(nu*Z*Z)) for nu in NUS]
 return dict(U=fmt(U),Z=fmt(Z),A=fmt(A),B=fmt(B),P=fmt(P),GA=fmt(GA),G=fmt(G),energy_nonlinear=fmt(E),ell=None if ell is None else fmt(ell),pi=None if pi is None else fmt(pi),orth=None if orth is None else fmt(orth),P_signed_ratio=ratio(terms,P),GA_signed_ratio=ratio(gterms,GA),chi=chi)
def ft(v):return fft.fftn(v,axes=(-3,-2,-1),norm='forward',workers=1)
def real(v):return fft.ifftn(v,axes=(-3,-2,-1),norm='forward',workers=1).real
def dot(a,b):return np.sum(a*b,axis=0)
def norm(a):return float(np.sum(np.abs(a)**2))
def mean(a):return float(np.mean(a,dtype=np.float64))
def curl(uh,ks):
 x,y,z=ks;return 1j*np.array([y*uh[2]-z*uh[1],z*uh[0]-x*uh[2],x*uh[1]-y*uh[0]])
def grad(uh,ks):return np.array([[real(1j*k*uh[i]) for k in ks] for i in range(3)])
def close(a,b):return abs(a-b)<=ABS+REL*max(abs(a),abs(b))
def grid(field,L):
 ks=np.meshgrid(np.rint(fft.fftfreq(L,d=1/L)).astype(int),np.rint(fft.fftfreq(L,d=1/L)).astype(int),np.rint(fft.fftfreq(L,d=1/L)).astype(int),indexing='ij',sparse=True)
 kh=sum(k*k for k in ks);uh=np.zeros((3,L,L,L),complex)
 for k,a in field['modes']:uh[:,tuple(x%L for x in k)[0],tuple(x%L for x in k)[1],tuple(x%L for x in k)[2]]=np.array([x[0]+1j*x[1] for x in a])
 u=real(uh);wh=curl(uh,ks);w=real(wh);G=grad(uh,ks);dw=grad(wh,ks)
 S=.5*(G+np.swapaxes(G,0,1));q=np.einsum('ij...,j...->i...',G,w);qS=np.einsum('ij...,j...->i...',S,w)
 U=norm(uh);Z=norm(wh);A=float(np.sum(kh*kh*np.sum(abs(uh)**2,axis=0)));p=mean(dot(w,q))/Z;m=A/Z;c=Z/U
 rho=dot(w,w)/Z;eps=field['epsilon'];r=rho+eps;b=np.log1p(rho/eps);B=mean(rho*b);C0=mean(rho-eps*b);Be=B-C0
 if not (Z>0 and U>0 and Be>0):raise ArithmeticError('degenerate zero field')
 j=dot(w,q)/Z;dj=j-p*rho;vs=q-p*w
 d=np.sum(dw*dw,axis=(0,1))/Z;dr=2*np.einsum('i...,ij...->j...',w,dw)/Z;gv=dr/r
 qh=ft(q);dq=grad(qh,ks);mixed=mean(np.sum(dw*dq,axis=(0,1)));mixed_alt=-mean(dot(real(-kh*wh),q))
 # Direct divergence of exact polynomial FJ; alternative local expanded product.
 divF=np.zeros_like(w);expanded=np.zeros_like(w);Hessw=np.zeros_like(rho);Hessv=np.zeros_like(rho);Lapv=np.zeros_like(rho);ddens=np.zeros_like(dr)
 for i in range(3):
  for jx in range(3):
   Fij=sum(G[i,l]*dw[jx,l] for l in range(3));divF[i]+=real(1j*ks[jx]*ft(Fij))
 for a in range(3):
  for l in range(3):
   ddw=real(-ks[a]*ks[l]*wh);ddu=real(-ks[a]*ks[l]*uh)
   expanded+=dw[a,l]*ddu
   Hessw+=dot(ddw,ddw)/Z
   ddr=2*(dot(dw[:,a],dw[:,l])+dot(w,ddw))/Z
   ddv=ddr/r-dr[a]*dr[l]/(r*r);Hessv+=ddv*ddv
   if a==l:Lapv+=ddv
   ddens[a]+=2*dot(dw[:,l],ddw)/Z
 strain=np.einsum('ij...,ik...,kj...->...',dw,dw,G)
 strain_alt=np.zeros_like(rho)
 for i in range(3):
  for jx in range(3):
   for k in range(3):strain_alt+=dw[i,jx]*dw[i,k]*G[k,jx]
 fs=np.einsum('i...,ij...,j...->...',gv,S,gv);fs_alt=np.einsum('i...,ij...,j...->...',gv,G,gv)
 V=np.array([-2*mean((b+B)*Hessw),-mean(r*Hessv),4*mean(d*Lapv),2*mean(d*dot(gv,gv)),-2*mean(d*d/r)])
 V_alt=V.copy();V_alt[2]=-4*mean(dot(gv,ddens))
 # Other viscosity leaves alternative direct scalar expansions (same exact mathematical term but
 # independent coordinate products); Fisher Hess via expanded quotient square.
 H_alt=np.zeros_like(rho);W_alt=np.zeros_like(rho)
 for a in range(3):
  for l in range(3):
   ddw=real(-ks[a]*ks[l]*wh);ddr=2*(dot(dw[:,a],dw[:,l])+dot(w,ddw))/Z
   H_alt+=ddr**2/r-2*ddr*dr[a]*dr[l]/r**2+(dr[a]*dr[l])**2/r**3
   W_alt+=sum(ddw[i]**2 for i in range(3))/Z
 V_alt[0]=-2*mean((b+B)*W_alt);V_alt[1]=-mean(H_alt)
 V_alt[3]=2*mean(d*dot(dr,dr)/r**2);V_alt[4]=-2*mean((d/np.sqrt(r))**2)
 result={}
 for name,weight,coef in [('Qsp',b-C0,2*(B+C0)/Z),('QKsp',b-B,4*B/Z)]:
  st=mean(weight*dot(vs,vs))/Z;st_alt=mean(weight*(dot(qS,qS)-2*p*dot(w,qS)+p*p*dot(w,w)))/Z
  md=-2/Z*mean(weight*dot(w,divF));md_alt=-2/Z*mean(weight*dot(w,expanded))
  a1=-2/Z*mean((b+B)*strain);a1_alt=-2/Z*mean((b+B)*strain_alt)
  a2=-mean(r*fs);a2_alt=-mean(r*fs_alt)
  for nu in NU:
   h=j-(p-nu*m)*rho
   direct=2*mean(h*h/r)
   alt=2*mean((dj*dj+2*nu*m*rho*dj+(nu*m*rho)**2)/r)
   leaves=[st,direct,nu*md,nu*coef*mixed,nu*a1,nu*a2]+(nu*nu*V).tolist()
   altleaves=[st_alt,alt,nu*md_alt,nu*coef*mixed_alt,nu*a1_alt,nu*a2_alt]+(nu*nu*V_alt).tolist()
   result[f'{name}:{nu:.0e}']=dict(leaf=leaves,alternate=altleaves,raw7=leaves[:6]+[sum(leaves[6:])],sum=sum(leaves),alternate_sum=sum(altleaves),alternate_fail=[LEAF[i] for i,(x,y) in enumerate(zip(leaves,altleaves)) if not close(x,y)])
 # Exact helicity/geometry diagnostics from actual frozen modes; numerical value only.
 helicity=[]
 for k,a in field['modes']:
  if next(x for x in k if x)!=abs(next(x for x in k if x)):continue
  z=np.asarray([x[0]+1j*x[1] for x in a]);helicity.append(float(np.real(np.vdot(z,1j*np.cross(k,z)))/(np.linalg.norm(k)*np.real(np.vdot(z,z)))))
 return dict(L=L,U=U,Z=Z,A=A,p=p,B=B,C0=C0,Be=Be,rho_max=float(np.max(rho)),rho2=mean(rho*rho),helicity=helicity,values=result)
def mutation(v,unc):
 a=np.asarray(v,float);err=np.asarray(unc,float);s=float(np.sum(a));sa=float(np.sum(abs(a)));sub=MASK@a;abs_sub=MASK@abs(a);err_sub=MASK@err
 both=(MASK@(a>0).astype(int)>0)&(MASK@(a<0).astype(int)>0)
 # Scalar-only rule as prereg: compare total after flipping subset.
 corrupted=s-2*sub;scalarpass=abs(corrupted-s)<=ABS+REL*np.maximum(abs(corrupted),abs(s))
 det=2*abs(a)>ABS+REL*abs(a);leafcaught=(MASK@det.astype(int))>0
 signcert=abs(a)>err;signcaught=(MASK@signcert.astype(int))>0
 nominal=np.divide(abs_sub,abs(sub),out=np.full_like(abs_sub,np.inf),where=abs(sub)>0)
 certified_lower=np.divide(np.maximum(0.,abs_sub-err_sub),abs(sub)+err_sub,out=np.zeros_like(abs_sub),where=(abs(sub)+err_sub)>0)
 ids=np.flatnonzero(both);best=None
 if len(ids):
  i=int(ids[np.argmax(nominal[ids])]);best=dict(mask=int(MID[i]),flipped=[LEAF[j] for j in range(11) if MASK[i,j]],signed_subset=float(sub[i]),abs_subset=float(abs_sub[i]),ratio_nominal=None if not np.isfinite(nominal[i]) else float(nominal[i]),numeric_zero=bool(not np.isfinite(nominal[i])),discrepancy_lower=float(certified_lower[i]),scalar_pass=bool(scalarpass[i]),leaf_caught=bool(leafcaught[i]),sign_caught=bool(signcaught[i]))
 return dict(sum_ratio_nominal=None if s==0 else sa/abs(s),sum_numeric_zero=(s==0 and sa>0),mixed_masks=int(np.sum(both)),scalar_pass_mixed=int(np.sum(both&scalarpass)),scalar_pass_leaf_caught=int(np.sum(both&scalarpass&leafcaught)),scalar_pass_sign_caught=int(np.sum(both&scalarpass&signcaught)),scalar_pass_buried=int(np.sum(both&scalarpass&~leafcaught)),best=best,requested_threshold_counts={str(int(k)):dict(nominal=int(np.sum(both&(nominal>=k))),discrepancy_lower=int(np.sum(both&(certified_lower>=k)))) for k in [1e6,1e9,1e12]})
def main():
 ap=argparse.ArgumentParser();ap.add_argument('shard');ap.add_argument('out');args=ap.parse_args();sh=json.load(open(args.shard));assert sha([[g["id"],g["field_sha"]] for g in sh["fields"]])==sh["sha"];rows=[]
 for f in sh['fields']:
  row={k:f[k] for k in ['id','family','K','field_sha','meta']};row['exact']=exact(f)
  try:
   L=max(24,6*f['K']+2);a=grid(f,L);gc.collect();b=grid(f,L+16);gc.collect()
   row['grid_summary']=[{k:v for k,v in x.items() if k!='values'} for x in [a,b]]
   row['terms']={}
   for k,v in b['values'].items():
    av=a['values'][k];unc=[abs(x-y)+ABS+REL*max(abs(x),abs(y)) for x,y in zip(v['leaf'],av['leaf'])]
    fail=[LEAF[i] for i,(x,y) in enumerate(zip(v['leaf'],av['leaf'])) if not close(x,y)]
    row['terms'][k]=dict(base=av,refine=v,grid_fail=fail,absolute_discrepancy_enclosures=[[x-e,x+e] for x,e in zip(v['leaf'],unc)],enclosure_scope='Numerical discrepancy plus prereg tolerance, NOT directed continuum intervals',mutation=mutation(v['leaf'],unc))
   row['status']='PASS_NUMERIC' if all(not x['grid_fail'] and not x['base']['alternate_fail'] and not x['refine']['alternate_fail'] for x in row['terms'].values()) else 'FAIL_NUMERIC'
  except Exception as e:row['status']='ABSTAIN_OR_FAIL_EXCEPTION';row['error']=repr(e)
  rows.append(row);print('CORE512_ROW',f['id'],row['status'],flush=True)
  Path(args.out).write_text(json.dumps(dict(schema='CORE512-results-v1',family=sh['family'],shard_sha=sh['sha'],rows=rows),allow_nan=False))
 print('CORE512_FINISH',sh['family'],len(rows),flush=True)
if __name__=='__main__':main()
