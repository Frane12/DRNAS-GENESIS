"""Exact outward integer bounds for solenoidal Schur rows, T^3, RESTART38 parameters."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import numpy as np, json, hashlib
rad=16; scale=10**4; pscale=1000
K=np.array(list(product(range(-rad,rad+1),repeat=3)),dtype=np.int64)
r=(K*K).sum(1);K=K[r>=11];r=(K*K).sum(1)
qs=[q for q in product(range(-3,4),repeat=3) if 0<sum(x*x for x in q)<16]
def rn(x):return np.where(x<16,(4*x-19)**2,45*(4*x-19))
def rootceil(n,d):
 a=isqrt(n//d);return a+(a*a*d<n)
def sqrtup(x):return F(rootceil(x.numerator*10**24,x.denominator),10**12)
outer=rootceil((38400*scale)**2,int(rn(17**2))*int(rn(13**2)))
sums=np.zeros(len(K),np.int64);proj=sums.copy();cols=0;cols_p=0;outer_sum=0
pair_count=0;improved=0; extra_improved=0; maxw=0; fixture=[]; row_sum=sums.copy(); row_proj=sums.copy()
# q shift weights W=1/sqrt(P(k)P(l)), P=r/200, 192r integer.
for q in qs:
 q=np.array(q,np.int64);qq=int(q@q); l=K-q;s=(l*l).sum(1);mask=(s>=11)&((r>=52)|(s>=52));ix=np.flatnonzero(mask);rr=r[ix];ss=s[ix];k=K[ix];ll=l[ix]
 p=rn(rr)*rn(ss);vals,inv=np.unique(p,return_inverse=True);w=np.array([rootceil((38400*scale)**2,int(v)) for v in vals],np.int64)[inv]
 # In bases of k-perp and l-perp, projected S/(|q|/2) is [[a*v2,b*v3],[c*v3,0]].
 # Frobenius cap squared = max(a^2,b^2+c^2), capped at 1 (unprojected operator norm).
 dot=k@q;cross2=rr*qq-dot*dot;D=qq**2*rr*ss
 A=cross2*(2*dot-qq)**2;BC=cross2*qq*(rr+ss);num=np.minimum(D,np.maximum(A,BC));assert np.all((num>=0)&(D>0))
 # Floating proposal ONLY; exact integer inequality and exact correction certify ceil.
 assert int(D.max())*pscale**2<2**63-1
 g=np.ceil(pscale*np.sqrt(num/D)).astype(np.int64)
 while np.any(g*g*D<num*pscale**2):g+=(g*g*D<num*pscale**2)
 while np.any((g>0)&((g-1)**2*D>=num*pscale**2)):g-=((g>0)&((g-1)**2*D>=num*pscale**2))
 assert np.all(g*g*D>=num*pscale**2) and np.all(g<=pscale)
 # Stronger operator bound: exact positivity of 2x2 mI-M M* for all t=|v3|^2.
 # Round a^2,b^2,c^2 outwards to 10^-4; all subsequent arithmetic is integer.
 ds=10**4
 aa=(A*ds+D-1)//D;bb=(cross2*qq*ss*ds+D-1)//D;cc=(cross2*qq*rr*ds+D-1)//D
 assert np.all((aa>=0)&(aa<=ds)&(bb>=0)&(bb<=ds)&(cc>=0)&(cc<=ds))
 T=bb+cc-aa;bc=bb*cc;m0=np.maximum(aa,np.maximum(bb,cc))
 # If T>0, ensure either the quadratic decreases to t=1, or its global min >=0.
 den1=np.maximum(T,1);mend=np.maximum(m0,(2*bc+den1-1)//den1)
 den2=4*bc-T*T;safe=np.maximum(den2,1);mquad=np.maximum(m0,(4*bc*aa+safe-1)//safe)
 m=np.where(T<=0,m0,np.minimum(mend,np.where(den2>0,mquad,10**9)))
 use=m<=ds
 # Exact check of all three alternatives; for m>1 use existing unprojected cap.
 mu=m[use];tu=T[use];pu=bc[use];au=aa[use]
 assert np.all(mu>=m0[use]);assert np.all((tu<=0)|(mu*tu>=2*pu)|(4*pu*mu*(mu-au)>=mu*mu*tu*tu))
 m=np.minimum(m,ds)
 g2=np.ceil(pscale*np.sqrt(m/ds)).astype(np.int64)
 while np.any(g2*g2*ds<m*pscale**2):g2+=(g2*g2*ds<m*pscale**2)
 while np.any((g2>0)&((g2-1)**2*ds>=m*pscale**2)):g2-=((g2>0)&((g2-1)**2*ds>=m*pscale**2))
 assert np.all(g2*g2*ds>=m*pscale**2)
 extra_improved+=int(np.sum(g2<g));g=np.minimum(g,g2)
 wp=(w*g+pscale-1)//pscale;assert np.all(wp<=w)
 # L(q)=Lnum/48; denominator of row square is 4*48^2*scale^2.
 Lnum=44+qq if qq<4 else 4*(16-qq)
 assert 0<Lnum<=48
 f=qq*Lnum**2;maxw=max(maxw,int(w.max()))
 assert len(qs)*maxw**2*16*48**2<2**63-1
 sums[ix]+=f*w*w;proj[ix]+=f*wp*wp
 cols+=f*max(outer,int(w.max()))**2;cols_p+=f*max(outer,int(wp.max()))**2;outer_sum+=f*outer**2
 row_sum[ix]+=w;row_proj[ix]+=wp
 pair_count+=len(ix);improved+=int(np.sum(wp<w))
 # test full block in a deterministic subset; includes complex polarizations and collinear cases.
 if tuple(q)==(1,0,0):
  rng=np.random.default_rng(42);idx=rng.choice(len(ix),size=200,replace=False)
  for z in idx:
   v=rng.normal(size=3)+1j*rng.normal(size=3);v-=q*(q@v)/qq
   pk=np.eye(3)-np.outer(k[z],k[z])/rr[z];pl=np.eye(3)-np.outer(ll[z],ll[z])/ss[z]
   S=1j*(np.outer(q,v)+np.outer(v,q))/2
   actual=np.linalg.norm(pk@S@pl,2);cap=g[z]/pscale*np.sqrt(qq)*np.linalg.norm(v)/2
   assert actual<=cap+1e-12;fixture.append(float(actual-cap))
den=4*48**2*scale**2
old=sqrtup(F(cols,den));row=sqrtup(F(max(int(sums.max()),outer_sum),den));p_row=sqrtup(F(max(int(proj.max()),outer_sum),den));p_col=sqrtup(F(cols_p,den))
# Reference isotropic coefficient fixture, all ||Delta S_hat(q)||op=1, not physical trajectory.
a=F(max(int(row_sum.max()),len(qs)*outer),scale);b=F(max(int(row_proj.max()),len(qs)*outer),scale)
result=dict(rows=len(K),shifts=len(qs),masked_pairs=pair_count,strictly_reduced_pairs=improved,extra_improved_pairs=extra_improved,outer_weight=str(F(outer,scale)),column_Cw=str(old),row_Cw=str(row),projected_row_Cw=str(p_row),projected_column_Cw=str(p_col),isotropic_unprojected=str(a),isotropic_projected=str(b),numerical_block_checks=len(fixture),max_numerical_slack=max(fixture),reference_replay=False)
assert p_row<=row<=old and b<=a
Path(__file__).with_name('result.json').write_text(json.dumps(result,indent=2)+'\n');print(result);print('decimal',float(old),float(row),float(p_row),float(a),float(b))
