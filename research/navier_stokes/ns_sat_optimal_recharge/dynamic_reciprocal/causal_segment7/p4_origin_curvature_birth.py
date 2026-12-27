#!/usr/bin/env python3
"""Exact t=0 Fourier centered stretching and genuine first-segment P4 bounds.
No new PDE propagation. Same raw normalized torus convention; original
H1/H2/H3 error tube and thermal polynomial remainders, no reset, no R3 claim.
All finite-mode contractions exact; all interval endpoints rational.
"""
import json,sys,hashlib,math
from fractions import Fraction as F
from original_axial_highorder_h1_exact import initial,verify,raw,projection,diffusion,coeffsum,l2square
from original_axial_adaptive_h1_recenter import hash_map
sys.set_int_max_str_digits(0)
nu=F(1,1000)
def dec(x):
 if isinstance(x,dict):
  if set(x)=={'exact','preview'}:return F(x['exact'])
  return {k:dec(v) for k,v in x.items()}
 if isinstance(x,list):return [dec(v) for v in x]
 return x
def enc(x):
 if isinstance(x,F):return {'exact':str(x),'preview':float(x)}
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [enc(v) for v in x]
 return x
def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def up(x,d=10**14):
 assert x>=0
 n=-(-x.numerator*d*d//x.denominator); r=math.isqrt(n)
 return F(r+(r*r<n),d)
def supnorm(a):
 return sum(up(sum(x*x for x in v)) for v in a.values())
def zero():return {}
def add(a,b,f=F(1)):
 r=dict(a)
 for k,(x,y) in b.items():
  u,v=r.get(k,(F(0),F(0)));c=(u+f*x,v+f*y)
  if any(c):r[k]=c
  else:r.pop(k,None)
 return r
def scale(a,f):return add({},a,f)
def prod(a,b):
 r={}
 for k,(x,y) in a.items():
  for l,(v,w) in b.items():
   m=tuple(k[i]+l[i] for i in range(3));u,z=r.get(m,(F(0),F(0)));c=(u+x*v-y*w,z+x*w+y*v)
   if any(c):r[m]=c
   else:r.pop(m,None)
 return r
def dif(a,j):
 return {k:(-k[j]*y,k[j]*x) for k,(x,y) in a.items() if k[j]}
def lap(a):
 return {k:(-sum(i*i for i in k)*x,-sum(i*i for i in k)*y) for k,(x,y) in a.items() if any(k)}
def inner(a,b):
 return sum(x*b[k][0]+y*b[k][1] for k,(x,y) in a.items() if k in b)
def vin(a,b):return sum(inner(x,y) for x,y in zip(a,b))
def norm2(a):return sum(inner(x,x) for x in a)
def vn(a):return up(norm2(a))
def vlin(a):return sum(supnorm(x) for x in a)
def grad(a):return [dif(x,j) for x in a for j in range(3)]
def convmap(U):return [{k:(F(v[2*i],U[0]),F(v[2*i+1],U[0])) for k,v in U[1].items() if v[2*i] or v[2*i+1]} for i in range(3)]
def stretch(u):
 G=[[dif(u[i],j) for j in range(3)] for i in range(3)]
 S=[[scale(add(G[i][j],G[j][i]),F(1,2)) for j in range(3)] for i in range(3)]
 w=[add(G[2][1],G[1][2],-1),add(G[0][2],G[2][0],-1),add(G[1][0],G[0][1],-1)]
 q=[zero() for i in range(3)];J=[zero() for i in range(3)];tr=zero()
 for i in range(3):
  for j in range(3):
   q[i]=add(q[i],prod(S[i][j],w[j]));tr=add(tr,prod(G[i][j],G[j][i]))
   for l in range(3):J[i]=add(J[i],prod(dif(S[i][j],l),dif(w[j],l)))
 # -Delta pressure=tr(G^2), pressure mean immaterial.
 assert not any(tr.get((0,0,0),(0,0)))
 H=[[{k:(-F(k[i]*k[j],sum(l*l for l in k))*x,-F(k[i]*k[j],sum(l*l for l in k))*y) for k,(x,y) in tr.items() if any(k) and k[i]*k[j]} for j in range(3)] for i in range(3)]
 Hw=[zero() for i in range(3)]
 for i in range(3):
  for j in range(3):Hw[i]=add(Hw[i],prod(H[i][j],w[j]))
 return G,S,w,q,J,H,Hw
def iv(x):return [F(x),F(x)]
def addi(a,b):return [a[0]+b[0],a[1]+b[1]]
def neg(a):return [-a[1],-a[0]]
def sub(a,b):return addi(a,neg(b))
def mul(a,b):
 z=[x*y for x in a for y in b];return [min(z),max(z)]
def sc(a,c):return mul(a,iv(c))
def div(a,b):assert b[0]>0;return mul(a,[1/b[1],1/b[0]])
def sq(a):
 if a[0]>=0:return [a[0]**2,a[1]**2]
 if a[1]<=0:return [a[1]**2,a[0]**2]
 return [F(0),max(a[0]**2,a[1]**2)]
def powi(a,n):
 r=iv(1)
 for _ in range(n):r=mul(r,a)
 return r
def around(c,r):assert r>=0;return [c-r,c+r]
def maxabs(a):return max(map(abs,a))
def minabs(a):return min(map(abs,a)) if a[0]*a[1]>0 else F(0)
def normiv(n0,d):
 # outward rounding center norm then triangle; square after clipping.
 n=up(n0);a=max(F(0),n-F(1,10**14)-d);return [a*a,(n+d)**2]
def paired(x,ex,y,ey):return ex*y+(x+ex)*ey
def inter(a,b):
 r=[max(a[0],b[0]),min(a[1],b[1])];assert r[0]<=r[1],(a,b)
 return r
def sign(a):return 'positive' if a[0]>0 else ('negative' if a[1]<0 else ('zero' if a[0]==a[1]==0 else 'undecided'))


# Affine center w=u0+t u1, with exact quadratic/cubic/quartic Fourier
# contractions, inherited true error includes all degree >=2 coefficients.
def pa(a,b,f=F(1)):
 r=[{} for _ in range(max(len(a),len(b)))]
 for i,x in enumerate(a):r[i]=add(r[i],x)
 for i,x in enumerate(b):r[i]=add(r[i],x,f)
 return r
def ps(a,f):return [scale(x,f) for x in a]
def pd(a,j):return [dif(x,j) for x in a]
def pp(a,b):
 r=[{} for _ in range(len(a)+len(b)-1)]
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]=add(r[i+j],prod(x,y))
 return r
def pg(a):return [pd(x,j) for x in a for j in range(3)]
def pn(a,b):
 r=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]+=inner(x,y)
 return r
def pvn(a,b):
 n=max((len(x)+len(y)-1 for x,y in zip(a,b)),default=1);r=[F(0)]*n
 for x,y in zip(a,b):
  for i,t in enumerate(pn(x,y)):r[i]+=t
 return r
def ip(c,l,h):
 a=b=F(0)
 for i,x in enumerate(c):
  y,z=x*l**i,x*h**i
  a+=min(y,z);b+=max(y,z)
 return [a,b]
def sl1(a,h):
 # sum Euclidean upper of each coefficient; scalar-by-component sum safe.
 return sum(supnorm(x)*h**i for p in a for i,x in enumerate(p))
def uppernorm(c,l,h):return up(max(F(0),ip(c,l,h)[1]))
def deltaiv(c,l,h,e):
 ivc=ip(c,l,h);n=up(max(F(0),ivc[1]));d=2*n*e+e**2
 return [max(F(0),ivc[0]-d),ivc[1]+d]
def aroundp(c,l,h,e):
 a,b=ip(c,l,h);return [a-e,b+e]
def pstrech(u):
 G=[[pd(u[i],j) for j in range(3)] for i in range(3)]
 S=[[ps(pa(G[i][j],G[j][i]),F(1,2)) for j in range(3)] for i in range(3)]
 w=[pa(G[2][1],G[1][2],-1),pa(G[0][2],G[2][0],-1),pa(G[1][0],G[0][1],-1)]
 q=[[{}] for i in range(3)];J=[[{}] for i in range(3)];tr=[{}]
 for i in range(3):
  for j in range(3):
   q[i]=pa(q[i],pp(S[i][j],w[j]));tr=pa(tr,pp(G[i][j],G[j][i]))
   for l in range(3):J[i]=pa(J[i],pp(pd(S[i][j],l),pd(w[j],l)))
 assert all(not any(x.get((0,0,0),(0,0))) for x in tr)
 H=[[[{k:(-F(k[i]*k[j],sum(l*l for l in k))*x,-F(k[i]*k[j],sum(l*l for l in k))*y) for k,(x,y) in a.items() if any(k) and k[i]*k[j]} for a in tr] for j in range(3)] for i in range(3)]
 Hw=[[{}] for i in range(3)]
 for i in range(3):
  for j in range(3):Hw[i]=pa(Hw[i],pp(H[i][j],w[j]))
 return G,S,w,q,J,H,Hw
def addp(a,b,f=F(1)):
 r=[F(0)]*max(len(a),len(b))
 for i,x in enumerate(a):r[i]+=x
 for i,x in enumerate(b):r[i]+=f*x
 return r
def scalep(a,f):return [f*x for x in a]


# F_ij=(∂_i π) ω_j+2ν Σ_l ∂_l u_i ∂_l ω_j. The second index
# is the differentiated spatial index. Thus row-gradient Leray complement Q
# and G_ij=∂_j L^-1 ω_i have matching orientation. Do NOT transpose one alone.
def invlap(a):
 return {k:(x/F(sum(i*i for i in k)),y/F(sum(i*i for i in k))) for k,(x,y) in a.items() if any(k)}
def pvli(a):return [invlap(x) for x in a]
def pgradinv(a):return [pd(pvli(x),j) for x in a for j in range(3)]
def pdiv(T):
 o=[]
 for i in range(3):
  v=[{}]
  for j in range(3):v=pa(v,pd(T[3*i+j],j))
  o.append(v)
 return o
def projectrow(T):
 # QF=-∇L^-1 div F, nonzero k; zero gradient mode at k=0.
 return [ps(x,-1) for x in pgradinv(pdiv(T))]
def polyzero(p):return all(not x for x in p)
def tensorF(u,G,w):
 tr=[{}]
 for i in range(3):
  for j in range(3):tr=pa(tr,pp(G[i][j],G[j][i]))
 assert all(not any(x.get((0,0,0),(0,0))) for x in tr)
 pgp=[pd(pvli(tr),i) for i in range(3)]
 T=[]
 for i in range(3):
  for j in range(3):
   f=pp(pgp[i],w[j])
   for l in range(3):f=pa(f,pp(pd(u[i],l),pd(w[j],l)),2*nu)
   T.append(f)
 return T,pgp

# All-mask normalization and common signed square, not two separately
# subtracted huge enclosures. Normalize on actual UZ, not running maximum.
def cuberoot_bounds(x,d=10**14):
 assert x>=0
 y=x.numerator*d**3//x.denominator
 lo=0;hi=1<<((max(1,y.bit_length())+2)//3)
 while hi**3<=y:hi*=2
 while hi-lo>1:
  mid=(lo+hi)//2
  if mid**3<=y:lo=mid
  else:hi=mid
 a=F(lo,d);b=F(lo+1,d)
 assert a**3<=x<b**3
 return a,b
def hpiv(X):
 assert X[0]>=0
 lo=cuberoot_bounds(1+X[0])[0];hi=cuberoot_bounds(1+X[1])[1]
 assert lo>0
 return [1/(3*hi**2),1/(3*lo**2)]
def interval_signs(rows,keys):
 return {k:{s:sum(sign(r[k])==s for r in rows if k in r) for s in ('positive','negative','zero','undecided')} for k in keys}

# Full degree-four reconstruction of the actual original first center.
# All original stored coefficient hashes checked. No discarded new modes.
import original_axial_highorder_h1_exact as orig
U0=initial();verify(U0);coeff=[U0];cache={}
def conv(i,j):
 if (i,j) not in cache:cache[i,j]=raw(coeff[i],coeff[j])
 return cache[i,j]
def nonlin(n):return projection(coeffsum([(*conv(i,n-i),F(1)) for i in range(len(coeff)) if 0<=n-i<len(coeff)]))
for n in range(1,5):
 coeff.append(orig.scale(coeffsum([(*nonlin(n-1),F(1)),(*diffusion(coeff[n-1]),F(1))]),F(1,n)));verify(coeff[-1])
print('FULL_P4_COUNTS', [len(x[1]) for x in coeff],flush=True)
checkpoint=json.load(open(sys.argv[1]));payload=checkpoint.pop('payload_sha256');assert digest(checkpoint)==payload
assert checkpoint['initial_hash']==hash_map(U0)
chain=json.load(open(sys.argv[2]));dyn=json.load(open(sys.argv[3]));qfull=json.load(open(sys.argv[4]));prev=json.load(open(sys.argv[5]))
assert chain['checkpoint_payload']==payload==dyn['checkpoint_payload']==qfull['checkpoint_payload']==prev['checkpoint_payload']
assert chain['terminal_hash']==dyn['chain_terminal']==qfull['chain_terminal']==prev['chain_terminal']
seg=dec(checkpoint['accepted_state'])['segments'][0];d=seg['data']
assert seg['start']==0 and seg['center_input_hash']==checkpoint['initial_hash'] and d['degree']==4
assert d['mode']=='full_no_spatial_truncation'
assert d['coeff_hashes']==[hash_map(x) for x in coeff] and d['coeff_counts']==[len(x[1]) for x in coeff]
print('FULL_P4_COEFF_HASHES_EXACT_PASS',d['coeff_hashes'],flush=True)
def k2(k):return sum(i*i for i in k)
def band(k):
 return 'L' if k2(k)<=1 else ('M' if k2(k)<=4 else 'H')
bands=('L','M','H')
maps={b:[{k:v for k,v in a[1].items() if band(k)==b} for a in coeff] for b in bands}
maps['X']=[a[1] for a in coeff];maps['Hr']=[{k:v for k,v in a.items() if k2(k)<=9} for a in maps['H']]
# Exact signed trilinear integer accumulation, then single denominator per time-index triple.
# T_{i<-j}^m = Re <u_i,-i (u_m(p)·q)u_j(q)>, k=p+q.
# Low receiver or low mediator means O(N*6) per triple, not full convolution.
def tri(I,J,M,s=0,mode='receiving'):
 ans=[F(0)]*13
 for ia,a in enumerate(maps[I]):
  for ib,b in enumerate(maps[J]):
   for im,m in enumerate(maps[M]):
    val=0
    for k,x in a.items():
     wk=k2(k)**s
     for p,y in m.items():
      q=tuple(k[i]-p[i] for i in range(3));z=b.get(q)
      if z is None:continue
      ar=sum(y[2*i]*q[i] for i in range(3));ai=sum(y[2*i+1]*q[i] for i in range(3))
      if not (ar or ai):continue
      raw=sum(x[2*i]*(ai*z[2*i]+ar*z[2*i+1])+x[2*i+1]*(ai*z[2*i+1]-ar*z[2*i]) for i in range(3))
      w=wk if mode=='receiving' else ((wk-k2(q)**s) if mode=='difference' else k2(q)**s)
      val+=w*raw
    ans[ia+ib+im]+=F(val,coeff[ia][0]*coeff[ib][0]*coeff[im][0])
 return ans
Tlow=tri('L','X','X');Tparts={j+m:tri('L',j,m) for j in bands for m in bands}
assert all(not any(Tparts['L'+m]) for m in bands)
assert Tlow==[sum(v[i] for v in Tparts.values()) for i in range(13)]
HH=tri('H','H','L',3);HM=tri('H','M','L',3);HL=tri('H','L','L',3)
assert not any(HL)
HHdiff=tri('H','H','L',3,'difference')
assert HHdiff==[2*x for x in HH]
# Pressure projection cancels exactly against each receiving Fourier coefficient because k·u_i(k)=0.
for a in coeff:verify(a)
def moment(b,j):
 out=[F(0)]*9
 for i,a in enumerate(maps[b]):
  for k,c in enumerate(maps[b]):
   v=sum(k2(p)**j*sum(x*y for x,y in zip(z,c[p])) for p,z in a.items() if p in c)
   out[i+k]+=F(v,coeff[i][0]*coeff[k][0])
 return out
mom={b:moment(b,0) for b in ('L','M','H','X')}
mom.update(H3=moment('H',3),M1=moment('M',1),Hr3=moment('Hr',6),Z=moment('X',1),A=moment('X',2),B=moment('X',3),H4=moment('X',4))
def ls(b,j,h):
 # coefficient Fourier l1 sum, exact outward square roots. Low all j coincide as |k|=1.
 return sum(sum(up(F(k2(k)**j*sum(vv*vv for vv in v),coeff[i][0]**2)) for k,v in a.items())*h**i for i,a in enumerate(maps[b]))
def polyint(a,l,h):return sum(x*(h**(i+1)-l**(i+1))/F(i+1) for i,x in enumerate(a))
def pair_low_err(gl,e0,e1,m,j):
 dl=3*e1
 return dl*m*j+(gl+dl)*(e0*m+(j+e0)*e0)
Ccomm=F(81,8)
astar=F(137,256);assert astar>F(1,4)

# Actual first slab birth t>0, not closed-interval strict positivity.
assert len(prev['rows'])==100 and prev['rows'][0]['dependency']==chain['rows'][0]['row_hash']
assert HH==dec(prev['polynomials']['HH']) and HM==dec(prev['polynomials']['HM'])
assert Tlow==dec(prev['polynomials']['low_receive'])
h=F(1,10000);assert F(chain['rows'][0]['start'])==0 and F(chain['rows'][0]['end'])==h
assert qfull['rows'][0]['record']=='all'
# Actual H3 error starts at exactly zero. Use endpoint-anchored residual r(t)=O(t^4)
# with a direct commutator Gronwall estimate, not the constant inherited slab radius.
# For mean-zero fields, sum |k|^-4<64, hence sum |p||u_p|<=8||u||H3.
# [Lambda³,a·grad]e symbol |k|³-|q|³ bounded by
# 6|p|(|p|²+|q|²), q derivative; convolution gives <=96||a||H3||e||H3.
# Direct ||Lambda³(e·grad v)||2<=32(||v||H3+||v||H4)||e||H3 from |k|³<=4(|p|³+|q|³).
# Test true error against Lambda³ e; transport skew, positive viscosity may be dropped in upper bound.
# d||e||H3/dt <= [96||u||H3+32(||v||H3+||v||H4)]||e||H3+||r||H3.
u3=F(prev['rows'][0]['U3_upper']['exact']);v3=uppernorm(mom['B'],F(0),h);v4=uppernorm(mom['H4'],F(0),h)
C=96*u3+32*(v3+v4);assert C*h<1
Kr=F(chain['segment_proofs'][0]['Kr'])
R1=list(d['R1']);assert len(R1)==9
assert all(x==0 for x in d['R1square'][:4]) and all(x==0 for x in R1[:4])
# Original full-no-truncation residual polynomial; support convention |k|<=2Kr from chain.
r3c=(2*Kr)**2*sum(R1[j]*h**(j-4) for j in range(4,len(R1)))
# Since exp(C h)<=1/(1-C h), true e_H3(t)<=c5*t^5 for all 0<=t<=h.
c5=r3c/(5*(1-C*h));eh=c5*h**5
assert c5>=0
# Explicit full-polynomial factors t^lead, exact integer coefficients previously verified.
# Reuse same low-HH commutator and HM support bounds. e_H1,e_L2<=e_H3 by mean zero.
n={k:uppernorm(v,F(0),h) for k,v in mom.items()}
gl=ls('L',1,h);ul=ls('L',0,h)
hhfactor=Ccomm*(3*n['H3']**2+(gl+3*eh)*(2*n['H3']+eh))
hmfactor=27*ul*n['M1']+(n['Hr3']+27*eh)*(3*n['M1']+ul+3*eh)
def factored(poly,errfactor):
 lead=next(i for i,x in enumerate(poly) if x)
 assert 0<lead<=5 and all(x==0 for x in poly[:lead])
 center=ip(poly[lead:],F(0),h)
 E=c5*h**(5-lead)*errfactor
 actual=[center[0]-E,center[1]+E]
 return dict(lead_order=lead,lead_coefficient=poly[lead],center_factor=center,error_factor_upper=E,actual_factor=actual,strict_positive_t_gt0=actual[0]>0)
total=addp(HH,HM)
assert total[0]==0 and total[1]==F(249,2)
out=dict(scope='same actual first record slab 0<t<=1/10000; at t=0 exact zero. Full degree4 original coefficient hashes, startup error anchored to exact initial state, no reset, spectral s3 only; no claim local projected F2 production sign or global theorem',checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],dependency=chain['rows'][0]['row_hash'],C=C,Ch=C*h,Kr=Kr,R3_residual_t4_upper=r3c,H3_error_t5_upper=c5,H3_error_at_h_upper=eh,U3_upper=u3,V3_upper=v3,V4_upper=v4,
 HH=factored(HH,hhfactor),HM=factored(HM,hmfactor),total=factored(total,hhfactor+hmfactor),exact_zero_at_t0=True,
 original_closed_slab=prev['rows'][0]['H_total_low_curvature'])
print('P4_ORIGIN_CURVATURE_BIRTH',json.dumps(enc(out)),flush=True)
json.dump(enc(out),open(sys.argv[6],'w'),sort_keys=True)
