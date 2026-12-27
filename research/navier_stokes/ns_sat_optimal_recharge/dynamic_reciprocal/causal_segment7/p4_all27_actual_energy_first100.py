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

# Prior full-degree4 low-receiver owner artifact supplies exact old intervals.
assert len(prev['rows'])==100 and len(chain['rows'])==len(dyn['rows'])==len(qfull['rows'])==2213
# Exactly 26 nonzero middle modes, |k|² in {2,3,4}; grad error bound sqrt26<6.
assert sum(1 for i in range(-2,3) for j in range(-2,3) for k in range(-2,3) if 1<k2((i,j,k))<=4)==26
# Only three missing forward entries. Reverse follows exact div-free skew at every true time.
MH={m:tri('M','H',m) for m in bands}
def moment(b,j):
 out=[F(0)]*9
 for i,a in enumerate(maps[b]):
  for k,c in enumerate(maps[b]):
   v=sum(k2(p)**j*sum(x*y for x,y in zip(z,c[p])) for p,z in a.items() if p in c)
   out[i+k]+=F(v,coeff[i][0]*coeff[k][0])
 return out
mom={b:moment(b,0) for b in bands}
def ls(b,j,h):
 return sum(sum(up(F(k2(k)**j*sum(vv*vv for vv in v),coeff[i][0]**2)) for k,v in a.items())*h**i for i,a in enumerate(maps[b]))
def middle_pair_err(gl,e0,e1,m,j):
 dl=6*e1
 return dl*m*j+(gl+dl)*(e0*m+(j+e0)*e0)
rows=[];keys=[i+j+m for i in bands for j in bands for m in bands]
# Full degree4 polynomial channel ledger: prior 9 low receiver plus reverse, same-band zero, and missing M-H three.
polys={}
for i in bands:
 for j in bands:
  for m in bands:
   k=i+j+m
   if i==j:polys[k]=[F(0)]*13
   elif i=='L':polys[k]=dec(prev['polynomials']['low_pairs'][j+m])
   elif j=='L':polys[k]=[-x for x in dec(prev['polynomials']['low_pairs'][i+m])]
   elif i=='M' and j=='H':polys[k]=MH[m]
   else:assert i=='H' and j=='M';polys[k]=[-x for x in MH[m]]
for i in bands:
 for j in bands:
  for m in bands:assert all(x+y==0 for x,y in zip(polys[i+j+m],polys[j+i+m]))
assert len(polys)==27 and all(len(v)==13 for v in polys.values())
for i,(ch,dr,qr,old) in enumerate(zip(chain['rows'][:100],dyn['rows'][:100],qfull['rows'][:100],prev['rows'])):
 assert ch['row_hash']==dr['dependency']==qr['dependency']==old['dependency'] and dr['index']==qr['index']==old['index']==i
 assert qr['record']=='all' and qr['Zprime_sign']=='positive'
 l,h=F(ch['start']),F(ch['end']);assert l==F(i,10000) and h==F(i+1,10000)
 e0,e1,e2,e3=map(F,dr['poly_radii'])
 n={k:uppernorm(v,l,h) for k,v in mom.items()}
 gm=ls('M',1,h)
 forward={m:aroundp(MH[m],l,h,middle_pair_err(gm,e0,e1,n[m],n['H'])) for m in bands}
 vals={}
 for r in bands:
  for j in bands:
   for m in bands:
    k=r+j+m
    if r==j:vals[k]=iv(0)
    elif r=='L':vals[k]=dec(old['low_pairs'][j+m])
    elif j=='L':vals[k]=neg(dec(old['low_pairs'][r+m]))
    elif r=='M' and j=='H':vals[k]=forward[m]
    else:vals[k]=neg(forward[m])
 for r in bands:
  for j in bands:
   for m in bands:assert vals[r+j+m]==neg(vals[j+r+m])
 rows.append(dict(index=i,start=l,end=h,dependency=ch['row_hash'],actual_transfer=vals,signs={k:sign(v) for k,v in vals.items()},middle_grad_inf_upper=gm+6*e1,historical_error=[e0,e1,e2,e3]))
assert len(rows)==100
summary=dict(counts={k:{s:sum(r['signs'][k]==s for r in rows) for s in ('positive','negative','zero','undecided')} for k in keys},
 integrals={k:[sum(r['actual_transfer'][k][j]*(r['end']-r['start']) for r in rows) for j in range(2)] for k in keys},
 ranges={k:[min(r['actual_transfer'][k][0] for r in rows),max(r['actual_transfer'][k][1] for r in rows)] for k in keys})
for r in bands:
 for j in bands:
  for m in bands:assert summary['integrals'][r+j+m]==neg(summary['integrals'][j+r+m])
print('ALL27_ACTUAL_DEGREE4_SUMMARY',json.dumps(enc(summary)),flush=True)
json.dump(enc(dict(scope='actual first100 periodic records, full original degree4 coefficient identities, all27 true signed energy intervals; three M<-H direct and exact reverse, previous full-degree4 low receiver preserved, no new energy debit or curvature signs inferred',checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],summary=summary,polynomials=polys,rows=rows)),open(sys.argv[6],'w'),sort_keys=True)
