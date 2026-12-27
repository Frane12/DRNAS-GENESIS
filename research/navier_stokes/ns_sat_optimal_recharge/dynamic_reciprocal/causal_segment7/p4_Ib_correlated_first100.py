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

# Correlated true moment source, not a separately certified pressure/deformation split.
# GENESIS exact anchored estimates on original [0,1/100] from 7d7bf347c6e3795fdec09c3b01945af4361b967d:
# e3<=268800 t^5, e4<=1275000 t^5. H5 upper available but not necessary for this lower-order Y' pairing.
assert len(chain['rows'])==len(dyn['rows'])==len(qfull['rows'])==2213 and len(prev['rows'])==100
def k2(k):return sum(i*i for i in k)
def deriv(c):return [orig.scale(a,F(i)) for i,a in enumerate(c) if i]
ct=deriv(coeff);ctt=deriv(ct)
def mom(a,b,j):
 out=[F(0)]*(len(a)+len(b)-1)
 for i,(da,ma) in enumerate(a):
  for k,(db,mb) in enumerate(b):
   val=sum(k2(p)**j*sum(x*y for x,y in zip(z,mb[p])) for p,z in ma.items() if p in mb)
   out[i+k]+=F(val,da*db)
 return out
M={j:mom(coeff,coeff,j) for j in range(4)}
Mt={j:mom(ct,ct,j) for j in range(2)};Mtt=mom(ctt,ctt,0)
def diffp(a):return [F(i)*a[i] for i in range(1,len(a))]
def prodp(a,b):
 z=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]+=x*y
 return z
Yp=scalep(diffp(M[1]),F(1,2));Yprimep=diffp(Yp)
Nap=addp(prodp(M[1],Yprimep),prodp(Yp,Yp),-4)
assert Yp[0]==F(7781,16000)
assert Nap[0]/M[1][0]==F(9605800493,1315200000)
nu=F(1,1000);chi0=M[0][0]*Yp[0]/(nu*M[1][0]**2);d00=M[0][0]**2/(2*nu**2*M[1][0]**3)
assert chi0==F(770319,18769)
assert (1-1/chi0)*d00*Nap[0]/M[1][0]==F(595587247242417375,2741054583941)
# Independent source t0 exact check. No reconstructing missing pressure signs from this identity.
def boundp(a,l,h):
 # Track correlated polynomial by centered expansion at rational midpoint and original interval evaluation.
 c=(l+h)/2;r=(h-l)/2
 shifted=[sum(a[k]*math.comb(k,j)*c**(k-j) for k in range(j,len(a))) for j in range(len(a))]
 m=shifted[0];err=sum(abs(x)*r**i for i,x in enumerate(shifted) if i)
 return inter(ip(a,l,h),[m-err,m+err])
def nupper(a,l,h):return up(max(F(0),boundp(a,l,h)[1]))
def normbound(a,l,h,e):
 C=boundp(a,l,h);n=up(max(F(0),C[1]));d=2*n*e+e**2
 return [max(F(0),C[0]-d),C[1]+d],d
def ls(a,j,h):
 return sum(sum(up(F(k2(k)**j*sum(vv*vv for vv in v),den**2)) for k,v in m.items())*h**i for i,(den,m) in enumerate(a))
def pol(a,h):return sum(F(x)*h**i for i,x in enumerate(a))
Kr=F(chain['segment_proofs'][0]['Kr']);R0=list(d['R0']);R1=list(d['R1'])
assert len(R0)==len(R1)==9 and all(x==0 for x in R0[:4]+R1[:4])
# Historical errors remain valid over entire parent slab. Independent anchored estimates can only tighten.
def cell(i,l,h):
 ch=chain['rows'][i];dr=dyn['rows'][i];qr=qfull['rows'][i];old=prev['rows'][i]
 assert ch['row_hash']==dr['dependency']==qr['dependency']==old['dependency'] and qr['record']=='all'
 hist=list(map(F,dr['poly_radii']))
 E3=min(hist[3],F(268800)*h**5);E4=F(1275000)*h**5
 E0,E1,E2=[min(hist[j],E3) for j in range(3)]
 V=[nupper(M[j],l,h) for j in range(4)];Vt=[nupper(Mt[j],l,h) for j in range(2)];Vtt=nupper(Mtt,l,h)
 # e =u−v, e_t=N(u,e)+N(e,v)−nu L e−r (N(a,b)=-P(a·∇b)).
 Vinf=ls(coeff,0,h);Ginf=ls(coeff,1,h);Vtinf=ls(ct,0,h)
 Uinf=Vinf+8*E2;GUinf=Ginf+8*E3;U3=V[3]+E3
 r0=pol(R0,h);r1=pol(R1,h);r2=2*Kr*r1
 rt0=sum(F(j)*R0[j]*h**(j-1) for j in range(4,len(R0)))
 # For H1 product rule, first derivative of advector and second of donor; Leray contraction.
 Et1=GUinf*E1+Uinf*E2+8*E3*V[1]+8*E2*V[2]+nu*E3+r1
 # ||Lambda² N(a,b)||2<=32 a3 b3 by Fourier weight and l1<8 H3.
 Et2=32*(U3+V[3])*E3+nu*E4+r2
 # True e_tt difference; use e_t infinity<=8 Et2 (mean-zero torus); no H5 inference.
 Ett0=Uinf*Et1+8*Et2*(V[1]+E1)+8*E2*Vt[1]+Vtinf*E1+nu*Et2+rt0
 U,dU=normbound(M[0],l,h,E0);Z,dZ=normbound(M[1],l,h,E1);assert U[0]>0 and Z[0]>0
 Yc=boundp(Yp,l,h);Ypc=boundp(Yprimep,l,h)
 dY=E1*Vt[1]+(V[1]+E1)*Et1
 dYp=(2*Vt[1]+Et1)*Et1+E2*Vtt+(V[2]+E2)*Ett0
 Y=addi(Yc,[-dY,dY]);Yprime=addi(Ypc,[-dYp,dYp])
 # Common numerator exact center polynomial Z_v Y'_v - 4Y_v² before absolute error.
 Nerr=dZ*maxabs(Ypc)+(V[1]**2+dZ)*dYp+4*(2*maxabs(Yc)*dY+dY*dY)
 N=addi(boundp(Nap,l,h),[-Nerr,Nerr])
 Ta=inter(div(N,Z),sub(Yprime,sc(div(sq(Y),Z),4)))
 chi=div(mul(U,Y),sc(sq(Z),nu))
 if chi[0]>1:xi=sub(iv(1),div(iv(1),chi));active='active'
 elif chi[1]<=1:xi=iv(0);active='inactive'
 else:xi=[F(0),max(F(0),1-1/chi[1])];active='undecided'
 d0=div(sq(U),sc(powi(Z,3),2*nu**2))
 Is=mul(mul(xi,d0),Ta)
 # α clock ds/dt=2nu Z/U, combine exact algebra before multiplication: Ib,t=xi*U/(nu Z²)*Ta.
 It=inter(mul(Is,sc(div(Z,U),2*nu)),mul(mul(xi,div(U,sc(sq(Z),nu))),Ta))
 return dict(index=i,start=l,end=h,dependency=ch['row_hash'],U=U,Z=Z,Y=Y,Yprime=Yprime,Talpha=Ta,Talpha_numerator=N,chi=chi,xi=xi,activation=active,I_b_s=Is,I_b_t=It,errors=dict(E0=E0,E1=E1,E2=E2,E3=E3,E4=E4,Et1=Et1,Et2=Et2,Ett0=Ett0,dY=dY,dYprime=dYp,Nerr=Nerr,r_t0=rt0))
leaves=[];slabs=[]
def hull(a,b):return [min(a[0],b[0]),max(a[1],b[1])]
def rec(i,l,h,depth=0):
 r=cell(i,l,h)
 I=r['I_b_t'];width=I[1]-I[0];mid=abs((I[0]+I[1])/2)
 # Split only sign ambiguity / substantial interval width; errors anchored at actual subinterval upper endpoint.
 if depth<3 and (r['activation']=='undecided' or sign(I)=='undecided' or width>max(F(1,100),mid/50)):
  c=(l+h)/2;return rec(i,l,c,depth+1)+rec(i,c,h,depth+1)
 return [r]
def sum_integral(rs,key):
 return [sum(r[key][j]*(r['end']-r['start']) for r in rs) for j in (0,1)]
def hull_rows(rs,k):
 return [min(r[k][0] for r in rs),max(r[k][1] for r in rs)]
for i in range(100):
 rs=rec(i,F(i,10000),F(i+1,10000));leaves+=rs
 keys=('U','Z','Y','Yprime','Talpha','Talpha_numerator','chi','xi','I_b_s','I_b_t')
 slab={k:hull_rows(rs,k) for k in keys}
 slab.update(index=i,dependency=rs[0]['dependency'],start=rs[0]['start'],end=rs[-1]['end'],subintervals=len(rs),signed_integral_I_b=sum_integral(rs,'I_b_t'),sign=sign(slab['I_b_t']),Talpha_sign=sign(slab['Talpha']),active=all(r['activation']=='active' for r in rs))
 slabs.append(slab)
assert len(slabs)==100
T=iv(0);pos=iv(0);negative=iv(0)
for r in leaves:
 dt=r['end']-r['start'];lo,hi=r['I_b_t']
 T=addi(T,sc([lo,hi],dt));pos=addi(pos,sc([max(F(0),lo),max(F(0),hi)],dt));negative=addi(negative,sc([max(F(0),-hi),max(F(0),-lo)],dt))
T=inter(T,sub(pos,negative))
keys=('Y','Yprime','Talpha','chi','xi','I_b_s','I_b_t')
summary=dict(slabs=len(slabs),adaptive_subintervals=len(leaves),counts=interval_signs(slabs,keys),ranges={k:[min(r[k][0] for r in slabs),max(r[k][1] for r in slabs)] for k in keys},
 active_slabs=sum(r['active'] for r in slabs),signed_integral_I_b=T,positive_integral=pos,negative_magnitude_integral=negative,
 first=slabs[0],last=slabs[-1],origin=dict(Y=Yp[0],Yprime=Yprimep[0],Talpha=Nap[0]/M[1][0],chi=chi0,I_b_s=(1-1/chi0)*d00*Nap[0]/M[1][0]))
print('P4_ACTUAL_CORRELATED_IB_FIRST100_SUMMARY',json.dumps(enc(summary)),flush=True)
json.dump(enc(dict(scope='same actual first100 periodic records, full original degree4 coefficient hashes, anchored GENESIS H3/H4 and true residual derivative/NS error, correlated Y/Yprime/Talpha polynomial numerator, combined physical source only not individual pressure/viscosity split, no global R3 conclusion',checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],summary=summary,slabs=slabs,subintervals=leaves)),open(sys.argv[6],'w'),sort_keys=True)
