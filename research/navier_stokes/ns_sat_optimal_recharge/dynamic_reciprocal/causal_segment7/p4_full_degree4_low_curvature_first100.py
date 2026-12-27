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
rows=[];E4=F(0);V4=F(0);U3max=F(0);Zmin=None;R1max=F(0);R2max=F(0)
V1diff=F(0);U4coarse=F(0)
for i,(ch,dr,qr,old) in enumerate(zip(chain['rows'][:100],dyn['rows'][:100],qfull['rows'][:100],prev['rows'])):
 assert ch['row_hash']==dr['dependency']==qr['dependency']==old['dependency'] and dr['index']==qr['index']==old['index']==i
 assert qr['record']=='all' and qr['Zprime_sign']=='positive'
 l,h=F(ch['start']),F(ch['end']);dt=h-l
 e0,e1,e2,e3=map(F,dr['poly_radii']) # full original degree-four center error, not affine tail.
 n={k:uppernorm(v,l,h) for k,v in mom.items()}
 gl=ls('L',1,h);ul=ls('L',0,h);dl=3*e1;actualgl=gl+dl
 low=aroundp(Tlow,l,h,pair_low_err(gl,e0,e1,n['X'],n['X']))
 parts={k:iv(0) if k[0]=='L' else aroundp(v,l,h,pair_low_err(gl,e0,e1,n[k[1]],n[k[0]])) for k,v in Tparts.items()}
 agg=iv(0)
 for v in parts.values():agg=addi(agg,v)
 low=inter(low,agg)
 herr=Ccomm*(dl*n['H3']**2+(gl+dl)*(2*n['H3']*e3+e3**2))
 hh=aroundp(HH,l,h,herr);er=27*e3;eu=3*e0
 hmerr=er*ul*n['M1']+(n['Hr3']+er)*(eu*n['M1']+(ul+eu)*e1)
 hm=aroundp(HM,l,h,hmerr)
 # A posteriori *error-equation* H4 L² time estimate, not pointwise H4 or new physical resource.
 # Fourier |k|² <=2(|p|²+|q|²), zero mean and lattice bound give
 # ||Lambda² N(a,b)||2<=32||a||dotH3 ||b||dotH3.
 # d/dt ||e||H3² + nu||e||H4² <= nu^-1 (32(u3+v3)e3+R2)^2.
 # Initial error exactly zero. Integrate entire prefix once, no resetting at slabs.
 v3=n['B'];u3=v3+e3;R2=F(dr['r2']);R2max=max(R2max,R2);U3max=max(U3max,u3)
 source=32*(v3+u3)*e3+R2
 E4+=dt*source**2/nu**2
 V4+=polyint(mom['H4'],l,h)
 U4coarse=2*(E4+V4) # true integral ||u||H4² <=2 difference+2 center.
 Z=deltaiv(mom['Z'],l,h,e1);A=deltaiv(mom['A'],l,h,e2);B=deltaiv(mom['B'],l,h,e3)
 assert Z[0]>0;Zmin=Z[0] if Zmin is None else min(Zmin,Z[0])
 # Use independent actual first100 F quotient enclosure for low strain contribution.
 F1,F2=(dec(old['F'][str(j)]['F']) for j in (1,2))
 # Exact same-order low longitudinal forcing cancels in material projection identities.
 # Derivatives of low velocity through order3 have same Fourier bound at |p|=1.
 low1=4*actualgl*F1[1]+2*actualgl*up(F1[1]*Z[1])
 low2=6*actualgl*F2[1]+6*actualgl*up(F2[1]*A[1])+2*actualgl*up(F2[1]*Z[1])
 rows.append(dict(index=i,start=l,end=h,dependency=ch['row_hash'],low_receive=low,low_export=neg(low),low_pairs=parts,HH_low_curvature=hh,HM_low_curvature=hm,H_total_low_curvature=addi(hh,hm),historical_poly_radii=[e0,e1,e2,e3],R2_upper=R2,U3_upper=u3,prefix_error_H4_square_upper=E4,prefix_center_H4_square=V4,prefix_actual_H4_square_upper=U4coarse,Z=Z,A=A,B=B,F1=F1,F2=F2,P_low1=[-low1,low1],P_low2=[-low2,low2]))
assert len(rows)==100 and E4>=0 and V4>=0
# Integrated full unweighted material F_j bounds. H3 controls R_i,R_ij, but H4
# L² time controls F2 projection exchange/gradient and viscous square; never H4 pointwise from H3.
T=F(1,100);m=U3max;I4=U4coarse;z=Zmin
# H1->L4 periodic: Hausdorff-Young + sum|k|^-4<64 => <=3 H1.
# R1<=24m², R2<=59m² by product rule/Sobolev. ||H_i||2,||H_ij||2<=m.
prod1=48*m**3*T;prod2=118*m**3*T
# Z·N=0 cancels normal nu|grad N|²N. ||grad N||<=|grad omega|/sqrt(a).
ex1=16*m**3*T+4*nu/astar*81*m**4*T
ex2=16*m**3*T+256*nu/astar*m*m*I4
# For j1 use H1->L4 and 1/sqrt(a)<=2; for j2 grad omega inf<=8 H4.
mix1=4*nu*18*m*m*(m+18*m*m)*T
mix2=64*nu*m*(1+16*m)*I4
diff1=2*nu*(m+36*m*m)**2*T
diff2=2*nu*(1+32*m)**2*I4
# Fixed epsilon=1 normalized density. Coarse rigorous W migration from actual H3 and integrated H4.
# W=b−B, b=log(1+rho), B=mean(rho b), |W|<=gmax since mean rho=1.
gmax=64*m*m/z;Rgrad=48*m*m/z
Rlap=68*m*m/z+Rgrad**2
kbar=8*m+nu*m*m/z
gnorm=(64*m**3+9*nu*m*m)/z+kbar*8*m*m/z
Bprime=2*nu*Rgrad**2+2*(gmax+1)*gnorm
Wflow=2*nu*Rlap+nu*Rgrad**2+2*gnorm+Bprime
mig1=Wflow*9*m*m*T;mig2=Wflow*9*I4
bounds=dict(U3max=m,Zmin=z,actual_H4_L2time_square_upper=I4,error_H4_L2time_square_upper=E4,center_H4_L2time_square=V4,R2max=R2max,
 F1=dict(production=[-prod1,prod1],exchange=[-ex1,ex1],projection_gradient=[-mix1,mix1],viscous=[-diff1,F(0)],W_migration=[-mig1,mig1]),
 F2=dict(production=[-prod2,prod2],exchange=[-ex2,ex2],projection_gradient=[-mix2,mix2],viscous=[-diff2,F(0)],W_migration=[-mig2,mig2]),
 W_inf_upper=gmax,Wflow_L2_upper=Wflow,
 W_weighted_viscous=dict(F1=[-gmax*diff1/z,gmax*diff1/z],F2=[-gmax*diff2/z,gmax*diff2/z]),
 weighted_migration=dict(F1=[-mig1/z,mig1/z],F2=[-mig2/z,mig2/z]),
 normalization_bound=2*kbar*gmax*m*m*T/z)
for j,prod,ex,mix,di in [(1,prod1,ex1,mix1,diff1),(2,prod2,ex2,mix2,diff2)]:
 key='F'+str(j);old0=dec(prev['initial']['F'][str(j)]['F']);end=rows[-1][key]
 bounds[key]['actual_storage_change']=inter(sub(end,old0),[-prod-ex-mix-di,prod+ex+mix])
 bounds[key]['weighted_production']=[-gmax*prod/z,gmax*prod/z]
 bounds[key]['weighted_exchange']=[-gmax*ex/z,gmax*ex/z]
 bounds[key]['weighted_projection_gradient']=[-gmax*mix/z,gmax*mix/z]
keys=('low_receive','low_export','HH_low_curvature','HM_low_curvature','H_total_low_curvature','P_low1','P_low2')
summary=dict(counts=interval_signs(rows,keys),ranges={k:[min(r[k][0] for r in rows),max(r[k][1] for r in rows)] for k in keys},
 integrals={k:[sum(r[k][j]*(r['end']-r['start']) for r in rows) for j in range(2)] for k in keys},
 material_bounds=bounds)
print('FULL_P4_LOW_CURVATURE_SUMMARY',json.dumps(enc(summary)),flush=True)
json.dump(enc(dict(scope='same actual first100 periodic records, full degree4 coefficient hashes match original, exact low-receiver and low-mediator HH/HM contractions, H4 integrated error a posteriori bound only, material component signed gross bounds not exact pointwise contractions, no R3 transfer or new physical debit',checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],summary=summary,rows=rows,polynomials=dict(low_receive=Tlow,low_pairs=Tparts,HH=HH,HM=HM,H4_moment=mom['H4']))),open(sys.argv[6],'w'),sort_keys=True)
