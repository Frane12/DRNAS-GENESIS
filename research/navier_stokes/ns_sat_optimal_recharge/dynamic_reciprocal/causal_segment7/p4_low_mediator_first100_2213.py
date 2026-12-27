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

# Predeclared unit low donor, separated high receiver |k|>2; middle remainder.
# Raw mean-normalized torus velocity energy convention E=||u||²/2.
U0=initial();verify(U0);N0=projection(raw(U0,U0));U1=coeffsum([(*N0,F(1)),(*diffusion(U0),F(1))]);verify(U1)
u0,u1=convmap(U0),convmap(U1);u=[[u0[i],u1[i]] for i in range(3)]
def band(k):
 k2=sum(x*x for x in k)
 return 'L' if k2<=1 else ('M' if k2<=4 else 'H')
bands=('L','M','H')
def filt(u,pred):return [[{k:v for k,v in a.items() if pred(k)} for a in p] for p in u]
ub={b:filt(u,lambda k:band(k)==b) for b in bands}
def adv(a,b):
 out=[]
 for p in b:
  v=[{}]
  for j in range(3):v=pa(v,pp(a[j],pd(p,j)))
  out.append(v)
 return out
def weight(u,s):
 return [[{k:(x*sum(i*i for i in k)**s,y*sum(i*i for i in k)**s) for k,(x,y) in a.items() if any(k)} for a in p] for p in u]
def project(p):
 # Exact Leray P_k, full newly generated Fourier support.
 out=[[{} for _ in range(len(p[0]))] for _ in range(3)]
 n=max(map(len,p));out=[[{} for _ in range(n)] for _ in range(3)]
 for t in range(n):
  keys=set().union(*(set(x[t]) if t<len(x) else set() for x in p))
  for k in keys:
   q=[x[t].get(k,(F(0),F(0))) if t<len(x) else (F(0),F(0)) for x in p];den=sum(i*i for i in k)
   r=sum(k[i]*q[i][0] for i in range(3));s=sum(k[i]*q[i][1] for i in range(3))
   for j in range(3):
    v=(q[j][0]-F(k[j],den)*r,q[j][1]-F(k[j],den)*s) if den else q[j]
    if any(v):out[j][t][k]=v
 return out
def ptrim(p):
 while len(p)>1 and not p[-1]:p.pop()
 return p
def eq(a,b):return not any(addp(a,b,-1))
def trans(i,j,m,s=0):
 a=weight(ub[i],s) if s else ub[i];b=adv(ub[m],ub[j])
 raw=scalep(pvn(a,b),-1);pr=scalep(pvn(a,project(b)),-1)
 assert eq(raw,pr) # pressure longitudinal component annihilated exactly on solenoidal receiver.
 return raw
Tp={}
for i in bands:
 for j in bands:
  for m in bands:Tp[i+j+m]=trans(i,j,m)
for i in bands:
 for j in bands:
  for m in bands:assert not any(addp(Tp[i+j+m],Tp[j+i+m]))
Tlow=scalep(pvn(ub['L'],adv(u,u)),-1)
Tsum=[F(0)]
for j in bands:
 for m in bands:Tsum=addp(Tsum,Tp['L'+j+m])
assert eq(Tlow,Tsum)
N1=projection(coeffsum([(*raw(U0,U1),F(1)),(*raw(U1,U0),F(1))]));N2=projection(raw(U1,U1))
Ncoeff=[convmap(x) for x in [N0,N1,N2]];N=[[r[i] for r in Ncoeff] for i in range(3)]
assert eq(Tlow,pvn(ub['L'],N))
HHL=trans('H','H','L',3);HML=trans('H','M','L',3);HLL=trans('H','L','L',3);assert not any(HLL)
# Pair antisym commutator exact: 2T=<u_H,A_L L^3u_H - L^3 A_L u_H>.
assert eq(scalep(HHL,2),addp(pvn(ub['H'],adv(ub['L'],weight(ub['H'],3))),pvn(weight(ub['H'],3),adv(ub['L'],ub['H'])),-1))
Gr,S,w,q,J,Hp,Hw=pstrech(u)
dw=pg(w);ddw=pg(dw)
norms={b:pvn(ub[b],ub[b]) for b in bands}
norms['U']=pvn(u,u);norms['Z']=pvn(w,w);norms['A']=pvn(dw,dw);norms['B']=pvn(ddw,ddw);norms['H3']=pvn(ub['H'],weight(ub['H'],3))
norms['M1']=pvn(pg(ub['M']),pg(ub['M']))
Hr=filt(ub['H'],lambda k:sum(x*x for x in k)<=9);norms['Hr3']=pvn(weight(Hr,3),weight(Hr,3))
assert norms['U'][0]==F(99,16) and norms['Z'][0]==F(137,16) and norms['A'][0]==F(219,16) and norms['B'][0]==F(401,16)
astar=norms['Z'][0]/16
# Spatial quotient numerator for true F_j = (astar |D^j omega|²+|omega cross D^j omega|²)/(|omega|²+astar).
# Independent longitudinal-dot complement supplies another bound. Exact polynomial numerator integrals only.
def dot(a,b):
 out=[{}]
 for i in range(3):out=pa(out,pp(a[i],b[i]))
 return out
def cross(a,b):return [pa(pp(a[1],b[2]),pp(a[2],b[1]),-1),pa(pp(a[2],b[0]),pp(a[0],b[2]),-1),pa(pp(a[0],b[1]),pp(a[1],b[0]),-1)]
Dgroups={1:[[pd(w[i],j) for i in range(3)] for j in range(3)],2:[[pd(pd(w[i],j),k) for i in range(3)] for j in range(3) for k in range(3)]}
cross2={};dot2={}
for j,groups in Dgroups.items():
 cs=[x for g in groups for x in cross(w,g)];ds=[dot(w,g) for g in groups]
 cross2[j]=pvn(cs,cs);dot2[j]=pvn(ds,ds)
# Exact wave-polynomial equality of numerator decomposition (each cross²+dot²=|omega|²|D^j omega|²).
for j,groups in Dgroups.items():
 W2=dot(w,w);D2=[{}]
 for g in groups:D2=pa(D2,dot(g,g))
 assert eq(addp(cross2[j],dot2[j]),pn(W2,D2)) # Parseval integral of product of real fields.
def quotient_bounds(A,C,D,W2):
 num=addi(sc(A,astar),C);den=addi(iv(astar),W2)
 low=num[0]/den[1];high=num[1]/den[0]
 f=inter([low,high],[max(F(0),A[0]-D[1]/astar),A[1]-D[0]/den[1]])
 f=inter(f,[astar*A[0]/den[1],A[1]]);return f,num,den
def abs_upper(a):return max(map(abs,a))
def pair_low_err(gl,e0,e1,m,j):
 # Integrate by parts onto fixed low receiver; no derivative order loss.
 dl=3*e1
 return dl*m*j+(gl+dl)*(e0*m+(j+e0)*e0)
# 6/2*(3/2)^3=81/8: low mediator HH pair antisym, |k|,|q|>2, |p|<=1.
Ccomm=F(81,8)
checkpoint=json.load(open(sys.argv[1]));payload=checkpoint.pop('payload_sha256');assert digest(checkpoint)==payload
assert checkpoint['initial_hash']==hash_map(U0)
chain=json.load(open(sys.argv[2]));dyn=json.load(open(sys.argv[3]));qfull=json.load(open(sys.argv[4]))
assert chain['checkpoint_payload']==payload==dyn['checkpoint_payload']==qfull['checkpoint_payload'] and chain['terminal_hash']==dyn['chain_terminal']==qfull['chain_terminal']
assert len(chain['rows'])==len(dyn['rows'])==len(qfull['rows'])==2213
seg=dec(checkpoint['accepted_state'])['segments'][0];d=seg['data']
assert seg['start']==0 and seg['center_input_hash']==checkpoint['initial_hash'] and d['degree']==4
assert d['mode']=='full_no_spatial_truncation' and d['R0square'][0]==d['R1square'][0]==0
if 'coeff_hashes' in d:assert d['coeff_hashes'][1]==hash_map(U1)
L0,L1,L2=d['M0l1'];Kv=chain['segment_proofs'][0]['Kv']
rem=list(d['tail_remainder_coeff']);rem.append(2*Kv*rem[2])
def tailchange(L,h):return sum(L[i]*h**i for i in range(2,len(L)))
def solid(x):return {b:[len(p) for p in x[b]] for b in bands}
rows=[];scheme={'low':'0<|k|<=1','middle':'1<|k|<=2','high':'|k|>2'}
for ix,(ch,dr,qr) in enumerate(zip(chain['rows'][:seg['steps']],dyn['rows'][:seg['steps']],qfull['rows'][:seg['steps']])):
 assert ch['segment']==dr['segment']==0 and ch['row_hash']==dr['dependency']==qr['dependency'] and dr['index']==qr['index']==ix
 assert qr['record']=='all' and qr['Zprime_sign']=='positive'
 l,h=F(ch['start']),F(ch['end']);assert h-l==F(1,10000)
 E,Xe,Yh,Wh=map(F,ch['within_bounds']);Yh=min(Yh,F(dr['Y']));Wh=min(Wh,F(dr['W']))
 errs=[E+rem[0]*h**5,Xe+rem[1]*h**5,Yh+rem[2]*h**5,Wh+rem[3]*h**5]
 dU=tailchange(L0,h)+errs[0];d1=tailchange(L1,h)+errs[1];d2=tailchange(L2,h)+errs[2];d3=2*Kv*tailchange(L2,h)+errs[3]
 dInf=tailchange(L1,h)+8*errs[3];dInfU=tailchange(L0,h)+8*errs[3]
 n={k:uppernorm(v,l,h) for k,v in norms.items()}
 gl=sl1(pg(ub['L']),h);ul=sl1(ub['L'],h);omega_sup=L1[0]+L1[1]*h+dInf
 # Actual low E-source, pairwise receiver L donor middle/high, and all mediators.
 Tivs={}
 for j in bands:
  for m in bands:
   key='L'+j+m
   Tivs[key]=iv(0) if j=='L' else aroundp(Tp[key],l,h,pair_low_err(gl,dU,d1,n[m],n[j]))
 total=aroundp(Tlow,l,h,pair_low_err(gl,dU,d1,n['U'],n['U']))
 tsum=iv(0)
 for v in Tivs.values():tsum=addi(tsum,v)
 total=inter(total,tsum)
 low_out=neg(total)
 # HH low-mediated curvature: commutator controls H3 error, not H4.
 dl=3*d1;Hn=n['H3'];hherr=Ccomm*(dl*Hn**2+(gl+dl)*(2*Hn*d3+d3*d3))
 HH=aroundp(HHL,l,h,hherr)
 # HM low mediator: receiving |k|<=3 exact support, so ||L^3 e_H,<=3||2<=27 ||L^(3/2)e||2.
 er=27*d3;eu=3*dU;em=d1;rn=n['Hr3'];mn=n['M1']
 hmerr=er*ul*mn+(rn+er)*(eu*mn+(ul+eu)*em)
 HM=aroundp(HML,l,h,hmerr)
 Htotal=addi(HH,HM)
 Z=deltaiv(norms['Z'],l,h,d1);A=deltaiv(norms['A'],l,h,d2);B=deltaiv(norms['B'],l,h,d3)
 assert Z[0]>0
 Fbounds={}
 for j,N,e in [(1,A,d2),(2,B,d3)]:
  en=n['A' if j==1 else 'B'];cerr=dInf*en+omega_sup*e
  c2=deltaiv(cross2[j],l,h,cerr);d2i=deltaiv(dot2[j],l,h,cerr)
  fj,num,den=quotient_bounds(N,c2,d2i,[F(0),omega_sup**2])
  Fbounds[str(j)]=dict(F=fj,F_over_Z=div(fj,Z),cross_numerator=c2,longitudinal_numerator=d2i,transverse_numerator=num,denominator_pointwise=den,raw_derivative_norm=N)
 row=dict(index=ix,dependency=ch['row_hash'],start=l,end=h,Z=Z,A=A,B=B,low_receive=total,low_export=low_out,low_pairs=Tivs,HH_low_curvature=HH,HM_low_curvature=HM,H_total_low_curvature=Htotal,high_L_from_L_exact_zero=True,omega_inf_upper=omega_sup,F=Fbounds)
 rows.append(row)
assert len(rows)==100
# All exact t0 polynomials, retain actual quotient bounds via exact initial omega cap.
init=dict(low_receive=Tlow[0],low_export=-Tlow[0],low_pairs={k:v[0] for k,v in Tp.items() if k[0]=='L'},HH_low_curvature=HHL[0],HM_low_curvature=HML[0],H_total_low_curvature=HHL[0]+HML[0],astar=astar,band_support={b:[sorted({k for p in ub[b] for k in p[t]}) for t in (0,1)] for b in bands},F={})
for j,k in [(1,'A'),(2,'B')]:
 fj,num,den=quotient_bounds(iv(norms[k][0]),iv(cross2[j][0]),iv(dot2[j][0]),[F(0),L1[0]**2])
 init['F'][str(j)]=dict(F=fj,F_over_Z=div(fj,iv(norms['Z'][0])),cross_numerator=cross2[j][0],longitudinal_numerator=dot2[j][0],transverse_numerator=num,denominator_pointwise=den)
keys=('low_receive','low_export','HH_low_curvature','HM_low_curvature','H_total_low_curvature')
summary=dict(counts=interval_signs(rows,keys),ranges={k:[min(r[k][0] for r in rows),max(r[k][1] for r in rows)] for k in keys},
 integrals={k:[sum(r[k][j]*(r['end']-r['start']) for r in rows) for j in range(2)] for k in keys},
 F_ranges={j:{k:[min(r['F'][j][k][0] for r in rows),max(r['F'][j][k][1] for r in rows)] for k in ('F','F_over_Z','cross_numerator','longitudinal_numerator','transverse_numerator')} for j in ('1','2')})
print('P4_LOW_MEDIATOR_T0',json.dumps(enc(init)),flush=True)
print('P4_LOW_MEDIATOR_FIRST100',json.dumps(enc(summary)),flush=True)
json.dump(enc(dict(scope='same actual first100 periodic record slabs; exact affine trilinear Fourier coefficients and historical error; F quotient bounded via full numerator and denominator, not exact spatial quotient quadrature; no late extrapolation or R3 conclusion',scheme=scheme,checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],initial=init,polynomials=dict(low_receive=Tlow,all_transfers=Tp,HH_low_curvature=HHL,HM_low_curvature=HML,cross2={str(k):v for k,v in cross2.items()},dot2={str(k):v for k,v in dot2.items()}),summary=summary,rows=rows)),open(sys.argv[5],'w'),sort_keys=True)
