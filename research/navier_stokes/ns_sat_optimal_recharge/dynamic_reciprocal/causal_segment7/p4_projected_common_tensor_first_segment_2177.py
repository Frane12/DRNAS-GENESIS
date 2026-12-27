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
U0=initial();verify(U0);U1=coeffsum([(*projection(raw(U0,U0)),F(1)),(*diffusion(U0),F(1))]);verify(U1)
u0,u1=convmap(U0),convmap(U1);u=[[u0[i],u1[i]] for i in range(3)]
Grad,S,w,q,J,Hp,Hw=pstrech(u)
Ftensor,pgp=tensorF(u,Grad,w)
assert all(polyzero(pa(x,pa(y,z,2*nu),-1)) for x,y,z in zip(pdiv(Ftensor),Hw,J)), 'incorrect tensor orientation/divergence'
QF=projectrow(Ftensor)
assert all(polyzero(pa(x,y,-1)) for x,y in zip(pdiv(QF),pdiv(Ftensor)))
assert all(polyzero(pa(x,y,-1)) for x,y in zip(projectrow(QF),QF))
G=pgradinv(w);Wq=pgradinv(q)
assert all(not any(x.get((0,0,0),(0,0))) for y in q for x in y)
assert all(polyzero(pa(x,y)) for x,y in zip(pdiv(G),w))
assert all(polyzero(pa(x,y)) for x,y in zip(pdiv(Wq),q))
polys=dict(U=pvn(u,u),Z=pvn(w,w),A=pvn(pg(w),pg(w)),P=pvn(w,q),q2=pvn(q,q),QF2=pvn(QF,QF),Wq2=pvn(Wq,Wq),G2=pvn(G,G),F_G=pvn(QF,G),W_G=pvn(Wq,G),F_W=pvn(QF,Wq),F2=pvn(Ftensor,Ftensor))
def ptrim(p):
 while len(p)>1 and not p[-1]:p.pop()
 return p
assert ptrim(polys['U'][:])==ptrim(polys['G2'][:]), 'G²=U'
r={k:v[0] for k,v in polys.items()};Uref,Zref,Aref,P=r['U'],r['Z'],r['A'],r['P'];p=P/Zref;Y=P-nu*Aref
assert (Uref,Zref,Aref,P)==(F(99,16),F(137,16),F(219,16),F(1,2))
V=r['q2']-P**2/Zref
# H=projection off G of Wq−pG, pG cancels exactly, no p division.
Fperp2=r['QF2']-r['F_G']**2/Uref;H2=r['Wq2']-r['W_G']**2/Uref;HF=r['F_W']-r['W_G']*r['F_G']/Uref
assert V>0 and H2>0 and Fperp2>=0
gamma=HF/H2;Fr2=Fperp2-HF**2/H2;assert Fr2>=0
# Explicit tensor subtraction audit, independent from Gram representation.
FC=[x[0] for x in QF];g=[x[0] for x in G];wq=[x[0] for x in Wq]
HF0=[add(x,y,-r['W_G']/Uref) for x,y in zip(wq,g)]
FP0=[add(x,y,-r['F_G']/Uref) for x,y in zip(FC,g)]
FR0=[add(x,y,-gamma) for x,y in zip(FP0,HF0)]
assert vin(HF0,g)==vin(FP0,g)==vin(FR0,HF0)==0
assert norm2(HF0)==H2 and norm2(FP0)==Fperp2 and norm2(FR0)==Fr2 and vin(FP0,HF0)==HF
# Div(γH)==γ(-q+<W,G>/U*ω); <v,ω>=0, hence exact γV channel.
w0=[x[0] for x in w];q0=[x[0] for x in q];v0=[add(x,y,-p) for x,y in zip(q0,w0)]
divFP=[x[0] for x in pdiv([[x] for x in FP0])];divFR=[x[0] for x in pdiv([[x] for x in FR0])]
direct=-vin(v0,divFP);residual=-vin(v0,divFR)
assert direct==gamma*V+residual
init=dict(U=Uref,Z=Zref,A=Aref,P=P,p=p,Y=Y,V=V,H2=H2,Fperp2=Fperp2,HF=HF,gamma=gamma,gammaV=gamma*V,p_minus_gamma=p-gamma,damping_V=(p-gamma)*V,Fr2=Fr2,direct_force=direct,residual_force=residual,raw=r)
print('PROJECTED_COMMON_T0_EXACT',json.dumps(enc(init)),flush=True)

checkpoint=json.load(open(sys.argv[1]));payload=checkpoint.pop('payload_sha256');assert digest(checkpoint)==payload
assert checkpoint['initial_hash']==hash_map(U0)
chain=json.load(open(sys.argv[2]));dyn=json.load(open(sys.argv[3]))
assert chain['checkpoint_payload']==payload==dyn['checkpoint_payload'] and chain['terminal_hash']==dyn['chain_terminal']
seg=dec(checkpoint['accepted_state'])['segments'][0];d=seg['data']
assert seg['start']==0 and seg['center_input_hash']==checkpoint['initial_hash'] and d['degree']==4
assert d['mode']=='full_no_spatial_truncation' and d['R0square'][0]==d['R1square'][0]==0
if 'coeff_hashes' in d:assert d['coeff_hashes'][1]==hash_map(U1)
L0,L1,L2=d['M0l1'];Kv=chain['segment_proofs'][0]['Kv']
rem=list(d['tail_remainder_coeff']);rem.append(2*Kv*rem[2])
def tailchange(L,h):return sum(L[i]*h**i for i in range(2,len(L)))
rows=[]
for ix,(ch,dr) in enumerate(zip(chain['rows'][:seg['steps']],dyn['rows'][:seg['steps']])):
 assert ch['segment']==dr['segment']==0 and ch['row_hash']==dr['dependency'] and dr['index']==ix
 l,h=F(ch['start']),F(ch['end']);assert h-l==F(1,10000)
 E,X,Yh,Wh=map(F,ch['within_bounds']);Yh=min(Yh,F(dr['Y']));Wh=min(Wh,F(dr['W']))
 errs=[E+rem[0]*h**5,X+rem[1]*h**5,Yh+rem[2]*h**5,Wh+rem[3]*h**5]
 dU=tailchange(L0,h)+errs[0];d1=tailchange(L1,h)+errs[1];d2=tailchange(L2,h)+errs[2];d3=2*Kv*tailchange(L2,h)+errs[3]
 dInf=tailchange(L1,h)+8*errs[3]
 un,wn,an=[uppernorm(polys[k],l,h) for k in ('U','Z','A')]
 qn,fn,qninv,gn=[uppernorm(polys[k],l,h) for k in ('q2','QF2','Wq2','G2')]
 Gsup=L1[0]+L1[1]*h;Ssup=wsup=Gsup
 Pgsup=sl1(pgp,h);Gu=Gsup+dInf;wu=wsup+dInf
 qerr=dInf*wn+Gu*d1
 # ||∇π−∇π_w||2 <= ||Hπ−Hπ_w||2 <= ||tr(∇u²−∇w²)||2.
 Pgraderr=dInf*wn+Gu*d1
 # Exact tensor error; contraction Q in L2, so no larger error after Q.
 Ferr=Pgraderr*wu+Pgsup*d1+2*nu*(dInf*an+Gu*d2)
 gerr=dU # Fourier curl then ∇L^-1 is order zero isometry on mean-zero divergence-free u.
 wqerr=qerr # ∇L^-1 contraction on normalized periodic lattice.
 Uiv,Ziv,Aiv=[deltaiv(polys[k],l,h,e) for k,e in [('U',dU),('Z',d1),('A',d2)]]
 if min(Uiv[0],Ziv[0],Aiv[0])<=0:break
 Piv=aroundp(polys['P'],l,h,paired(wn,d1,qn,qerr));piv=div(Piv,Ziv)
 V=sub(deltaiv(polys['q2'],l,h,qerr),div(sq(Piv),Ziv));V=[max(F(0),V[0]),V[1]];assert V[1]>=0
 QF2=deltaiv(polys['QF2'],l,h,Ferr);Wq2=deltaiv(polys['Wq2'],l,h,wqerr)
 FG=aroundp(polys['F_G'],l,h,paired(fn,Ferr,gn,gerr))
 WG=aroundp(polys['W_G'],l,h,paired(qninv,wqerr,gn,gerr))
 FW=aroundp(polys['F_W'],l,h,paired(fn,Ferr,qninv,wqerr))
 Fperp2=sub(QF2,div(sq(FG),Uiv));Fperp2=[max(F(0),Fperp2[0]),Fperp2[1]];assert Fperp2[1]>=0
 H2=sub(Wq2,div(sq(WG),Uiv));H2=[max(F(0),H2[0]),H2[1]];assert H2[1]>=0
 HF=sub(FW,div(mul(FG,WG),Uiv))
 row=dict(index=ix,dependency=ch['row_hash'],start=l,end=h,delta_norms=[dU,d1,d2,d3,dInf],F_l2_error=Ferr,poly_radii=errs,V=V,p=piv,H2=H2,Fperp2=Fperp2,HF=HF)
 if H2[0]>0 and V[0]>0:
  gamma=div(HF,H2);dg=sub(piv,gamma);FR2=sub(Fperp2,div(sq(HF),H2));assert FR2[1]>=0;FR2=[max(F(0),FR2[0]),FR2[1]];assert FR2[0]<=FR2[1]
  row.update(gamma=gamma,gammaV=mul(gamma,V),p_minus_gamma=dg,damping_V=mul(dg,V),Fr2=FR2,status='certified_nonzero')
 else:row['status']='denominator_nonzero_undecided'
 rows.append(row)
 if ix==0:print('PROJECTED_COMMON_FIRST_SLAB',json.dumps(enc(row)),flush=True)
summary=dict(rows=len(rows),first=rows[0]['start'] if rows else None,last=rows[-1]['end'] if rows else None,
 signs={k:{s:sum(sign(r[k])==s for r in rows if k in r) for s in ('positive','negative','zero','undecided')} for k in ('V','H2','Fperp2','HF','gamma','gammaV','p_minus_gamma','damping_V','Fr2')},nonzero=sum(r['status']=='certified_nonzero' for r in rows))
print('PROJECTED_COMMON_SEGMENT_SUMMARY',json.dumps(enc(summary)),flush=True)
json.dump(enc(dict(scope='same periodic P4 first segment; exact projected affine tensors with inherited polynomial remainder; no R3 or late extrapolation',checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],initial=init,summary=summary,rows=rows)),open(sys.argv[4],'w'),sort_keys=True)
