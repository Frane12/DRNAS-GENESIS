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
U0=initial();verify(U0);N0=projection(raw(U0,U0));U1=coeffsum([(*N0,F(1)),(*diffusion(U0),F(1))]);verify(U1)
u0,u1=convmap(U0),convmap(U1);u=[[u0[i],u1[i]] for i in range(3)]
Grad,S,w,q,J,Hp,Hw=pstrech(u)
Ftensor,pgp=tensorF(u,Grad,w)
assert all(polyzero(pa(x,pa(y,z,2*nu),-1)) for x,y,z in zip(pdiv(Ftensor),Hw,J))
QF=projectrow(Ftensor)
assert all(polyzero(pa(x,y,-1)) for x,y in zip(pdiv(QF),pdiv(Ftensor)))
G=pgradinv(w);Wq=pgradinv(q);dq=pg(q);dw=pg(w)
Lu=[[scale(lap(a),-1) for a in x] for x in u]
N1=projection(coeffsum([(*raw(U0,U1),F(1)),(*raw(U1,U0),F(1))]));N2=projection(raw(U1,U1))
Ncoeff=[convmap(x) for x in [N0,N1,N2]];N=[[r[i] for r in Ncoeff] for i in range(3)]
# Exact advective commutator [u·∇, L^-1]ω, independent material scalar law.
def padv(u,a):
 out=[]
 for x in a:
  v=[{}]
  for j in range(3):v=pa(v,pp(u[j],pd(x,j)))
  out.append(v)
 return out
adv1=padv(u,[pvli(x) for x in w]);adv2=[pvli(x) for x in padv(u,w)]
comm=[pa(x,y,-1) for x,y in zip(adv1,adv2)]
polys=dict(Jc=pvn(comm,q),comm2=pvn(comm,comm),U=pvn(u,u),Z=pvn(w,w),A=pvn(dw,dw),B=pvn(pg(Lu),pg(Lu)),P=pvn(w,q),q2=pvn(q,q),QF2=pvn(QF,QF),Wq2=pvn(Wq,Wq),G2=pvn(G,G),F_G=pvn(QF,G),W_G=pvn(Wq,G),F_W=pvn(QF,Wq),F2=pvn(Ftensor,Ftensor),
 F_dq=pvn(QF,dq),F_dw=pvn(QF,dw),gqw=pvn(dq,dw),gradq2=pvn(dq,dq),qH=pvn(q,Hw),wH=pvn(w,Hw),qJ=pvn(q,J),wJ=pvn(w,J),N1=pvn(pg(N),pg(N)),GA=pvn(pg(Lu),pg(N)))
def ptrim(p):
 while len(p)>1 and not p[-1]:p.pop()
 return p
assert ptrim(polys['U'][:])==ptrim(polys['G2'][:])
for k,xx,yy in [('F_dq','qH','qJ'),('F_dw','wH','wJ')]:
 assert not any(addp(addp(polys[k],polys[xx]),polys[yy],2*nu))
assert not any(addp(polys['F_dq'],pvn(Ftensor,dq),-1))
assert not any(addp(polys['F_dw'],pvn(Ftensor,dw),-1))
assert not any(addp(polys['F_G'],pvn(Ftensor,G),-1))
assert not any(addp(pvn(dq,G),polys['P'],-1))
assert not any(addp(pvn(dw,G),polys['Z'],-1))
r0={k:v[0] for k,v in polys.items()};Uref,Zref,Aref,Bref,Pref=[r0[k] for k in ('U','Z','A','B','P')]
assert (Uref,Zref,Aref,Bref,Pref)==(F(99,16),F(137,16),F(219,16),F(401,16),F(1,2))
p=Pref/Zref;c=Zref/Uref;Yref=Pref-nu*Aref;K=Uref*Aref/Zref**2;chi=Uref*Yref/(nu*Zref**2);V=r0['q2']-Pref**2/Zref
fg=r0['F_G'];dqF=r0['F_dq'];dwF=r0['F_dw'];dvF=dqF-p*dwF
gv2=r0['gradq2']-2*p*r0['gqw']+p*p*Aref
Fperp2=r0['QF2']-fg*fg/Uref
G1cross=r0['gqw']-p*Aref;FG1=dwF-c*fg
G1norm=Aref-c*Zref
d0=Uref**2/(2*nu**2*Zref**3);zeta=d0*V;rr=Uref*Zref/nu**4;dX=Uref**6*Zref/(2*nu**18);X=dX*V;assert X==rr**4*zeta
QX=dX/(2*nu**2*c)*Fperp2;SX=dX/(2*c)*(gv2-2*dvF/nu+Fperp2/nu**2)
net=dX/c*(dvF/nu-gv2/2);assert QX-SX==net and SX>=0
Cp=-r0['wH'];Cnu=-2*nu*(r0['gqw']+r0['wJ']);Csum=dwF-2*nu*r0['gqw'];assert Csum==Cp+Cnu
assert Csum==FG1+c*fg-2*nu*G1cross-2*nu*p*Aref
Qstar=(Yref-nu*Aref)*(nu*Aref+3*Yref)/Zref;At=2*r0['GA']-2*nu*Bref
Ta=V+Csum-Qstar-nu*At
assert Ta==r0['q2']+Cp+Cnu-nu*At-4*Yref**2/Zref
hp=hpiv(iv(X));C=r0['W_G'];Cprime=polys['W_G'][1];Jc=r0['Jc'];Vminus1=r0['Wq2']-C*C/Uref;assert Vminus1>=0
# C'(0) is independent exact Euler tangent from coefficient of t in affine polynomial.
assert fg==Cprime-r0['Wq2']+2*nu*Pref-Jc
Ctilde=C/(nu*Zref)
Ctilde_s=d0*c*Cprime-chi*Ctilde
K_s=-K*(1+2*chi)+nu*d0*At
Dtilde_s=Ctilde_s-K_s
scalar_square=(Ctilde-chi)**2/2+chi*(chi-1)+2*chi*K+K*K/2
scalar_comm=d0*c*(Vminus1+Jc)
scalar_direct=d0*(c*fg-2*nu*p*Aref-Qstar-nu*At)
assert scalar_direct==Dtilde_s-scalar_square-scalar_comm
vals={}
for b in (1,2,3):
 assert chi>b
 xi=1-F(b)/chi;alpha_scalar=xi*d0*(Csum-Qstar-nu*At)
 vals[str(b)]=dict(xi=xi,variance=xi*zeta,alpha_scalar=alpha_scalar,I_b_s=xi*zeta+alpha_scalar,scalar_projected_remainder=xi*scalar_direct,scalar_telescope=xi*Dtilde_s,scalar_square_negative=-xi*scalar_square,scalar_comm_negative=-xi*scalar_comm)
init=dict(C=C,Cprime=Cprime,Ctilde=Ctilde,Ctilde_s=Ctilde_s,K_s=K_s,Dtilde_s=Dtilde_s,Jc=Jc,Vminus1=Vminus1,scalar_square=scalar_square,scalar_comm=scalar_comm,scalar_direct=scalar_direct,U=Uref,Z=Zref,A=Aref,B=Bref,P=Pref,p=p,c=c,chi=chi,K=K,V=V,F_G=fg,G1norm=G1norm,cross_gradv_G1=G1cross,Fperp_G1=FG1,gradv_Fperp=dvF,gradv2=gv2,Fperp2=Fperp2,Cp=Cp,Cnu=Cnu,Csum=Csum,Qstar=Qstar,At=At,Talpha=Ta,d0=d0,zeta=zeta,r=rr,dX=dX,X=X,hprime=hp,QX=QX,SX=SX,Q_minus_S=net,hprime_Q_minus_S=mul(hp,iv(net)),hprime_D_half=mul(hp,iv(dX/(2*c)*gv2)),activation=vals,
 joint_source_scope='joint hprime*(Q−S)/c_a + alpha_scalar; retain c_a independent positive parameter, no R3 Sobolev constant transported to torus')
print('SCALAR_PROJECTED_T0_EXACT',json.dumps(enc(init)),flush=True)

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
 E,Xe,Yh,Wh=map(F,ch['within_bounds']);Yh=min(Yh,F(dr['Y']));Wh=min(Wh,F(dr['W']))
 errs=[E+rem[0]*h**5,Xe+rem[1]*h**5,Yh+rem[2]*h**5,Wh+rem[3]*h**5]
 dU=tailchange(L0,h)+errs[0];d1=tailchange(L1,h)+errs[1];d2=tailchange(L2,h)+errs[2];d3=2*Kv*tailchange(L2,h)+errs[3]
 dInf=tailchange(L1,h)+8*errs[3];dInfU=tailchange(L0,h)+8*errs[3]
 un,wn,an,bn=[uppernorm(polys[k],l,h) for k in ('U','Z','A','B')]
 qn,fn,qninv,gn,gqn,N1n,commn=[uppernorm(polys[k],l,h) for k in ('q2','QF2','Wq2','G2','gradq2','N1','comm2')]
 Gsup=L1[0]+L1[1]*h;Ssup=wsup=Gsup;usup=L0[0]+L0[1]*h
 Pgsup=sl1(pgp,h);Gu=Gsup+dInf;wu=wsup+dInf;uu=usup+dInfU
 qerr=dInf*wn+Gu*d1;dqerr=d2*wsup+(an+d2)*dInf+dInf*an+Gu*d2
 Pgraderr=dInf*wn+Gu*d1
 Ferr=Pgraderr*wu+Pgsup*d1+2*nu*(dInf*an+Gu*d2)
 gerr=dU;wqerr=qerr
 Uiv,Ziv,Aiv,Biv=[deltaiv(polys[k],l,h,e) for k,e in [('U',dU),('Z',d1),('A',d2),('B',d3)]]
 if min(Uiv[0],Ziv[0],Aiv[0])<=0:break
 Piv=aroundp(polys['P'],l,h,paired(wn,d1,qn,qerr));piv=div(Piv,Ziv);Yiv=sub(Piv,sc(Aiv,nu))
 V=sub(deltaiv(polys['q2'],l,h,qerr),div(sq(Piv),Ziv));V=[max(F(0),V[0]),V[1]];assert V[1]>=0
 civ=div(Ziv,Uiv);Kiv=div(mul(Uiv,Aiv),sq(Ziv));chiiv=div(mul(Uiv,Yiv),sc(sq(Ziv),nu))
 QF2=deltaiv(polys['QF2'],l,h,Ferr);FG=aroundp(polys['F_G'],l,h,paired(fn,Ferr,gn,gerr))
 Fperp2=sub(QF2,div(sq(FG),Uiv));Fperp2=[max(F(0),Fperp2[0]),Fperp2[1]];assert Fperp2[1]>=0
 Fdq=aroundp(polys['F_dq'],l,h,paired(fn,Ferr,gqn,dqerr))
 Fdw=aroundp(polys['F_dw'],l,h,paired(fn,Ferr,an,d2))
 Fdv=sub(Fdq,mul(piv,Fdw))
 gqw=aroundp(polys['gqw'],l,h,paired(gqn,dqerr,an,d2));gq2=deltaiv(polys['gradq2'],l,h,dqerr)
 gv2=addi(sub(gq2,sc(mul(piv,gqw),2)),mul(sq(piv),Aiv));gv2=[max(F(0),gv2[0]),gv2[1]];assert gv2[1]>=0
 G1norm=sub(Aiv,mul(civ,Ziv));G1norm=[max(F(0),G1norm[0]),G1norm[1]];assert G1norm[1]>=0
 G1cross=sub(gqw,mul(piv,Aiv));FG1=sub(Fdw,mul(civ,FG))
 Csum=sub(Fdw,sc(gqw,2*nu))
 Csum_alt=sub(addi(FG1,mul(civ,FG)),sc(addi(G1cross,mul(piv,Aiv)),2*nu))
 Csum=inter(Csum,Csum_alt)
 N1err=dInf*wn+Gu*d1+dInfU*an+uu*d2;GA=aroundp(polys['GA'],l,h,d3*N1n+(bn+d3)*N1err);At=sc(sub(GA,sc(Biv,nu)),2)
 Qstar=div(mul(sub(Yiv,sc(Aiv,nu)),addi(sc(Aiv,nu),sc(Yiv,3))),Ziv)
 Talpha=addi(V,sub(sub(Csum,Qstar),sc(At,nu)))
 d0=div(sq(Uiv),sc(powi(Ziv,3),2*nu**2));zeta=mul(d0,V)
 rr=sc(mul(Uiv,Ziv),1/nu**4);dX=sc(mul(powi(Uiv,6),Ziv),1/(2*nu**18));X=mul(dX,V);X=inter(X,mul(powi(rr,4),zeta))
 hp=hpiv(X);norm=sc(div(dX,civ),F(1,2))
 QX=sc(mul(norm,Fperp2),1/nu**2)
 SX=mul(norm,addi(sub(gv2,sc(Fdv,2/nu)),sc(Fperp2,1/nu**2)));SX=[max(F(0),SX[0]),SX[1]];assert SX[1]>=0
 # The only signed joint source evaluation uses common Fdv before subtraction.
 term=sub(sc(Fdv,1/nu),sc(gv2,F(1,2)));net=mul(div(dX,civ),term)
 HPnet=mul(mul(hp,div(dX,civ)),term)
 exactreaction=mul(hp,addi(mul(addi(iv(6),Kiv),X),mul(norm,gv2)))
 # Periodic mean-zero inverse Laplacian contracts L2. Each commutator term
 # uses the actual affine field and true H2/H3 error, not a higher norm.
 commerr=dInfU*un+uu*dU+dInfU*an+uu*d2
 C=aroundp(polys['W_G'],l,h,paired(qninv,wqerr,gn,gerr))
 Wq2=deltaiv(polys['Wq2'],l,h,wqerr)
 Jc=aroundp(polys['Jc'],l,h,paired(commn,commerr,qn,qerr))
 Vminus1=sub(Wq2,div(sq(C),Uiv));assert Vminus1[1]>=0;Vminus1=[max(F(0),Vminus1[0]),Vminus1[1]]
 Cprime=sub(addi(addi(FG,Wq2),Jc),sc(Piv,2*nu))
 Ctile=div(C,sc(Ziv,nu))
 Ctile_s=sub(mul(mul(d0,civ),Cprime),mul(chiiv,Ctile))
 K_s=addi(neg(mul(Kiv,addi(iv(1),sc(chiiv,2)))),mul(sc(d0,nu),At))
 Dtile_s=sub(Ctile_s,K_s)
 scalar_square=addi(addi(sc(sq(sub(Ctile,chiiv)),F(1,2)),mul(chiiv,sub(chiiv,iv(1)))),addi(sc(mul(chiiv,Kiv),2),sc(sq(Kiv),F(1,2))))
 scalar_comm=mul(mul(d0,civ),addi(Vminus1,Jc))
 scalar_direct=mul(d0,sub(sub(sub(mul(civ,FG),sc(mul(piv,Aiv),2*nu)),Qstar),sc(At,nu)))
 scalar_projected=inter(scalar_direct,sub(sub(Dtile_s,scalar_square),scalar_comm))
 row=dict(C=C,Cprime=Cprime,Ctilde=Ctile,Ctilde_s=Ctile_s,K_s=K_s,Dtilde_s=Dtile_s,Jc=Jc,Vminus1=Vminus1,scalar_square=scalar_square,scalar_comm=scalar_comm,scalar_projected=scalar_projected,index=ix,dependency=ch['row_hash'],start=l,end=h,V=V,p=piv,c=civ,chi=chiiv,K=Kiv,G1norm=G1norm,F_G=FG,cross_gradv_G1=G1cross,Fperp_G1=FG1,gradv_Fperp=Fdv,gradv2=gv2,Fperp2=Fperp2,Csum=Csum,Qstar=Qstar,At=At,Talpha=Talpha,d0=d0,zeta=zeta,r=rr,dX=dX,X=X,hprime=hp,QX=QX,SX=SX,Q_minus_S=net,hprime_Q_minus_S=HPnet,hprime_D_half=mul(hp,mul(norm,gv2)),actual_reaction=exactreaction,activation={})
 siv=[F(0),max(F(0),(Uref-Uiv[0])/Uiv[0])]
 for name,kappa in [('b=1',0),('b=1+f',1),('b=1+2f',2)]:
  f=div(iv(1),powi(addi(iv(1),siv),2));biv=addi(iv(1),sc(f,kappa))
  if chiiv[0]>biv[1]:
   xi=inter(sub(iv(1),div(biv,chiiv)),[F(0),F(1)]);status='active'
  elif chiiv[1]<=biv[0]:xi=iv(0);status='inactive'
  else:xi=[F(0),F(1)];status='undecided'
  var=mul(xi,zeta);alpha=mul(mul(xi,d0),sub(sub(Csum,Qstar),sc(At,nu)))
  Is=mul(mul(xi,d0),Talpha);Is=inter(Is,addi(var,alpha))
  row['activation'][name]=dict(status=status,b=biv,xi=xi,variance=var,alpha_scalar=alpha,I_b_s=Is,scalar_projected_remainder=mul(xi,scalar_projected),scalar_telescope=mul(xi,Dtile_s),scalar_square_negative=neg(mul(xi,scalar_square)),scalar_comm_negative=neg(mul(xi,scalar_comm)))
 rows.append(row)
 if ix==0:print('SCALAR_PROJECTED_FIRST_SLAB',json.dumps(enc(row)),flush=True)
summary=dict(rows=len(rows),first=rows[0]['start'] if rows else None,last=rows[-1]['end'] if rows else None,
 signs=interval_signs(rows,('C','Cprime','Ctilde','Dtilde_s','Jc','Vminus1','scalar_square','scalar_comm','scalar_projected','Q_minus_S','hprime_Q_minus_S')),
 activation_counts={name:{k:sum(r['activation'][name]['status']==k for r in rows) for k in ('active','inactive','undecided')} for name in ('b=1','b=1+f','b=1+2f')})
summary['activation_signs']={name:{k:{s:sum(sign(r['activation'][name][k])==s for r in rows) for s in ('positive','negative','zero','undecided')} for k in ('variance','alpha_scalar','I_b_s','scalar_projected_remainder','scalar_telescope','scalar_square_negative','scalar_comm_negative')} for name in ('b=1','b=1+f','b=1+2f')}
print('SCALAR_PROJECTED_SEGMENT_SUMMARY',json.dumps(enc(summary)),flush=True)
json.dump(enc(dict(scope='same periodic P4 first segment; signed all-mask projected common tensor and alpha; joint source parameter c_a not assigned from R3, no global conclusion',checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],initial=init,summary=summary,rows=rows)),open(sys.argv[4],'w'),sort_keys=True)
