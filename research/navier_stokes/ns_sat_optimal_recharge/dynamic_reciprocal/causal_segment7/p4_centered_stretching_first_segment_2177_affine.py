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

U0=initial();verify(U0);N0=projection(raw(U0,U0));U1=coeffsum([(*N0,F(1)),(*diffusion(U0),F(1))]);verify(U1)
u0,u1=convmap(U0),convmap(U1);u=[[u0[i],u1[i]] for i in range(3)]
G,S,w,q,J,H,Hw=pstrech(u)
Lu=[[-1] for _ in range(3)];Lu=[[scale(lap(a),-1) for a in x] for x in u]
N1=projection(coeffsum([(*raw(U0,U1),F(1)),(*raw(U1,U0),F(1))]));N2=projection(raw(U1,U1))
Ncoeff=[convmap(x) for x in [N0,N1,N2]];N=[[r[i] for r in Ncoeff] for i in range(3)]
polys=dict(U=pvn(u,u),Z=pvn(w,w),A=pvn(pg(w),pg(w)),B=pvn(pg(Lu),pg(Lu)),P=pvn(w,q),q2=pvn(q,q),gradq2=pvn(pg(q),pg(q)),gqw=pvn(pg(q),pg(w)),wH=pvn(w,Hw),qH=pvn(q,Hw),wJ=pvn(w,J),qJ=pvn(q,J),hwnorm=pvn(Hw,Hw),N1=pvn(pg(N),pg(N)),GA=pvn(pg(Lu),pg(N)))
Uref,Zref,Aref,Bref=[polys[k][0] for k in ('U','Z','A','B')];assert (Uref,Zref,Aref,Bref)==(F(99,16),F(137,16),F(219,16),F(401,16))
assert polys['P'][0]==F(1,2) and polys['GA'][0]==3
assert polys['wH'][0]==-F(52309,15360) and polys['qH'][0]==-F(5623,2560)
assert -2*nu*(polys['gqw'][0]+polys['wJ'][0])==-F(3,1000)
# Exact affine center derivatives from independently evaluated u_t(0).
# Legacy first center originally full/no spatial truncation: its checked residual
# constant is zero and initial center is u0, so its linear coefficient is U1.
checkpoint=json.load(open(sys.argv[1]));payload=checkpoint.pop('payload_sha256');assert digest(checkpoint)==payload
assert checkpoint['initial_hash']==hash_map(U0)
chain=json.load(open(sys.argv[2]));dyn=json.load(open(sys.argv[3]))
assert chain['checkpoint_payload']==payload==dyn['checkpoint_payload'] and chain['terminal_hash']==dyn['chain_terminal']
seg=dec(checkpoint['accepted_state'])['segments'][0];d=seg['data']
assert seg['start']==0 and seg['center_input_hash']==checkpoint['initial_hash'] and d['degree']==4
assert d['mode']=='full_no_spatial_truncation'
assert d['R0square'][0]==d['R1square'][0]==0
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
 dInf=tailchange(L1,h)+8*errs[3];dInfU=tailchange(L0,h)+8*errs[3]
 un,wn,an,bn=[uppernorm(polys[k],l,h) for k in ('U','Z','A','B')]
 qn,gqn,Hwn,N1n=[uppernorm(polys[k],l,h) for k in ('q2','gradq2','hwnorm','N1')]
 Gsup=L1[0]+L1[1]*h;Ssup=wsup=Gsup;usup=L0[0]+L0[1]*h
 Hsup=sl1([x for r in H for x in r],h)
 Gu=Gsup+dInf;Su=Ssup+dInf;wu=wsup+dInf;uu=usup+dInfU
 qerr=dInf*wn+Su*d1;quinf=dInf*wsup+Su*dInf
 dqerr=d2*wsup+(an+d2)*dInf+dInf*an+Su*d2
 Herr=dInf*wn+Gu*d1;Hwerr=Herr*wu+Hsup*d1
 Jerr=d2*(2*an+d2);JL1=an**2
 Uiv,Ziv,Aiv,Biv=[deltaiv(polys[k],l,h,ex) for k,ex in [('U',dU),('Z',d1),('A',d2),('B',d3)]]
 if min(Ziv[0],Uiv[0],Aiv[0])<=0:break
 Piv=aroundp(polys['P'],l,h,paired(wn,d1,qn,qerr));piv=div(Piv,Ziv);Yiv=sub(Piv,sc(Aiv,nu))
 q2iv=deltaiv(polys['q2'],l,h,qerr)
 Viv=sub(q2iv,div(sq(Piv),Ziv));Viv=[max(F(0),Viv[0]),Viv[1]];assert Viv[1]>=0
 wH=aroundp(polys['wH'],l,h,paired(wn,d1,Hwn,Hwerr))
 qH=aroundp(polys['qH'],l,h,paired(qn,qerr,Hwn,Hwerr))
 wJ=aroundp(polys['wJ'],l,h,dInf*JL1+wu*Jerr)
 qJ=aroundp(polys['qJ'],l,h,quinf*JL1+(Ssup*wsup+quinf)*Jerr)
 vH=sub(qH,mul(piv,wH));vJ=sub(qJ,mul(piv,wJ));Cp=neg(wH)
 gqw=aroundp(polys['gqw'],l,h,paired(gqn,dqerr,an,d2))
 Cnu=sc(addi(gqw,wJ),-2*nu)
 gq2=deltaiv(polys['gradq2'],l,h,dqerr);gv2=addi(sub(gq2,sc(mul(piv,gqw),2)),mul(sq(piv),Aiv));gv2=[max(F(0),gv2[0]),gv2[1]];assert gv2[1]>=0
 N1err=dInf*wn+Gu*d1+dInfU*an+uu*d2
 GA=aroundp(polys['GA'],l,h,d3*N1n+(bn+d3)*N1err)
 At=sc(sub(GA,sc(Biv,nu)),2);Pt=addi(q2iv,addi(Cp,Cnu));Tiv=sub(sub(Pt,sc(At,nu)),sc(div(sq(Yiv),Ziv),4))
 Vt=addi(addi(sc(mul(piv,Viv),-2),sc(gv2,-2*nu)),addi(sc(vH,-2),sc(vJ,-4*nu)))
 civ=div(Ziv,Uiv);miv=div(Aiv,Ziv);yiv=div(Yiv,Ziv);Kiv=div(mul(Uiv,Aiv),sq(Ziv));chiiv=div(mul(Uiv,Yiv),sc(sq(Ziv),nu))
 zeta=div(mul(sq(Uiv),Viv),sc(powi(Ziv,3),2*nu**2));EVd=addi(iv(2),addi(sc(chiiv,4),Kiv))
 d0=div(sq(Uiv),sc(powi(Ziv,3),2*nu**2));FV=mul(div(d0,sc(civ,nu)),sub(neg(vH),sc(vJ,2*nu)))
 Qstar=div(mul(sub(Yiv,sc(Aiv,nu)),addi(sc(Aiv,nu),sc(Yiv,3))),Ziv)
 row=dict(index=ix,dependency=ch['row_hash'],start=l,end=h,delta_norms=[dU,d1,d2,d3,dInf,dInfU],poly_radii=errs,V=Viv,Vt=Vt,Cp=Cp,Cnu=Cnu,vH=vH,vJ=vJ,GA=GA,At=At,Pt=Pt,Talpha=Tiv,chi=chiiv,K=Kiv,p=piv,zeta=zeta,EV_damping=EVd,FV=FV,Qstar=Qstar,activation={})
 siv=[F(0),max(F(0),(Uref-Uiv[0])/Uiv[0])]
 if piv[0]>0 and Yiv[0]>0 and chiiv[0]>0:
  a0=div(Uiv,sc(mul(piv,sq(Ziv)),2*nu));z=mul(a0,Viv);row['z']=z
  pprime=sub(div(Pt,Ziv),sc(mul(piv,yiv),2));a0log=neg(addi(addi(sc(civ,2*nu),sc(yiv,4)),div(pprime,piv)));chip=mul(chiiv,sub(div(Tiv,Yiv),sc(civ,2*nu)))
  for name,kappa in [('b=1',0),('b=1+f',1),('b=1+2f',2)]:
   f=div(iv(1),powi(addi(iv(1),siv),2));biv=addi(iv(1),sc(f,kappa));bs=sc(div(iv(1),powi(addi(iv(1),siv),3)),-2*kappa);bdot=mul(sc(civ,2*nu),bs)
   if chiiv[0]<=biv[1]:
    row['activation'][name]={'status':'undecided or inactive','b':biv};continue
   R=sub(chiiv,biv);xi=inter(div(R,chiiv),[F(0),F(1)]);g=div(sq(R),sc(chiiv,2));ratio=inter(div(biv,chiiv),[F(0),F(1)])
   ph=[('linear',xi,div(biv,sq(chiiv)),neg(div(iv(1),chiiv))),('quadratic_Ig',sc(sq(xi),F(1,2)),mul(xi,div(biv,sq(chiiv))),neg(div(xi,chiiv))),('quadratic_R2',g,sc(sub(iv(1),sq(ratio)),F(1,2)),neg(xi))]
   out={}
   for tag,phi,pc,pb in ph:
    a=mul(a0,phi);phidot=addi(mul(pc,chip),mul(pb,bdot));aprime=mul(a0,addi(mul(a0log,phi),phidot))
    source=mul(mul(chiiv,phi),div(Tiv,Yiv));storage=mul(a,Viv)
    output_feedback=mul(mul(z,mul(pc,chiiv)),div(Tiv,Yiv))
    norm_damp=neg(div(mul(a,sq(Viv)),mul(piv,Ziv)))
    diffcoeff=sub(mul(z,pc),phi)
    out[tag]=dict(a=a,storage=storage,source=source,source_feedback=output_feedback,feedback_minus_source=mul(mul(chiiv,diffcoeff),div(Tiv,Yiv)),weight_derivative_V=mul(aprime,Viv),variance_square=norm_damp,stored_derivative=addi(mul(aprime,Viv),mul(a,Vt)))
   row['activation'][name]={'status':'active','b':biv,'R':R,'weights':out}
 rows.append(row)
 if ix==0:print('FIRST_SLAB_AFFINE_BOUNDS',json.dumps(enc(row)),flush=True)
summary=dict(rows=len(rows),first=rows[0]['start'] if rows else None,last=rows[-1]['end'] if rows else None,
 signs={k:{s:sum(sign(r[k])==s for r in rows) for s in ('positive','negative','zero','undecided')} for k in ('V','Vt','Cp','Cnu','vH','vJ','GA','At','Pt','Talpha','FV','Qstar')},
 activation_counts={name:{'active':sum(r['activation'].get(name,{}).get('status')=='active' for r in rows)} for name in ('b=1','b=1+f','b=1+2f')})
summary['weights']={name:{tag:{k:{s:sum(sign(r['activation'][name]['weights'][tag][k])==s for r in rows if r['activation'].get(name,{}).get('status')=='active') for s in ('positive','negative','zero','undecided')} for k in ('source','source_feedback','feedback_minus_source','variance_square','stored_derivative')} for tag in ('linear','quadratic_Ig','quadratic_R2')} for name in ('b=1','b=1+f','b=1+2f')}
print('CENTERED_AFFINE_SEGMENT_SUMMARY',json.dumps(enc(summary)),flush=True)
json.dump(enc(dict(scope='same periodic P4 first segment; exact affine center contractions and true inherited polynomial remainder; no R3 or late extrapolation',checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],summary=summary,rows=rows)),open(sys.argv[4],'w'),sort_keys=True)
