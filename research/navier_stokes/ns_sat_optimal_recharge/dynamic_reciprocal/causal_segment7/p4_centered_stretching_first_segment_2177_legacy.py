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

U0=initial();verify(U0);u0=convmap(U0)
G0,S0,w0,q0,J0,H0,Hw0=stretch(u0)
U,Z,A,B=[l2square(U0,j) for j in range(4)]
assert (U,Z,A,B)==(F(99,16),F(137,16),F(219,16),F(401,16))
assert norm2(w0)==Z and norm2(grad(w0))==A
P=vin(w0,q0);p=P/Z;Y=P-nu*A;K=U*A/Z**2;chi=U*Y/(nu*Z**2)
v0=[add(q0[i],w0[i],-p) for i in range(3)];V=norm2(v0);assert vin(v0,w0)==0 and V==norm2(q0)-P**2/Z
Cp=-vin(w0,Hw0);Cnu=-2*nu*vin(grad(q0),grad(w0))-2*nu*vin(w0,J0)
N0=projection(raw(U0,U0));N=convmap(N0)
Lu0=[scale(lap(x),-1) for x in u0];GA=vin(grad(Lu0),grad(N))
At=2*GA-2*nu*B
Pt=norm2(q0)+Cp+Cnu;pt=Pt/Z-2*p*Y/Z
Vt=-2*p*V-2*nu*norm2(grad(v0))-2*vin(v0,Hw0)-4*nu*vin(v0,J0)
# independent exact time tangent from the original projected NS Fourier RHS:
ut=convmap(coeffsum([(*N0,F(1)),(*diffusion(U0),F(1))]))
Gt=[[dif(ut[i],j) for j in range(3)] for i in range(3)]
St=[[scale(add(Gt[i][j],Gt[j][i]),F(1,2)) for j in range(3)] for i in range(3)]
wt=[add(Gt[2][1],Gt[1][2],-1),add(Gt[0][2],Gt[2][0],-1),add(Gt[1][0],Gt[0][1],-1)]
qt=[zero() for i in range(3)]
for i in range(3):
 for j in range(3):qt[i]=add(add(qt[i],prod(St[i][j],w0[j])),prod(S0[i][j],wt[j]))
assert 2*vin(w0,wt)==2*Y
assert vin(wt,q0)+vin(w0,qt)==Pt and 2*vin(grad(w0),grad(wt))==At
assert Vt==2*vin(v0,[add(add(qt[i],w0[i],-pt),wt[i],-p) for i in range(3)])
Ta=Pt-nu*At-4*Y**2/Z
init=dict(U=U,Z=Z,A=A,B=B,P=P,p=p,Y=Y,K=K,chi=chi,V=V,Cp=Cp,Cnu=Cnu,GA=GA,At=At,Pt=Pt,pt=pt,Vt=Vt,Talpha=Ta,grad_v2=norm2(grad(v0)),vH=vin(v0,Hw0),vJ=vin(v0,J0),qH=vin(q0,Hw0),qJ=vin(q0,J0),zeta=U**2*V/(2*nu**2*Z**3))
print('CENTERED_T0_EXACT',json.dumps(enc(init)),flush=True)

# Every bound below concerns u(t)-u0 over one original first-segment slab.
# Fourier shell max norm counts: #(max|ki|=n)=24n²+2; |k|≥n.
# sum |k|^-4 ≤26 sum n^-2<52, so ∥D e∥∞≤8∥D³e∥2.
# Curl and symmetric gradient have Fourier norm at most |k||e_k|.
assert 8**2>52
checkpoint=json.load(open(sys.argv[1]));payload=checkpoint.pop('payload_sha256');assert digest(checkpoint)==payload
assert checkpoint['initial_hash']==hash_map(U0)
chain=json.load(open(sys.argv[2]));dyn=json.load(open(sys.argv[3]))
assert chain['checkpoint_payload']==payload==dyn['checkpoint_payload'] and chain['terminal_hash']==dyn['chain_terminal']
seg=dec(checkpoint['accepted_state'])['segments'][0];d=seg['data']
assert seg['start']==0 and seg['center_input_hash']==checkpoint['initial_hash'] and d['degree']==4
assert chain['segment_proofs'][0]['center_input']==checkpoint['initial_hash']
L0,L1,L2=d['M0l1'];Kv=chain['segment_proofs'][0]['Kv']
# First legacy center predates per-coefficient support metadata. Use the already
# independently checked full polynomial/heat support bound Kv, exactly as
# p4_dynamic_h23_affine_barriers' H3 thermal remainder construction.
supports=[Kv]*len(L2);rem=list(d['tail_remainder_coeff']);assert len(rem)==3
rem.append(2*Kv*rem[2])
print('LEGACY_CENTER_KV_CERTIFIED',Kv,'degree',d['degree'],'mode',d['mode'],flush=True)
u0sup=vlin(u0);G0sup=vlin([x for r in G0 for x in r]);S0sup=vlin([x for r in S0 for x in r]);w0sup=vlin(w0);H0sup=vlin([x for r in H0 for x in r])
# Frobenius/Euclidean l1 coefficient sum sharp for initial field.
# M0l1[*][0] approved stored bound on actual initial velocity modes; use tighter.
u0sup=min(u0sup,L0[0]);G0sup=min(G0sup,L1[0]);S0sup=min(S0sup,L1[0]);w0sup=min(w0sup,L1[0])
sqrtU,sqrtZ,sqrtA,sqrtB=map(up,(U,Z,A,B));q0n=vn(q0);v0n=vn(v0);gq0=vn(grad(q0));gv0=vn(grad(v0));Hw0n=vn(Hw0);N0H1=vn(grad(N))
rows=[]
def polychange(L,h):return sum(L[i]*h**i for i in range(1,len(L)))
for ix,(ch,dr) in enumerate(zip(chain['rows'][:seg['steps']],dyn['rows'][:seg['steps']])):
 assert ch['segment']==dr['segment']==0 and ch['row_hash']==dr['dependency'] and dr['index']==ix
 l,h=F(ch['start']),F(ch['end']);assert h-l==F(1,10000)
 E,X,Yh,Wh=map(F,ch['within_bounds']);Yh=min(Yh,F(dr['Y']));Wh=min(Wh,F(dr['W']))
 errs=[E+rem[0]*h**5,X+rem[1]*h**5,Yh+rem[2]*h**5,Wh+rem[3]*h**5]
 dU=polychange(L0,h)+errs[0];d1=polychange(L1,h)+errs[1];d2=polychange(L2,h)+errs[2]
 d3=sum(2*supports[i]*L2[i]*h**i for i in range(1,len(L2)))+errs[3]
 dInf=polychange(L1,h)+8*errs[3];dInfU=polychange(L0,h)+8*errs[3]
 Su=S0sup+dInf;wu=w0sup+dInf;Gu=G0sup+dInf;uu=u0sup+dInfU
 qerr=dInf*sqrtZ+Su*d1;quinf=dInf*w0sup+Su*dInf
 dqerr=d2*w0sup+(sqrtA+d2)*dInf+dInf*sqrtA+Su*d2
 # H_p is Frobenius-L2 contractive scalar multiplier of tr(G²).
 Herr=dInf*sqrtZ+Gu*d1
 Hwerr=Herr*wu+H0sup*d1
 # J=Σ_j ∂jS ∂jω tested only against L∞, never assumed L².
 Jerr=d2*(2*sqrtA+d2);J0L1=A;JuL1=(sqrtA+d2)**2
 Piv=around(P,paired(sqrtZ,d1,q0n,qerr));Ziv=normiv(Z,d1);Uiv=normiv(U,dU);Aiv=normiv(A,d2);Biv=normiv(B,d3)
 if min(Ziv[0],Uiv[0],Aiv[0])<=0:break
 piv=div(Piv,Ziv);dp=maxabs(sub(piv,iv(p)))
 verr=qerr+dp*sqrtZ+maxabs(piv)*d1
 vInfErr=quinf+dp*w0sup+maxabs(piv)*dInf
 gvErr=dqerr+dp*sqrtA+maxabs(piv)*d2
 vHiv=around(vin(v0,Hw0),paired(v0n,verr,Hw0n,Hwerr))
 vJiv=around(vin(v0,J0),vInfErr*J0L1+(vlin(v0)+vInfErr)*Jerr)
 Cpiv=around(Cp,paired(sqrtZ,d1,Hw0n,Hwerr))
 Cnuiv=addi(sc(around(vin(grad(q0),grad(w0)),paired(gq0,dqerr,sqrtA,d2)),-2*nu),sc(around(vin(w0,J0),dInf*J0L1+wu*Jerr),-2*nu))
 N1err=dInf*sqrtZ+Gu*d1+dInfU*sqrtA+uu*d2
 GAiv=around(GA,d3*N0H1+(sqrtB+d3)*N1err)
 Ativ=sc(sub(GAiv,sc(Biv,nu)),2)
 Q2iv=normiv(norm2(q0),qerr);V0iv=normiv(V,verr);Vvia=sub(Q2iv,div(sq(Piv),Ziv));Vvia=[max(F(0),Vvia[0]),max(F(0),Vvia[1])];Viv=inter(V0iv,Vvia)
 Ptiv=addi(Q2iv,addi(Cpiv,Cnuiv));Yiv=sub(Piv,sc(Aiv,nu));Tiv=sub(sub(Ptiv,sc(Ativ,nu)),sc(div(sq(Yiv),Ziv),4))
 Vtiv=addi(addi(sc(mul(piv,Viv),-2),sc(normiv(norm2(grad(v0)),gvErr),-2*nu)),addi(sc(vHiv,-2),sc(vJiv,-4*nu)))
 civ=div(Ziv,Uiv);miv=div(Aiv,Ziv);yiv=div(Yiv,Ziv);Kiv=div(mul(Uiv,Aiv),sq(Ziv));chiiv=div(mul(Uiv,Yiv),sc(sq(Ziv),nu))
 zeta=div(mul(sq(Uiv),Viv),sc(powi(Ziv,3),2*nu**2))
 ev_damping=addi(iv(2),addi(sc(chiiv,4),Kiv))
 # Exact EV RHS without H4; actual F_V contains signed pressure and Σ.
 d0=div(sq(Uiv),sc(powi(Ziv,3),2*nu**2));FV=mul(div(d0,sc(civ,nu)),sub(neg(vHiv),sc(vJiv,2*nu)))
 Qstar=div(mul(sub(Yiv,sc(Aiv,nu)),addi(sc(Aiv,nu),sc(Yiv,3))),Ziv)
 row=dict(index=ix,dependency=ch['row_hash'],start=l,end=h,delta_norms=[dU,d1,d2,d3,dInf,dInfU],poly_radii=errs,V=Viv,Vt=Vtiv,Cp=Cpiv,Cnu=Cnuiv,vH=vHiv,vJ=vJiv,GA=GAiv,At=Ativ,Pt=Ptiv,Talpha=Tiv,chi=chiiv,K=Kiv,p=piv,zeta=zeta,EV_damping=ev_damping,FV=FV,Qstar=Qstar,activation={})
 # s=log(U0/U(t))∈[0,(U0-U_lower)/U_lower], from original energy identity.
 siv=[F(0),max(F(0),(U-Uiv[0])/Uiv[0])]
 if piv[0]>0 and Yiv[0]>0 and chiiv[0]>0:
  a0=div(Uiv,sc(mul(piv,sq(Ziv)),2*nu));z=mul(a0,Viv);row['z']=z
  pprime=sub(div(Ptiv,Ziv),sc(mul(piv,yiv),2))
  a0log=neg(addi(addi(sc(civ,2*nu),sc(yiv,4)),div(pprime,piv)))
  chi_prime=mul(chiiv,sub(div(Tiv,Yiv),sc(civ,2*nu)))
  for name,kappa in [('b=1',0),('b=1+f',1),('b=1+2f',2)]:
   f=div(iv(1),powi(addi(iv(1),siv),2));biv=addi(iv(1),sc(f,kappa));bs=sc(div(iv(1),powi(addi(iv(1),siv),3)),-2*kappa);bdot=mul(sc(civ,2*nu),bs)
   if chiiv[0]<=biv[1]:
    row['activation'][name]={'status':'undecided or inactive','b':biv};continue
   R=sub(chiiv,biv);xi=inter(div(R,chiiv),[F(0),F(1)]);g=div(sq(R),sc(chiiv,2));ratio=inter(div(biv,chiiv),[F(0),F(1)])
   ph=[('linear',xi,div(biv,sq(chiiv)),neg(div(iv(1),chiiv))),('quadratic_Ig',sc(sq(xi),F(1,2)),mul(xi,div(biv,sq(chiiv))),neg(div(xi,chiiv))),('quadratic_R2',g,sc(sub(iv(1),sq(ratio)),F(1,2)),neg(xi))]
   out={}
   for tag,phi,pc,pb in ph:
    a=mul(a0,phi);phidot=addi(mul(pc,chi_prime),mul(pb,bdot));aprime=mul(a0,addi(mul(a0log,phi),phidot))
    source=mul(mul(chiiv,phi),div(Tiv,Yiv));storage=mul(a,Viv)
    output_feedback=mul(mul(z,mul(pc,chiiv)),div(Tiv,Yiv))
    norm_damp=neg(div(mul(a,sq(Viv)),mul(piv,Ziv)))
    out[tag]=dict(a=a,storage=storage,source=source,source_feedback=output_feedback,weight_derivative_V=mul(aprime,Viv),variance_square=norm_damp,stored_derivative=addi(mul(aprime,Viv),mul(a,Vtiv)))
   row['activation'][name]={'status':'active','b':biv, 'R':R,'weights':out}
 rows.append(row)
 # Finite early prefix; no late extrapolation and no sign claim by midpoint.
 if ix==0:print('FIRST_SLAB_EXACT_BOUNDS',json.dumps(enc(row)),flush=True)
summary=dict(rows=len(rows),first=rows[0]['start'] if rows else None,last=rows[-1]['end'] if rows else None,
 signs={k:{s:sum(sign(r[k])==s for r in rows) for s in ('positive','negative','zero','undecided')} for k in ('V','Vt','Cp','Cnu','vH','vJ','GA','At','Pt','Talpha','FV','Qstar')},
 activation_counts={name:{'active':sum(r['activation'].get(name,{}).get('status')=='active' for r in rows)} for name in ('b=1','b=1+f','b=1+2f')})
print('CENTERED_FIRST_SEGMENT_SUMMARY',json.dumps(enc(summary)),flush=True)
json.dump(enc(dict(scope='same periodic P4 first segment; signed exact t0 and interval perturbation relative to initial; no R3 or late extrapolation',checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],initial=init,summary=summary,rows=rows)),open(sys.argv[4],'w'),sort_keys=True)
