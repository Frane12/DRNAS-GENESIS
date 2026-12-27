#!/usr/bin/env python3
"""Independent full physical Talpha split on actual original P4 first center.
Exact low-time-degree products plus certified high-degree coefficient tails.
No truncation in spatial Fourier modes, no new PDE propagation. Anchored e3(t)
from independently audited 7d7bf347... original degree4 certificate.
"""
import json,sys,math,hashlib,itertools
from fractions import Fraction as F
import original_axial_highorder_h1_exact as O
from original_axial_adaptive_h1_recenter import hash_map
sys.set_int_max_str_digits(0)
nu=F(1,1000); ORDER=4;H=F(1,100);pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
def enc(x):
 if isinstance(x,F):return {'exact':str(x),'preview':float(x)}
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [enc(v) for v in x]
 return x
def dec(x):
 if isinstance(x,dict):
  if set(x)=={'exact','preview'}:return F(x['exact'])
  return {k:dec(v) for k,v in x.items()}
 if isinstance(x,list):return [dec(v) for v in x]
 return x
def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def up(x,d=10**14):
 assert x>=0
 n=-(-x.numerator*d*d//x.denominator);r=math.isqrt(n);return F(r+(r*r<n),d)
def k2(k):return sum(x*x for x in k)
def add(a,b,f=F(1)):
 r=[F(0)]*max(len(a),len(b))
 for i,x in enumerate(a):r[i]+=x
 for i,x in enumerate(b):r[i]+=f*x
 return r
def ps(a,f):return [f*x for x in a]
def pp(a,b):
 r=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]+=x*y
 return r
def bound(p,l,h):
 # Exact centered Taylor interval with shared cancellations, even terms one-sided.
 c=(l+h)/2;r=(h-l)/2
 z=[sum(p[i]*math.comb(i,j)*c**(i-j) for i in range(j,len(p))) for j in range(len(p))]
 a=b=z[0]
 for j,v in enumerate(z[1:],1):
  d=v*r**j
  if j%2:a-=abs(d);b+=abs(d)
  else:a+=min(F(0),d);b+=max(F(0),d)
 return [a,b]
def iv(x):return [F(x),F(x)]
def plus(a,b):return [a[0]+b[0],a[1]+b[1]]
def neg(a):return [-a[1],-a[0]]
def mul(a,b):
 z=[x*y for x in a for y in b];return [min(z),max(z)]
def sc(a,c):return mul(a,iv(c))
def sub(a,b):return plus(a,neg(b))
def div(a,b):assert b[0]>0;return mul(a,[1/b[1],1/b[0]])
def sq(a):
 if a[0]>=0:return [a[0]**2,a[1]**2]
 if a[1]<=0:return [a[1]**2,a[0]**2]
 return [F(0),max(a[0]**2,a[1]**2)]
def cube(a):return mul(sq(a),a)
def around(a,e):assert e>=0;return [a[0]-e,a[1]+e]
def ma(a):return max(map(abs,a))
def inter(a,b):
 r=[max(a[0],b[0]),min(a[1],b[1])];assert r[0]<=r[1],(a,b);return r
def sign(a):return 'positive' if a[0]>0 else ('negative' if a[1]<0 else ('zero' if a==iv(0) else 'undecided'))
def normip(A,B,j=0,weights=None):
 d,a=A;e,b=B;w=weights
 return F(sum(k2(k)**j*sum((w[i//2] if w else 1)*x*y for i,(x,y) in enumerate(zip(v,b[k]))) for k,v in a.items() if k in b),d*e)
def vnorm(A,j=0,w=None):return up(normip(A,A,j,w))
def l1(A,j):
 d,a=A;return sum(up(F(k2(k)**j*sum(x*x for x in v),d*d)) for k,v in a.items())
def curl(A):
 d,m=A;r={}
 for k,v in m.items():
  z=[0]*6
  for i in range(3):
   j,l=(i+1)%3,(i+2)%3;z[2*i]=-(k[j]*v[2*l+1]-k[l]*v[2*j+1]);z[2*i+1]=k[j]*v[2*l]-k[l]*v[2*j]
  if any(z):r[k]=tuple(z)
 return O.reduce_map(d,r)
def Sm(A):
 d,m=A;r={}
 for k,v in m.items():
  z=[]
  for i,j in pairs:z.extend((-k[j]*v[2*i+1]-k[i]*v[2*j+1],k[j]*v[2*i]+k[i]*v[2*j]))
  if any(z):r[k]=tuple(z)
 return O.reduce_map(2*d,r)
def trsource(raw):
 d,m=raw;r={}
 for k,v in m.items():
  z=(sum(k[i]*v[2*i+1] for i in range(3)),-sum(k[i]*v[2*i] for i in range(3)))
  if any(z):r[k]=z
 return O.reduce_map(d,r)
def tensors(A,B):
 # W=ω⊗ω, G=Σ_l ∂lω⊗∂lω on all original modes; 6 symmetric component slots.
 d,a=A;e,b=B;W={};G={}
 for p,v in a.items():
  for q,w in b.items():
   k=tuple(p[i]+q[i] for i in range(3));wt=-sum(p[i]*q[i] for i in range(3));z=[]
   for i,j in pairs:z.extend((v[2*i]*w[2*j]-v[2*i+1]*w[2*j+1],v[2*i]*w[2*j+1]+v[2*i+1]*w[2*j]))
   old=W.get(k,(0,)*12);W[k]=tuple(x+y for x,y in zip(z,old));old=G.get(k,(0,)*12);G[k]=tuple(wt*x+y for x,y in zip(z,old))
 return O.reduce_map(d*e,{k:v for k,v in W.items() if any(v)}),O.reduce_map(d*e,{k:v for k,v in G.items() if any(v)})
def pres(Z,W):
 # Negative pressure contraction -<ω Hpω>; iso plus trace, anis independently exact difference.
 d,z=Z;e,w=W;iso=0;by={}
 for k,v in z.items():
  if k not in w or not k2(k):continue
  t=w[k];n=k2(k)
  tr=sum(v[a]*sum(t[2*i+a] for i in range(3)) for a in range(2))
  iso+=tr
  x=sum((1 if i==j else 2)*k[i]*k[j]*(v[0]*t[2*c]+v[1]*t[2*c+1]) for c,(i,j) in enumerate(pairs))
  by[n]=by.get(n,0)+x
 full=sum((F(x,n*d*e) for n,x in by.items()),F(0));isop=F(iso,3*d*e)
 return full,isop,full-isop
def ts(norms,h):return sum(x*h**i for i,x in enumerate(norms))
def tail_pair(a,b,h,deg=ORDER):
 return sum(x*y*h**(i+j) for i,x in enumerate(a) for j,y in enumerate(b) if i+j>deg)
def pairerr(a,ea,b,eb):return ea*b+(a+ea)*eb
# reconstruct true degree4 center exactly, no spatial truncation
checkpoint=json.load(open(sys.argv[1]));payload=checkpoint.pop('payload_sha256');assert digest(checkpoint)==payload
coeff=[O.initial()];O.verify(coeff[0]);cache={}
def rawcache(i,j):
 if (i,j) not in cache:cache[i,j]=O.raw(coeff[i],coeff[j])
 return cache[i,j]
for n in range(1,5):
 N=O.projection(O.coeffsum([(*rawcache(i,n-1-i),F(1)) for i in range(n)]))
 coeff.append(O.scale(O.coeffsum([(*N,F(1)),(*O.diffusion(coeff[n-1]),F(1))]),F(1,n)));O.verify(coeff[-1])
seg=dec(checkpoint['accepted_state'])['segments'][0];d=seg['data']
assert seg['start']==0 and seg['center_input_hash']==checkpoint['initial_hash']==hash_map(coeff[0]) and d['degree']==4 and d['mode']=='full_no_spatial_truncation'
assert d['coeff_hashes']==[hash_map(x) for x in coeff] and d['coeff_counts']==[len(x[1]) for x in coeff]
print('PHYSICAL_IB_P4_COEFF_EXACT',d['coeff_hashes'],flush=True)
chain=json.load(open(sys.argv[2]));assert chain['checkpoint_payload']==payload
rows_in=chain['rows'][:100];assert len(rows_in)==100
# Exact Fourier-product time coefficients through order4; all higher temporal
# products rigorously bounded below using coefficient norms, not discarded.
w=[curl(x) for x in coeff];S=[Sm(x) for x in coeff]
Q=[];Zsrc=[];W=[];G=[];Nraw=[]
for n in range(5):
 r=O.coeffsum([(*rawcache(i,n-i),F(1)) for i in range(n+1)]);Nraw.append(r);Zsrc.append(trsource(r))
 Q.append(O.coeffsum([(*O.raw(w[i],coeff[n-i]),F(-1)) for i in range(n+1)]))
 pairs_n=[tensors(w[i],w[n-i]) for i in range(n+1)]
 W.append(O.coeffsum([(*x[0],F(1)) for x in pairs_n]));G.append(O.coeffsum([(*x[1],F(1)) for x in pairs_n]))
 print('PHYSICAL_IB_QUADRATIC_ORDER',n,len(Q[-1][1]),len(W[-1][1]),flush=True)
wt=(1,1,1,2,2,2)
poly={k:[F(0)]*5 for k in ('q2','pfull','piso','paniso','sg','P','GA')}
for n in range(5):
 for i in range(n+1):
  j=n-i;poly['q2'][n]+=normip(Q[i],Q[j]);pf,pi,pa=pres(Zsrc[i],W[j]);poly['pfull'][n]+=pf;poly['piso'][n]+=pi;poly['paniso'][n]+=pa
  poly['sg'][n]+=normip(G[i],S[j],weights=wt);poly['P'][n]+=normip(coeff[i],Nraw[j],1);poly['GA'][n]+=normip(coeff[i],Nraw[j],2)
assert poly['q2'][0]==F(2057,512) and poly['piso'][0]==-F(7979,384) and poly['paniso'][0]==F(123823,5120) and poly['sg'][0]==F(3,2)
assert poly['P'][0]==F(1,2) and poly['GA'][0]==3
assert poly['pfull']==add(poly['piso'],poly['paniso'])
def moment(j):
 o=[F(0)]*9
 for i,x in enumerate(coeff):
  for k,y in enumerate(coeff):o[i+k]+=normip(x,y,j)
 return o
U,Z,A,B=[moment(j) for j in range(4)]
Y=add(poly['P'],A,-nu)
Yp=add(add(add(poly['q2'],poly['pfull']),poly['sg'],-2*nu),poly['GA'],-2*nu)
Yp=add(Yp,B,2*nu**2)
# Shared product numerator evaluated before any interval division.
Num=add(pp(Z,Yp),pp(Y,Y),-4)
un=[vnorm(x) for x in coeff];zn=[vnorm(x,1) for x in coeff];an=[vnorm(x,2) for x in coeff];bn=[vnorm(x,3) for x in coeff]
uinf=[l1(x,0) for x in coeff];ginf=[l1(x,1) for x in coeff];dginf=[l1(x,2) for x in coeff]
# Quadratic coefficient norm envelopes: exact norms <=degree4, safe full-product
# upper envelopes for remaining coefficients n=5..8.
def quad_env(exact,low,high,wts=None):
 return [vnorm(exact[n],w=wts) if n<=4 else sum(low[i]*high[n-i] for i in range(5) if 0<=n-i<5) for n in range(9)]
# S∞, ω∞, A∞ bounded by ginfs; ω L² <=zn; grad ω L²<=an; grad ω∞<=dginf.
qn=quad_env(Q,ginf,zn);pn=quad_env(Zsrc,ginf,zn);wn=quad_env(W,ginf,zn,wt);gn=quad_env(G,dginf,an,wt)
sn=[vnorm(x,w=wt) for x in S]
# Full nonlinear ∇N norm ≤ partial derivative product; raw not projected is safe for center.
nn=[vnorm(Nraw[n],1) if n<=4 else sum(ginf[i]*zn[n-i]+uinf[i]*an[n-i] for i in range(5) if 0<=n-i<5) for n in range(9)]
# 3D periodic homogeneous lattice: sum |k|^-4 <= sum_(n>=1)(24n²+2)/n⁴<52<64, hence Linf error <=8 e3.
def evalrow(l,h):
 e=F(268800)*h**5;ei=8*e
 zv=ts(zn,h);av=ts(an,h);bv=ts(bn,h);uv=ts(un,h);Gv=ts(ginf,h);Uv=ts(uinf,h)
 qv=ts(qn,h);pv=ts(pn,h);wv=ts(wn,h);sv=ts(sn,h);nv=ts(nn,h)
 # Difference on actual full u vs center v for all physical terms.
 eq=ei*zv+(Gv+ei)*e
 ep=ei*zv+(Gv+ei)*e # trace(grad u)^2 L2 error (Frobenius)
 ew=ei*zv+(Gv+ei)*e # omega tensor omega same bound
 en=ei*av+(Gv+ei)*e+ei*av+(Uv+ei)*e # ∇ of advective source conservative
 # ∇(u_e·∇v) = ∇u_e ∇v + u_e ∇²v: first uses ei*zv; av>=zv, conservative.
 # remaining ∇(u·∇e) = ∇u ∇e +u ∇²e.
 eq2=pairerr(qv,eq,qv,eq)+tail_pair(qn,qn,h)
 epress=pairerr(pv,ep,wv,ew)+tail_pair(pn,wn,h)
 esg=ei*av**2+(Gv+ei)*(2*av*e+e**2)+tail_pair(gn,sn,h)
 eP=pairerr(zv,e,nv,en)+tail_pair(zn,nn,h)
 eGA=pairerr(bv,e,nv,en)+tail_pair(bn,nn,h)
 eU=2*uv*e+e*e;eZ=2*zv*e+e*e;eA=2*av*e+e*e;eB=2*bv*e+e*e
 eY=eP+nu*eA;eYp=eq2+epress+2*nu*esg+2*nu*eGA+2*nu**2*eB
 ziv=around(bound(Z,l,h),eZ);uiv=around(bound(U,l,h),eU);yiv=around(bound(Y,l,h),eY)
 assert ziv[0]>0 and uiv[0]>0 and yiv[0]>0
 # Two independent total enclosures, numerator shared before division.
 zc=bound(Z,l,h);yc=bound(Y,l,h);ypc=bound(Yp,l,h)
 enum=pairerr(ma(zc),eZ,ma(ypc),eYp)+4*(2*ma(yc)*eY+eY**2)
 tnum=div(around(bound(Num,l,h),enum),ziv)
 yp=around(ypc,eYp);tnorm=neg(div(sc(sq(yiv),4),ziv));t=inter(tnum,plus(yp,tnorm))
 # Pressure dev multiplier Frobenius <=1, iso <=1/3; shared total bound independently.
 Terms=dict(stretch_q2=around(bound(poly['q2'],l,h),eq2),pressure_total=around(bound(poly['pfull'],l,h),epress),
    pressure_iso=around(bound(poly['piso'],l,h),2*epress/3) # |trace W_n|<=sqrt(3)|W_n|<2|W_n| for each temporal coefficient,pressure_aniso=around(bound(poly['paniso'],l,h),epress),
    viscosity_strain=sc(around(bound(poly['sg'],l,h),esg),-2*nu),viscosity_mixed=iv(0),
    minus_nu_Ap_N=sc(around(bound(poly['GA'],l,h),eGA),-2*nu),
    minus_nu_Ap_visc=sc(around(bound(B,l,h),eB),2*nu**2),normalization=tnorm)
 pressure=inter(Terms['pressure_total'],plus(Terms['pressure_iso'],Terms['pressure_aniso']))
 s=iv(0)
 for key in ('stretch_q2','viscosity_strain','viscosity_mixed','minus_nu_Ap_N','minus_nu_Ap_visc','normalization'):s=plus(s,Terms[key])
 t=inter(t,plus(s,pressure))
 chi=div(mul(uiv,yiv),sc(sq(ziv),nu));assert chi[0]>0
 xi=inter(sub(iv(1),div(iv(1),chi)),[F(0),F(1)]) if chi[0]>1 else ([F(0),F(1)] if chi[1]>1 else iv(0))
 d0=div(sq(uiv),sc(cube(ziv),2*nu**2));weight=mul(xi,d0);Ibs=mul(weight,t);clock=sc(div(ziv,uiv),2*nu)
 return dict(l=l,h=h,chi=chi,xi=xi,d0=d0,clock=clock,Y=yiv,Yprime=yp,Talpha=t,Talpha_correlated=tnum,I_b_s=Ibs,
    terms=Terms,I_b_s_terms={k:mul(weight,v) for k,v in Terms.items()},e3=e,errors=dict(q2=eq2,pressure=epress,sg=esg,P=eP,GA=eGA,Y=eY,Yprime=eYp),physical_split='pressure total and trace+dev alternative, mixed global exact zero')
# Preserve all original 100 intervals; optional uniform refinement into actual subintervals of same true center/error.
DEN=10**14
def outiv(v):
 return [F((v[0]*DEN).numerator//(v[0]*DEN).denominator,DEN),F(-(-(v[1]*DEN).numerator//(v[1]*DEN).denominator),DEN)]
def integrate(row,key):
 return outiv(sc(mul(row['clock'],row[key]),row['h']-row['l']))
result=[];integrals={};all_signs={}
for ix,ch in enumerate(rows_in):
 l,h=F(ch['start']),F(ch['end']);assert l==F(ix,10000) and h==F(ix+1,10000)
 r=evalrow(l,h);r['index']=ix;r['dependency']=ch['row_hash'];result.append(r)
 for key,v in {**r['I_b_s_terms'],'I_b_s':r['I_b_s']}.items():
  all_signs.setdefault(key,{});s=sign(v);all_signs[key][s]=all_signs[key].get(s,0)+1
  for kind,part in [('signed',v),('positive',[max(x,0) for x in v]),('negative',[min(x,0) for x in v])]:
   name=key+'_'+kind;x=outiv(sc(mul(r['clock'],part),h-l));integrals[name]=plus(integrals.get(name,iv(0)),x)
print('PHYSICAL_IB_FIRST100_SUMMARY',json.dumps(enc(dict(signs=all_signs,integrals=integrals)),sort_keys=True),flush=True)
json.dump(enc(dict(scope='same original periodic P4 first100; exact full degree4 coefficient hashes, physical Taylor products through degree4 with rigorous remaining temporal coefficient norms, true anchored H3 error 7d7bf347..., correlated signed numerator; no new PDE propagation/global claim, pressure alternative total not additional budget',checkpoint_payload=payload,chain_terminal=chain['terminal_hash'],rows=result,signs=all_signs,integrals=integrals,poly=poly,Num=Num)),open(sys.argv[3],'w'),sort_keys=True)
