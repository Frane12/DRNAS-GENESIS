#!/usr/bin/env python3
"""Actual P4 endpoint interval certificate. Exact full center, explicit floating
arithmetic enclosure, analytic periodic quadrature, carried continuum error.
No PDE replay or new dissipative debit."""
import sys,json,hashlib,math
from fractions import Fraction as F
import numpy as np
import original_axial_highorder_h1_exact as O
from original_axial_adaptive_h1_recenter import hash_map
sys.set_int_max_str_digits(0)
nu=F(1,1000);eps=F(1,2**52)
def plain(x):return json.dumps(x,sort_keys=True,separators=(',',':'))
def dec(x):
 if isinstance(x,dict):
  if set(x)=={'exact','preview'}:return F(x['exact'])
  return {k:dec(v) for k,v in x.items()}
 if isinstance(x,list):return [dec(v) for v in x]
 return x
def enc(x):
 if isinstance(x,F):return {'exact':str(x),'preview':float(x)}
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,(list,tuple)):return [enc(v) for v in x]
 return x
def up(q):return O.sqrtceil(F(q),10**13)
def k2(k):return sum(i*i for i in k)
def iv(x):return (F(x),F(x))
def ad(a,b):return (a[0]+b[0],a[1]+b[1])
def ng(a):return (-a[1],-a[0])
def su(a,b):return ad(a,ng(b))
def mu(a,b):
 z=[x*y for x in a for y in b];return (min(z),max(z))
def dv(a,b):
 assert b[0]>0
 return mu(a,(1/b[1],1/b[0]))
def sc(a,c):return mu(a,iv(c))
def sq(a):return (F(0) if a[0]<=0<=a[1] else min(x*x for x in a),max(x*x for x in a))
def ar(x,e):return (x-e,x+e)
def ma(a):return max(map(abs,a))
def sqrtiv(x):
 z=up(x);return (max(F(0),z-F(1,10**13)),z)
def expu(x):
 assert x>=0
 y=F(1);term=F(1)
 for n in range(1,65):term*=x/n;y+=term
 t=term*x/65;assert x<66
 return O.ceil(y+t/(1-x/66),10**15)
def sinhup(x):
 e=expu(x);return (e-1/e)/2
def coshup(x):
 e=expu(x);return (e+1/e)/2
def atan_bounds(x):
 s=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(40))
 e=x**81/81
 return s,s+e
p5=atan_bounds(F(1,5));p239=atan_bounds(F(1,239))
pi=(16*p5[0]-4*p239[1],16*p5[1]-4*p239[0])
assert pi[1]-pi[0]<F(1,2**100)
def twiddle(N,m):
 re=[];im=[]
 for j in range(m//2):
  x=F(j,m)*(pi[0]+pi[1]);xerr=F(j,m)*(pi[1]-pi[0])
  cs=sum((-1)**i*x**(2*i)/math.factorial(2*i) for i in range(32))
  sn=sum((-1)**i*x**(2*i+1)/math.factorial(2*i+1) for i in range(32))
  r=float(cs);s=float(sn)
  # Taylor theorem, all sine/cosine derivatives <=1 on real arguments.
  assert abs(F(r)-cs)+xerr+x**63/math.factorial(63)<eps
  assert abs(F(s)-sn)+xerr+x**64/math.factorial(64)<eps
  re.append(r);im.append(s)
 return np.array(re),np.array(im)
def roots(N):return {m:twiddle(N,m) for m in (2**j for j in range(1,N.bit_length()))}
def bitrev(N):
 b=N.bit_length()-1
 return np.array([int(f'{j:0{b}b}'[::-1],2) for j in range(N)])
def fourier(a,N,tw,idx):
 # a finite exact map, |k_i|<N/2; unnormalized inverse, all three axes.
 # IEEE basic double operations only, no FFT vendor/error assumption.
 M=max(F(1),sum(abs(r)+abs(i) for r,i in a.values()))
 rr=np.zeros((N,N,N));ii=np.zeros_like(rr)
 for k,(r,i) in a.items():
  assert max(map(abs,k))<N//2
  p=tuple(x%N for x in k);fr=float(r);fi=float(i)
  assert abs(F(fr)-r)+abs(F(fi)-i)<=2*eps*M
  rr[p]=fr;ii[p]=fi
 E=2*eps*M
 for axis in range(3):
  rr=np.take(np.moveaxis(rr,axis,-1),idx,axis=-1)
  ii=np.take(np.moveaxis(ii,axis,-1),idx,axis=-1)
  for m in tw:
   R=rr.reshape(N,N,N//m,m);I=ii.reshape(N,N,N//m,m)
   ar,br=R[...,:m//2],R[...,m//2:];ai,bi=I[...,:m//2],I[...,m//2:]
   cr,ci=tw[m]
   pr=br*cr-bi*ci;qi=br*ci+bi*cr
   rr=np.concatenate((ar+pr,ar-pr),axis=-1).reshape(N,N,N)
   ii=np.concatenate((ai+qi,ai-qi),axis=-1).reshape(N,N,N)
   # Every exact intermediate butterfly is a sum over a subset of input
   # coefficients times unit roots, <= M. Input component conversion
   # <=2eps M; roots complex error <=2eps. 4 products/2 sums/2 adds,
   # per-complex-operation IEEE round bound <64eps(M+E), including
   # subnormal absolute errors (M>=1), no overflow (assert finite).
   E=2*E+64*eps*(M+E)
  rr=np.moveaxis(rr,-1,axis);ii=np.moveaxis(ii,-1,axis)
 assert np.isfinite(rr).all() and np.isfinite(ii).all()
 ef=float(E);ef=np.nextafter(ef,np.inf);assert F(float(ef))>=E
 assert np.max(np.abs(ii))<=ef
 return (np.nextafter(rr-ef,-np.inf),np.nextafter(rr+ef,np.inf)),E
def down(x):return np.nextafter(x,-np.inf)
def upper(x):return np.nextafter(x,np.inf)
def ai(a,b):return down(a[0]+b[0]),upper(a[1]+b[1])
def ni(a):return -a[1],-a[0]
def si(a,b):return ai(a,ni(b))
def mi(a,b):
 x=a[0]*b[0];y=a[0]*b[1];z=a[1]*b[0];w=a[1]*b[1]
 return down(np.minimum(np.minimum(x,y),np.minimum(z,w))),upper(np.maximum(np.maximum(x,y),np.maximum(z,w)))
def di(a,b):
 assert np.min(b[0])>0
 return mi(a,(down(1/b[1]),upper(1/b[0])))
def qi(a):
 v=a[0]*a[0];w=a[1]*a[1]
 return np.where((a[0]<=0)&(a[1]>=0),0,down(np.minimum(v,w))),upper(np.maximum(v,w))
def fi(x):
 z=float(x);return (down(z),upper(z))
def ci(a,x):return mi(a,fi(F(x)))
def isum(xs):
 a=(0.,0.)
 for x in xs:a=ai(a,x)
 return a
def log1(r):
 # r>=0; 2atanh(r/(2+r)), exact tail for nonnegative points.
 r=(np.maximum(r[0],0),r[1])
 y=di(r,ai(fi(2),r));y=(np.maximum(y[0],0),y[1])
 assert np.max(y[1])<1
 t=y;yy=qi(y);s=y
 for i in range(1,80):
  t=mi(t,yy);s=ai(s,di(t,fi(2*i+1)))
 tail=di(mi(t,yy),mi(fi(161),si(fi(1),yy)))
 return ci((s[0],ai(s,tail)[1]),2)
def meaniv(a,N):
 n=N**3
 assert np.isfinite(a[0]).all() and np.isfinite(a[1]).all()
 M=max(F(1),F(float(np.max(np.abs(a[0])))),F(float(np.max(np.abs(a[1])))))
 # Any binary reduction of n terms, worst-depth n; gamma_n<=2n eps.
 assert 2*n*eps<1
 e=2*n*eps*M
 l=F(float(np.sum(a[0])))/n;h=F(float(np.sum(a[1])))/n
 return l-e,h+e
def amap(A,i):
 d,m=A;return {k:(F(v[2*i],d),F(v[2*i+1],d)) for k,v in m.items() if v[2*i] or v[2*i+1]}
def diff(a,j):return {k:(-k[j]*i,k[j]*r) for k,(r,i) in a.items() if k[j]}
def addmap(a,b,mul=1):
 c=dict(a)
 for k,(r,i) in b.items():
  x,y=c.get(k,(0,0));v=x+mul*r,y+mul*i
  if any(v):c[k]=v
  else:c.pop(k,None)
 return c
def normmap(a):return sum(r*r+i*i for x in a for r,i in x.values())
def group(a):
 keys=set().union(*(set(x) for x in a))
 return {k:up(sum(r*r+i*i for x in a for r,i in [x.get(k,(0,0))])) for k in keys}
def sup(a):return sum(group(a).values())
def support(A):return max(max(map(abs,k)) for k in A)
def strip(grouped,axis,h,kind):
 fn=coshup if kind=='cosh' else sinhup
 vals={k:fn(abs(k)*h) for k in {p[axis] for p in grouped}}
 return sum(v*vals[k[axis]] for k,v in grouped.items())
# Original exact center and original history pins.
ck=json.load(open(sys.argv[1]));payload=ck.pop('payload_sha256');assert hashlib.sha256(plain(ck).encode()).hexdigest()==payload
seg=dec(ck['accepted_state'])['segments'][0];d=seg['data']
C=[O.initial()];O.verify(C[0]);cache={}
def raw(i,j):
 if (i,j) not in cache:cache[i,j]=O.raw(C[i],C[j])
 return cache[i,j]
for n in range(1,5):
 N=O.projection(O.coeffsum([(*raw(i,n-1-i),F(1)) for i in range(n)]))
 C.append(O.scale(O.coeffsum([(*N,F(1)),(*O.diffusion(C[n-1]),F(1))]),F(1,n)));O.verify(C[-1])
assert ck['initial_hash']==hash_map(C[0]) and d['coeff_hashes']==[hash_map(x) for x in C]
ib=dec(json.load(open(sys.argv[2])));assert ib['checkpoint_payload']==payload and len(ib['slabs'])==100
assert ib['subintervals'][-1]['end']==F(1,100)
I0=ib['summary']['signed_integral_I_b'];It=(F(5840353138005,10**12),F(6095823925762,10**12));assert It[0]<=I0[0]<=I0[1]<=It[1]
def endpoint(t,N):
 V=O.coeffsum([(*a,t**i) for i,a in enumerate(C)]);O.verify(V)
 Ur=O.l2square(V,0);Zr=O.l2square(V,1);Ar=O.l2square(V,2)
 u=[amap(V,i) for i in range(3)]
 G=[diff(u[i],j) for i in range(3) for j in range(3)]
 w=[addmap(G[7],G[5],-1),addmap(G[2],G[6],-1),addmap(G[3],G[1],-1)]
 dw=[diff(w[i],j) for i in range(3) for j in range(3)]
 assert normmap(w)==Zr and normmap(dw)==Ar
 R=O.raw(V,V);D,Rm=R
 p={k:(F(sum(k[j]*v[2*j+1] for j in range(3)),D*k2(k)), -F(sum(k[j]*v[2*j] for j in range(3)),D*k2(k))) for k,v in Rm.items() if any(k)}
 Hp=[diff(diff(p,i),j) for i in range(3) for j in range(3)]
 # Check exact pressure convention by projected/nonprojected difference.
 Nd,Nm=O.projection(R)
 pr=[diff(p,j) for j in range(3)]
 for i in range(3):
  assert not addmap(addmap(amap(R,i),amap((Nd,Nm),i),-1),pr[i],-1)
 PP=sum(F(k2(k)*sum(x*y for x,y in zip(v,Nm[k])),V[0]*Nd) for k,v in V[1].items() if k in Nm)
 Y=PP-nu*Ar;k=Y/Zr
 # Analytic strip quadrature one coordinate at a time; all other x real.
 gs={key:group(x) for key,x in [('w',w),('dw',dw),('G',G),('Hp',Hp)]}
 hmax=F(1,32);bounds=None
 for h in [F(i,32) for i in range(1,17)]:
  if any(strip(gs['w'],j,h,'sinh')**2>Zr/2 for j in range(3)):break
  hmax=h
 assert all(strip(gs['w'],j,hmax,'sinh')**2<=Zr/2 for j in range(3))
 W,Dw,Gm,Hm=[max(strip(gs[key],ax,hmax,'cosh') for ax in range(3)) for key in ('w','dw','G','Hp')]
 # Re(1+rho)>=1/2 from imaginary part; complex log principal,
 # |log|r||<=max(log2,log(1+W²/Z)), |arg r|<=pi/2.
 rh=W*W/Zr;bb=2+rh
 grad=2*W*Dw/Zr
 bounds=dict(B=rh*bb,Jb=bb*W*W*Gm/Zr,Db=bb*Dw*Dw/Zr,I=2*grad*grad,F=bb*W*W*Hm/Zr)
 # e^(-Nh) <= 1 / sum_{n=0}^64 (Nh)^n/n! ; exact positive rational.
 exlo=sum((N*hmax)**j/math.factorial(j) for j in range(65))
 assert exlo>1
 qerr={key:O.ceil(6*val/(exlo-1),10**14) for key,val in bounds.items()}
 print('P4_ENDPOINT_STRIP',float(t),N,float(hmax),{key:float(v) for key,v in qerr.items()},flush=True)
 tw=roots(N);idx=bitrev(N)
 node_errors=[]
 def evals(xs):
  z=[]
  for a in xs:
   v,e=fourier(a,N,tw,idx);z.append(v);node_errors.append(e)
  return z
 Wg=evals(w);GG=evals(G);Dwg=evals(dw);HH=evals(Hp)
 rho=isum(qi(a) for a in Wg);rho=di(rho,fi(Zr));rho=(np.maximum(rho[0],0),rho[1])
 b=log1(rho);r=ai(fi(1),rho)
 J=di(isum(mi(mi(Wg[i],GG[3*i+j]),Wg[j]) for i in range(3) for j in range(3)),fi(Zr))
 DD=di(isum(qi(x) for x in Dwg),fi(Zr))
 gr=[ci(di(isum(mi(Wg[i],Dwg[3*i+j]) for i in range(3)),fi(Zr)),2) for j in range(3)]
 P=ni(di(isum(mi(mi(Wg[i],HH[3*i+j]),Wg[j]) for i in range(3) for j in range(3)),fi(Zr)))
 ff={'B':mi(rho,b),'Jb':mi(J,b),'Db':mi(DD,b),'I':di(isum(qi(x) for x in gr),r),'F':mi(P,b)}
 cen={key:ad(meaniv(val,N),ar(0,qerr[key])) for key,val in ff.items()}
 print('P4_ENDPOINT_CENTER',float(t),{key:tuple(float(x) for x in v) for key,v in cen.items()},flush=True)
 # True historical errors, not reset at endpoint. t=0 exact. E3/E4
 # anchored by GENESIS; lower norms from original actual carried radii.
 if t==0:E0=E1=E2=E3=E4=F(0)
 else:
  h=ib['subintervals'][-1]['errors'];E0,E1,E2,E3,E4=[h[f'E{i}'] for i in range(5)]
  assert E3<=F(268800)*t**5 and E4<=F(1275000)*t**5
 U2,Z2,A2=up(Ur),up(Zr),up(Ar)
 dU=(2*U2+E0)*E0;dZ=(2*Z2+E1)*E1;dA=(2*A2+E2)*E2
 Ui=ar(Ur,dU);Zi=ar(Zr,dZ);Ai=ar(Ar,dA)
 assert Ui[0]>0 and Zi[0]>0
 Wv=sum(gs['w'].values());Gv=sum(gs['G'].values());H2=up(normmap(Hp))
 # ||e_omega||inf and ||grad e||inf <=8||e||H3, homogeneous torus.
 ew=8*E3;eG=8*E3;Wu=Wv+ew;Gu=Gv+eG
 erhoinf=(2*Wv+ew)*ew/Zi[0]+Wv*Wv*dZ/(Zi[0]*Zr)
 erho2=(2*Wv+ew)*E1/Zi[0]+Wv*Z2*dZ/(Zi[0]*Zr)
 # log(1+rho) bounded by rho, or use exact atanh log upper.
 def logup(r):
  x=r/(2+r);assert 0<=x<1
  return O.ceil(2*(sum(x**(2*j+1)/(2*j+1) for j in range(60))+x**121/(121*(1-x*x))),10**14)
 bv=logup(Wv*Wv/Zr);bu=logup(Wu*Wu/Zi[0])
 eB=(bu+1)*erho2
 # Signed stretching density j error and weighted j error, L2.
 eJ=(Wu*Wu*E1+Gv*(Wv+Wu)*E1)/Zi[0]+Gv*Wv*Z2*dZ/(Zi[0]*Zr)
 Jv=Gv*Wv*Z2/Zr
 eJb=bu*eJ+Jv*erho2
 eD=(2*A2+E2)*E2/Zi[0]+Ar*dZ/(Zi[0]*Zr)
 eDb=bu*eD+(Ar/Zr)*erhoinf
 grv=2*Wv*A2/Zr
 egr=2*(ew*A2+Wu*E2)/Zi[0]+2*Wv*A2*dZ/(Zi[0]*Zr)
 eI=(2*grv+egr)*egr+grv*grv*erhoinf
 # ||H_p(u)-H_p(v)||2 <= ||tr(G_u²-G_v²)||2
 # by exact full Hessian Fourier projection, norm multiplier 1.
 eH=(Gu+Gv)*E1
 eWeight=(bu*(Wu+Wv)*E1+Wv*Wv*erho2)/Zi[0]+bv*Wv*Z2*dZ/(Zi[0]*Zr)
 uWeight=bu*Wu*(Z2+E1)/Zi[0]
 eF=eWeight*H2+uWeight*eH
 ep={key:O.ceil(v,10**14) for key,v in {'B':eB,'Jb':eJb,'Db':eDb,'I':eI,'F':eF}.items()}
 actual={key:ad(v,ar(0,ep[key])) for key,v in cen.items()}
 # Y=P-nu A, P=Z*mean(j), compare exact center P from raw.
 eP=Zi[1]*eJ+abs(PP/Zr)*dZ;Yi=ar(Y,eP+nu*dA)
 ciu=dv(Zi,Ui);ki=dv(Yi,Zi);chi=dv(ki,sc(ciu,nu));assert chi[0]>1
 xi=su(iv(1),dv(iv(1),chi))
 B=actual['B'];assert B[0]>0
 K=su(ad(ad(actual['Jb'],sc(actual['Db'],nu)),sc(actual['I'],nu/2)),mu(ki,B))
 X=dv(K,sc(mu(ciu,B),nu))
 z=dv(actual['F'],sc(mu(sq(ciu),B),2*nu**2))
 H=ad((max(F(0),z[0]),max(F(0),z[1])),sc(sq(X),F(1,2)))
 S=mu(xi,ad(X,sc(H,F(1,5))))
 out=dict(t=t,N=N,strip=hmax,quadrature_errors=qerr,node_error_max=max(node_errors),center=cen,actual_error=ep,actual=actual,U=Ui,Z=Zi,Y=Yi,chi=chi,xi=xi,K=K,X=X,z=z,H=H,S=S,errors=[E0,E1,E2,E3,E4])
 print('P4_ENDPOINT_ACTUAL',json.dumps(enc(out)),flush=True)
 return out
N=int(sys.argv[3])
A=endpoint(F(0),N);B=endpoint(F(1,100),N)
net=ad(It,su(B['S'],A['S']))
out=dict(scope='Actual periodic endpoint rigorous interval center analytic quadrature plus true historical error; b=log(1+rho), epsilon=1, fixed threshold1, kappa=1/5. No pressure jerk or global continuation claim.',checkpoint_payload=payload,coeff_hashes=d['coeff_hashes'],I_b=It,initial=A,last=B,augmented=net)
print('P4_ENDPOINT_AUGMENTED_SUMMARY',json.dumps(enc(out)),flush=True)
json.dump(enc(out),open(sys.argv[4],'w'),sort_keys=True)
