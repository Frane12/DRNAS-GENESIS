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
# Exact final original recentered state and full carried history, no new PDE.
import original_axial_gmp_streamed_moment_resume_h1 as RS
import time
RS.seg.packed.packed_raw=RS.seg.segmented
RS.durable.packed_raw=RS.seg.segmented
RS.durable.whole_raw=RS.seg.whole_guarded
RS.seg.deadline=time.monotonic()+1200
old=dec(json.load(open(sys.argv[1])));ck=json.load(open(sys.argv[2]));payload=ck.pop('payload_sha256')
assert hashlib.sha256(plain(ck).encode()).hexdigest()==payload
bar=dec(json.load(open(sys.argv[3])));qfull=dec(json.load(open(sys.argv[4])))
assert qfull['checkpoint_payload']==payload==bar['payload_sha256']
assert ck['center_hash']==bar['center_hash']
assert ck['initial_hash']=='ac7a3fd9f364460f14bd3f1d9ca1be90b91f0f6c1e477074462d990f8ce4264f'
assert F(ck['t'])==bar['terminal_time']==F(2234,10000) and ck['accepted_count']==66
assert len(qfull['rows'])==2234 and len(bar['segments'])==66
V=(int(ck['denominator']),{tuple(map(int,k)):tuple(map(int,v)) for k,v in ck['coefficients']})
O.verify(V);assert hash_map(V)==ck['center_hash'] and len(V[1])==12746
assert F(ck['E'])==bar['radii'][0] and F(ck['X'])==bar['radii'][1]
# Continuous actual mask fast0=Z'/Z−2nu c=2nu c(chi−1)>0 on every slab.
active=[]
for i,r in enumerate(qfull['rows']):
 assert r['index']==i and r['start']==F(i,10000) and r['end']==F(i+1,10000)
 assert r['record']=='all' and r['bessel']['fast0_sign']=='positive'
 active.append(r['bessel']['fast0_margin'][0])
assert min(active)>0
def endpoint(t,N):
 assert t==F(2234,10000);O.verify(V)
 Ur=O.l2square(V,0);Zr=O.l2square(V,1);Ar=O.l2square(V,2)
 u=[amap(V,i) for i in range(3)]
 G=[diff(u[i],j) for i in range(3) for j in range(3)]
 w=[addmap(G[7],G[5],-1),addmap(G[2],G[6],-1),addmap(G[3],G[1],-1)]
 dw=[diff(w[i],j) for i in range(3) for j in range(3)]
 assert normmap(w)==Zr and normmap(dw)==Ar
 R=RS.durable.packed_raw(V,V,diagonal=True,max_bytes=32<<20);D,Rm=R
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
 tw=roots(N);idx=bitrev(N)
 node_errors=[]
 def evals(xs):
  z=[]
  for a in xs:
   v,e=fourier(a,N,tw,idx);z.append(v);node_errors.append(e)
  return z
 Wg=evals(w);GG=evals(G);Dwg=evals(dw);HH=evals(Hp)
 # Sup for real trigonometric vector polynomial from certified grid values:
 # in 1D at scalar-projected maximum f'=0; classical trig Bernstein
 # ||f''||∞≤K²||f||∞ gives nearest grid deficit ≤K²(π/N)²/2.
 # Apply coordinatewise while all other coordinates are fixed. Vector norm
 # via unit scalar projection at maximal point. No interpolation assumption.
 def sample_sup(fields,maps):
  z=0.
  for a in fields:
   m=np.maximum(np.abs(a[0]),np.abs(a[1]))
   z=upper(z+upper(m*m))
  g=up(F(float(np.max(z))))
  K=[max(abs(k[j]) for x in maps for k in x) for j in range(3)]
  c=F(1)
  for k in K:
   a=1-F(k*k,2)*(pi[1]/N)**2
   assert a>0
   c/=a
  return c*g
 real_sup={key:sample_sup(v,m) for key,v,m in [('w',Wg,w),('G',GG,G),('dw',Dwg,dw),('Hp',HH,Hp)]}
 real_sup={key:min(real_sup[key],sum(gs[key].values())) for key in real_sup}
 print('P4_LATE_REAL_SUP_CERT',{k:float(v) for k,v in real_sup.items()},flush=True)
 # Sharper zero-free strip: Im w(x+i h e_j) has exact Fourier
 # multiplier i*sinh(k_j h). Approximate only this transcendental
 # scalar by rational series, explicitly retain modewise error.
 def sh_approx(x):
  if x==0:return F(0)
  t=abs(x);term=t;v=t
  for n in range(1,32):
   term*=t*t/((2*n)*(2*n+1));v+=term
  nextterm=term*t*t/(64*65)
  assert t*t<66*67
  tail=nextterm/(1-t*t/(66*67))
  q=F(v.numerator*10**15//v.denominator,10**15)
  assert v-q+tail<=F(1,10**14)
  return q if x>0 else -q
 def imag_bound(h,j):
  # Absolute discrepancy <=1e-14 l1(w); the shifted imaginary map
  # is real by conjugate symmetry and contains every original mode.
  sh={k:sh_approx(k*h) for k in {p[j] for x in w for p in x}}
  wm=[{k:(-sh[k[j]]*im,sh[k[j]]*re) for k,(re,im) in x.items() if sh[k[j]]}
      for x in w]
  if all(not x for x in wm):return F(0)
  z=evals(wm)
  return sample_sup(z,wm)+sum(gs['w'].values())/10**14
 # For fixed other coordinates real, each scalar projection of Im w is
 # harmonic in the strip variable and periodic, so its max occurs at
 # boundary ±h, whose Euclidean norm equals by conjugate symmetry.
 # This certifies Re(1+rho)>=1/2 for all |Im x_j|≤h.
 hmax=F(1,16);imag=()
 for h in [F(1,4),F(7,32),F(3,16),F(5,32),F(1,8),F(3,32),F(1,16)]:
  vals=[]
  for j in range(3):
   v=min(strip(gs['w'],j,h,'sinh'),imag_bound(h,j));vals.append(v)
   if v*v>Zr/2:break
  print('P4_IMAG_STRIP_CANDIDATE',float(h),[float(x) for x in vals],flush=True)
  if len(vals)==3 and all(x*x<=Zr/2 for x in vals):
   hmax=h;imag=vals;break
 assert len(imag)==3
 def complex_sup(key):
  # Fourier cosh bound, intersect with real sup plus exact paired
  # Fourier shift difference ≤sum |a_k|sinh(|k_j|h).
  return max(min(strip(gs[key],ax,hmax,'cosh'),
                 real_sup[key]+strip(gs[key],ax,hmax,'sinh')) for ax in range(3))
 W,Dw,Gm,Hm=[complex_sup(key) for key in ('w','dw','G','Hp')]
 rh=W*W/Zr
 # |log(1+rho)|≤max(log2,log(1+|rho|))+pi/2.
 # Bound log(1+rh) by integer ceil(log_2(1+rh)), computed exactly.
 lm=1
 while F(2)**lm<1+rh:lm+=1
 bb=2+lm
 grad=2*W*Dw/Zr
 bounds=dict(B=rh*bb,Jb=bb*W*W*Gm/Zr,Db=bb*Dw*Dw/Zr,I=2*grad*grad,F=bb*W*W*Hm/Zr)
 exlo=sum((N*hmax)**j/math.factorial(j) for j in range(65))
 assert exlo>1
 qerr={key:O.ceil(6*val/(exlo-1),10**14) for key,val in bounds.items()}
 print('P4_ENDPOINT_STRIP',float(t),N,float(hmax),{key:float(v) for key,v in qerr.items()},flush=True)
 rho=isum(qi(a) for a in Wg);rho=di(rho,fi(Zr));rho=(np.maximum(rho[0],0),rho[1])
 b=log1(rho);r=ai(fi(1),rho)
 J=di(isum(mi(mi(Wg[i],GG[3*i+j]),Wg[j]) for i in range(3) for j in range(3)),fi(Zr))
 DD=di(isum(qi(x) for x in Dwg),fi(Zr))
 gr=[ci(di(isum(mi(Wg[i],Dwg[3*i+j]) for i in range(3)),fi(Zr)),2) for j in range(3)]
 P=ni(di(isum(mi(mi(Wg[i],HH[3*i+j]),Wg[j]) for i in range(3) for j in range(3)),fi(Zr)))
 ff={'B':mi(rho,b),'Jb':mi(J,b),'Db':mi(DD,b),'I':di(isum(qi(x) for x in gr),r),'F':mi(P,b)}
 cen={key:ad(meaniv(val,N),ar(0,qerr[key])) for key,val in ff.items()}
 print('P4_ENDPOINT_CENTER',float(t),{key:tuple(float(x) for x in v) for key,v in cen.items()},flush=True)
 # Original actual propagated poly_radii, including thermal remainder.
 E0,E1,E2,E3=bar['radii']
 assert E0>0 and E1>0 and E2>0 and E3>0
 U2,Z2,A2=up(Ur),up(Zr),up(Ar)
 dU=(2*U2+E0)*E0;dZ=(2*Z2+E1)*E1;dA=(2*A2+E2)*E2
 Ui=ar(Ur,dU);Zi=ar(Zr,dZ);Ai=ar(Ar,dA)
 def intersect(a,b):
  t=(max(a[0],b[0]),min(a[1],b[1]));assert t[0]<=t[1];return t
 Ui,Zi,Ai=[intersect(x,y) for x,y in zip((Ui,Zi,Ai),bar['moment_intervals'][:3])]
 dU=ma(su(Ui,iv(Ur)));dZ=ma(su(Zi,iv(Zr)));dA=ma(su(Ai,iv(Ar)))
 assert Ui[0]>0 and Zi[0]>0
 Wv=real_sup['w'];Gv=real_sup['G'];H2=up(normmap(Hp))
 # ||e_omega||inf and ||grad e||inf <=8||e||H3, homogeneous torus.
 # Optional rigorous l1 frequency split before crude 8E3. Max norm shell n
 # contains 24n²+2 points, |k|≥n; tail sums by integral test.
 # Applies to both gradient and curl tensor Euclidean norms (solenoidal).
 opts=[(8*E3,0)]
 for R in [1,2,4,8,16,24,32,48,64,96,128,192,256,384,512]:
  n=(2*R+1)**3-1
  bound=up(F(n))*E1+up(F(24,R)+F(2,3*R**3))*E3
  opts.append((bound,R))
 ew,Rsplit=min(opts);eG=ew;Wu=Wv+ew;Gu=Gv+eG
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
 # Compare weighted d in L2, avoid expensive pointwise rho error.
 Dsup=real_sup['dw']
 eDb=bu*eD+Dsup*A2*erho2/Zr
 # I=4/Z ||T(w,Z) dot Dw||₂², T=w/sqrt(Z+|w|²).
 # ||T||∞≤1, w-Lipschitz ≤1/sqrt(Zlo), Z-Lipschitz ≤1/(2Zlo).
 # Use certified center Dw∞, not true high-frequency sup.
 zroot=sqrtiv(Zi[0])[0];assert zroot>0
 eT=E1/zroot+dZ/(2*Zi[0])
 ea=E2+Dsup*eT
 av=up(max(F(0),cen['I'][1])*Zr/4)
 eI=4*(2*av+ea)*ea/Zi[0]+4*av*av*dZ/(Zi[0]*Zr)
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
 ciu=dv(Zi,Ui);ki=dv(Yi,Zi);chi=dv(ki,sc(ciu,nu))
 # Same true final cell h=Y/Z² from original Bessel, may sharpen Y and chi.
 hs=qfull['rows'][-1]['bessel']['h']
 chi=intersect(chi,dv(mu(Ui,hs),iv(nu)))
 Yi=intersect(Yi,mu(hs,sq(Zi)));ki=dv(Yi,Zi)
 assert chi[0]>1
 xi=su(iv(1),dv(iv(1),chi))
 B=intersect(actual['B'],(F(2,3),max(F(2,3),actual['B'][1])));assert B[0]>0
 K=su(ad(ad(actual['Jb'],sc(actual['Db'],nu)),sc(actual['I'],nu/2)),mu(ki,B))
 X=dv(K,sc(mu(ciu,B),nu))
 z=dv(actual['F'],sc(mu(sq(ciu),B),2*nu**2))
 H=ad((max(F(0),z[0]),max(F(0),z[1])),sc(sq(X),F(1,2)))
 S=mu(xi,ad(X,sc(H,F(1,5))))
 out=dict(t=t,N=N,strip=hmax,quadrature_errors=qerr,node_error_max=max(node_errors),center=cen,actual_error=ep,actual=actual,U=Ui,Z=Zi,Y=Yi,chi=chi,xi=xi,K=K,X=X,z=z,H=H,S=S,errors=[E0,E1,E2,E3],gradient_error_inf=ew,gradient_split_R=Rsplit,real_sup_bounds=real_sup,imag_strip_bounds=imag,analytic_bound= bounds)
 print('P4_LATE_ENDPOINT_ACTUAL_PREVIEW',json.dumps(brief(out)),flush=True)
 return out
# Exact threshold activation primitive: chi_s=d0*Talpha−chi,
# I_b,s=xi*chi_s+(chi−1)_+, xi=(chi−1)_+/chi.
# G(chi)=chi−1−log chi for chi>1, zero for chi<=1.
# For all true active slabs, ∫(chi−1)ds=log(UZ_b/(UZ_a)).
def gridiv(x,d=10**10):
 return (F(x[0].numerator*d//x[0].denominator,d),F(-(-x[1].numerator*d//x[1].denominator),d))
def logp(x):
 assert x>0
 # Shift by powers of two to reduce atanh ratio; exact log2 handled similarly.
 def unit(y):
  z=(y-1)/(y+1);q=abs(z);term=z;v=F(0)
  for n in range(80):v+=2*term/(2*n+1);term*=z*z
  rem=2*q**161/(161*(1-q*q))
  return ar(v,rem)
 j=0
 while x>2:x/=2;j+=1
 while x<1:x*=2;j-=1
 return ad(unit(x),sc(unit(F(2)),j))
def logiv(x):
 x=gridiv(x);assert x[0]>0
 return (logp(x[0])[0],logp(x[1])[1])
def G(x):
 x=gridiv(x);assert x[0]>1
 # G increasing for active chi>1. Keep common endpoint correlation.
 l=logp(x[0]);h=logp(x[1])
 return (x[0]-1-l[1],x[1]-1-h[0])
def Ib(a,b):
 return ad(su(G(b['chi']),G(a['chi'])),logiv(dv(mu(b['U'],b['Z']),mu(a['U'],a['Z']))))
def brief(x):
 if isinstance(x,F):return float(x)
 if isinstance(x,list) or isinstance(x,tuple):return [brief(v) for v in x]
 if isinstance(x,dict):return {k:brief(v) for k,v in x.items()}
 return x
N=int(sys.argv[5]);Cend=endpoint(F(2234,10000),N)
A=old['initial'];B=old['last'];I02=old['I02'];I2T=Ib(B,Cend);I0T=Ib(A,Cend)
I0Tsum=ad(I02,I2T)
I0T=(max(I0T[0],I0Tsum[0]),min(I0T[1],I0Tsum[1]));assert I0T[0]<=I0T[1]
net2T=ad(I2T,su(Cend['S'],B['S']));net0T=ad(I0T,su(Cend['S'],A['S']))
out=dict(scope='Actual periodic final recentered endpoint exact full Fourier map and carried norm barriers, true active all2234 via fast0 >0. Exact threshold primitive and energy endpoint telescope, no higher derivative or new PDE. No global proof.',checkpoint_payload=payload,center_hash=ck['center_hash'],active_count=2234,active_fast0_lower=min(active),I02=I02,I2T=I2T,I0T=I0T,initial=A,middle=B,last=Cend,augmented_2T=net2T,augmented_0T=net0T)
summary={k:out[k] for k in ('active_count','active_fast0_lower','I02','I2T','I0T','augmented_2T','augmented_0T')}
print('P4_LATE_AUGMENTED_SUMMARY',json.dumps(brief(summary)),flush=True)
print('P4_LATE_AUGMENTED_OUTWARD',json.dumps({k:[str(z) for z in gridiv(v,10**6)] for k,v in summary.items() if isinstance(v,(list,tuple))}),flush=True)
json.dump(enc(out),open(sys.argv[6],'w'),sort_keys=True)
