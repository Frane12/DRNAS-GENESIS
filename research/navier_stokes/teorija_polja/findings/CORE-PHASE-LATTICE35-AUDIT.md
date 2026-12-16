# 16.12.2026 — PHASE-LATTICE35: fixed-state positive projection work enclosure

Base main 204416d68b9307af36158fc3ee6a16ce79b47d07 (6.48R). SLOW-HIGH32 run 49711049700: smoke + six successful evolution jobs, seven artifact IDs unchanged from the previous ledger (16966416303, 16964729138, 16964458136, 16963368437, 16961225243, 16959857027, 16959811060). No new physical trajectory or new job log since previous audit; latest orchestration independently verified two final scalar ZIPs as reported in 6.48R, no full fields. This turn did not download these again. Checked push runs for latest main (none) and SLOW-HIGH32 source (completed), plus #291 recent comments. No repo-wide exhaustive run listing available from this connector. No new dispatch or rerun.

## Exact phase reduction and a numerical interval enclosure, not a DNS trajectory

Use the identical HALF-BAND33 control (not new independent evidence): u has positive modes k1=(4,-2,-2), k2=(2,0,2), 2k2=(4,0,4), with coefficients (-1,-1,-1), (-1,-1,1), (-i,0,i), plus conjugates. The two independent integer wavevectors generate a rank-two phase lattice. The map x -> (theta1,theta2)=(k1.x,k2.x) mod 2pi pushes normalized Haar measure of T^3 to normalized Haar measure of T^2 (each nonzero phase Fourier character has nonzero physical wavevector). Every clipping and differential operation preserves this phase dependence. This is a fixed-state validation improvement exploiting exact symmetry, not assumed for generic fields.

Let F_m=(1-m/|u|)_+^2 u tensor u, m=2, Phi=|u|^2 u/2, B=grad (I-M_7) Pi Phi (physical gradient and physical Leray projection), I=-mean(B:F_m). In phase coordinates u modes are (1,0),(0,1),(0,2) and negatives; B has 24 nonzero modes with |k|_infty <= 6 in phase index, NOT the physical cutoff. With Delta_theta the phase Laplacian, the proof of 6.48R applies in two dimensions, where there are 8j lattice offsets of infinity norm j:

    |I_N-I| <= ||B||_2 sqrt(8 zeta(3))/(N-6)^2 ||Delta_theta F_m||_2, N>12.

This follows from Cauchy-Schwarz for distinct aliases k+N*l (N>12), Parseval and absolute convergence of the H^2 Fourier series in two dimensions. The physical units of B and stress are unchanged; phase derivatives are with respect to dimensionless angles. Do not substitute phase derivatives for physical derivatives in the NS evolution. The same pointwise Hessian bound from 6.48R yields

    ||Delta_theta F_m||_2 <= sqrt(5)||grad_theta u||_4^2 + 2|| |u| |Delta_theta u| ||_2.

Exact Gaussian-rational convolution gives ||B||_2^2=27572, ||grad_theta u||_4^4=1204, || |u| |Delta_theta u| ||_2^2=1652. Since sqrt(27572)<167, sqrt(6020)<78, sqrt(1652)<41, and sqrt(8 zeta(3))<4 (integral comparison zeta(3)<1.5), a rational upper bound is 106880/(N-6)^2. No fitting.

Local reproduction: Python, SymPy exact coefficients; NumPy binary64 interval operations expanded by nextafter in each direction, including sqrt/division, no trig library dependency: generate roots of unity by half-angle starting at (0,1) and interval complex multiplication. Check exact rational inclusion of converted coefficients. Sequential outward sum and exact rational endpoint comparison. Assumes IEEE-754 round-to-nearest basic arithmetic/sqrt and correct nextafter. No external formal verification.

| phase nodes per direction | quadrature enclosure (rounded outward) | rigorous alias upper | consequence |
|---|---|---|---|
| 64 | [33.09444079,33.09444081] | 26720/841 | I>1.32 |
| 128 | [33.09482702,33.09482704] | 26720/3721 | I>25.91 |
| 256 | [33.09481223,33.09481226] | 5344/3125 | 31.38<I<34.81 |

The local script explicitly checked the last interval using exact Fraction endpoint subtraction. Thus a strictly positive complementary projection pairing survives clipping for the SAME control field, despite the old zero-tail diagnostic. No need for a new evolution or a cubic padded mesh for this special case. This is a validated numerical enclosure under the stated arithmetic model, not a proof of sign of physical pressure work on general trajectories. No change to P0: the signed cumulative high work plus slow work and full viscosity on unbounded record blocks remains open; R3 OPEN. Next step: get a same-state full Fourier checkpoint from a relevant real trajectory and inspect its mode lattice; generic rank-three cases need the 6.48R 3D bound/local refinement. No more dt duplicates.

## Reproduction (local run, not CI)

```python
import numpy as np
from fractions import Fraction as F
import sympy as sp
I=sp.I
u={(1,0):sp.Matrix([-1,-1,-1]),(0,1):sp.Matrix([-1,-1,1]),(0,2):sp.Matrix([-I,0,I])}
u.update({(-a,-b):v.conjugate() for (a,b),v in list(u.items())})
def add(k,l):return tuple(a+b for a,b in zip(k,l))
def mul(p,q,fun,zero):
 r={}
 for k,a in p.items():
  for l,b in q.items():
   j=add(k,l);r[j]=r.get(j,zero)+fun(a,b)
 return {k:sp.simplify(v) for k,v in r.items()}
def wave(k):
 a,b=k
 return sp.Matrix([4*a+2*b,-2*a,-2*a+2*b])
e=mul(u,u,lambda a,b:a.dot(b)/2,0)
phi=mul(e,u,lambda a,b:a*b,sp.zeros(3,1))
B={}
for k,v in phi.items():
 w=wave(k)
 if max(abs(x) for x in w)>7:
  v=v-w*(w.dot(v)/w.dot(w)); B[k]=sp.simplify(I*v*w.T)
B={k:v for k,v in B.items() if v!=sp.zeros(3,3)}
def norm2(p):return sp.simplify(sum(sum(x*sp.conjugate(x) for x in v) for v in p.values()))
grad2={}
for j in range(2):
 du={k:I*k[j]*v for k,v in u.items()};g=mul(du,du,lambda a,b:a.dot(b),0)
 for k,v in g.items():grad2[k]=grad2.get(k,0)+v
lap={k:-(k[0]**2+k[1]**2)*v for k,v in u.items()};lap2=mul(lap,lap,lambda a,b:a.dot(b),0)
G=sp.simplify(sum(x*sp.conjugate(x) for x in grad2.values()))
W=sp.simplify(2*sum(v*lap2.get((-k[0],-k[1]),0) for k,v in e.items()))
BB=norm2(B)
assert (BB,G,W)==(27572,1204,1652)
assert len(B)==24 and max(max(abs(x) for x in k) for k in B)==6
def down(x):return np.nextafter(x,-np.inf)
def up(x):return np.nextafter(x,np.inf)
class IV:
 def __init__(self,l,h=None):
  self.l=np.asarray(l,dtype=float);self.h=self.l if h is None else np.asarray(h,dtype=float)
 def __add__(a,b):
  if not isinstance(b,IV):b=IV(b)
  return IV(down(a.l+b.l),up(a.h+b.h))
 __radd__=__add__
 def __neg__(a):return IV(-a.h,-a.l)
 def __sub__(a,b):return a+-b if isinstance(b,IV) else a+IV(-b)
 def __mul__(a,b):
  if not isinstance(b,IV):b=IV(b)
  x=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h]
  return IV(down(np.minimum.reduce(x)),up(np.maximum.reduce(x)))
 __rmul__=__mul__
 def sq(a):
  return IV(np.maximum(0,down(np.minimum(a.l*a.l,a.h*a.h)))*((a.l>0)|(a.h<0)),up(np.maximum(a.l*a.l,a.h*a.h)))
 def sqrt(a):return IV(np.maximum(0,down(np.sqrt(np.maximum(0,a.l)))),up(np.sqrt(np.maximum(0,a.h))))
 def inv(a):
  assert np.all(a.l>0)
  return IV(down(1/a.h),up(1/a.l))
 def pos(a):return IV(np.maximum(a.l,0),np.maximum(a.h,0))
def rational_iv(v):
 f=float(v);lo,hi=down(f),up(f)
 assert sp.Rational(float(lo))<=v<=sp.Rational(float(hi))
 return IV(lo,hi)
def roots(N):
 c,s=IV(0),IV(1);n=4
 while n<N:
  cnew=((1+c)*0.5).sqrt();s=s*0.5*cnew.inv();c=cnew;n*=2
 z=[(IV(1),IV(0))]
 for j in range(1,N):
  x,y=z[-1];z.append((x*c-y*s,x*s+y*c))
 return IV(np.array([a.l for a,b in z]),np.array([a.h for a,b in z])),IV(np.array([b.l for a,b in z]),np.array([b.h for a,b in z]))
def calculate(N):
 c,s=roots(N);ids=np.arange(N);phase={}
 def trig(k):
  if k not in phase:
   idx=(k[0]*ids[:,None]+k[1]*ids[None,:])%N
   phase[k]=IV(c.l[idx],c.h[idx]),IV(s.l[idx],s.h[idx])
  return phase[k]
 def field(p,shape):
  out=[IV(np.zeros((N,N))) for _ in range(shape)]
  for k,v in p.items():
   if k<(0,0):continue
   C,S=trig(k)
   for j,x in enumerate(v):
    if x==0:continue
    out[j]=out[j]+(C*rational_iv(sp.re(x))-S*rational_iv(sp.im(x)))*2
  return out
 U=field(u,3);BF=field(B,9);speed=sum(x.sq() for x in U).sqrt()
 denom=IV(np.maximum(speed.l,2),np.maximum(speed.h,2))
 weight=(IV(1)-denom.inv()*2).pos().sq()
 val=-sum(BF[3*i+j]*U[i]*U[j]*weight for i in range(3) for j in range(3))
 lo=0.;hi=0.
 for a,b in zip(val.l.ravel(),val.h.ravel()):lo=down(lo+a);hi=up(hi+b)
 q=IV(lo,hi)*(1/N**2)
 err=F(106880,(N-6)**2)
 low=F(float(q.l))-err;high=F(float(q.h))+err
 assert low>0
 if N==256:assert low>F(3138,100) and high<F(3481,100)
 print(N,q.l,q.h,err,float(low),float(high))
for n in [64,128,256]:calculate(n)
```
