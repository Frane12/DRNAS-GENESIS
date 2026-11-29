from fractions import Fraction as F
from functools import lru_cache
from . import ns60,ns61,ns62
from math import isqrt
# All p with |p|<K, overcount perpendicular integer squares safely.
K=16
@lru_cache(None)
def shell():
 out={}
 for m in range(1,K*K):
  best=F(0)
  for l in range(isqrt(m)+1):
   s=m-l*l
   if s<=0:continue
   # ± wavevector lengths squared are m+1±2l
   def inv(n): return F(1024,isqrt(n*1024**2))
   c=(ns60.sqrt_upper(F(m))+1)*ns60.sqrt_upper(F(s))*(inv(m+1+2*l)+inv(m+1-2*l))/2
   best=max(best,c)
  out[m]=best
 # remove dominated points; max of affine lines c*A - m*d
 hull=[]
 for m,c in out.items():
  while len(hull)>=2 and (hull[-1][1]-hull[-2][1])*(m-hull[-1][0]) <= (c-hull[-1][1])*(hull[-1][0]-hull[-2][0]):hull.pop()
  hull.append((m,c))
 return hull

def g_bound(A,den):
 c=F(K+1,K-1)
 # for r>=K: A*c*r-den*r^2. If vertex <=K, maximum at K; else max over all reals.
 hi=A*c*K-den*K*K if A*c<=2*den*K else A*A*c*c/(4*den)
 return max(F(0),hi,*(A*v-den*m for m,v in shell()))

def shear_ref(ref):
 # select slow |k|=1 shear along x, exact coefficients. Conjugacy and zero transverse x component required.
 return {key:v for key,v in ref.items() if key[0] in ((1,0,0),(-1,0,0)) and key[1]==1 and key[2]==0}

def amp(ref):
 from collections import defaultdict
 g=defaultdict(lambda:[F(0)]*6)
 for (k,rate,h,ph),v in ref.items():
  assert k in ((1,0,0),(-1,0,0)) and rate==1 and h==0 and v[0]==0
  for i,x in enumerate(v):g[k][i+ph*3]+=x
 return sum(ns60.sqrt_upper(sum(x*x for x in v)) for v in g.values())

def tail(A0,x,t,step=F(1,32),check=lambda:None):
 # finite search plus infinite tail at g=0; x updated using retained delta=1/64 (or adaptive)
 trace=[]
 for n in range(512):
  check()
  A=ns61.up(A0*ns61.expneg(t)[1]); best=None
  for d in (F(1,64),F(1,16),F(1,8),F(1,4),F(1,2)):
   for i in range(1,64):
    q=F(i,64)
    if q<=x or q+d>=1:continue
    g=g_bound(A,1-q-d)
    if not g:
     return trace,dict(t=str(t),cap=str(q),delta=str(d),x=str(x),A=str(A))
    e=ns62.exp_upper(ns61.up(g*step))
    if e is None:break
    peak=ns61.up(x*e)
    if peak<q:
     y=ns61.up(peak*ns61.expneg(d*step)[1]); v=(y,q,d,peak)
     if best is None or v<best:best=v
     break
  if best is None:return None,dict(t=str(t),x=str(x),intervals=len(trace))
  x,q,d,p=best; trace.append(dict(t=str(t),end=str(t+step),cap=str(q),delta=str(d),peak=str(p),endpoint=str(x))); t+=step
 return None,dict(t=str(t),x=str(x),intervals=len(trace))
