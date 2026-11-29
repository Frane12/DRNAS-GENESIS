from . import ns62,ns61,ns60,ns_fourier as ns
from fractions import Fraction as F
from functools import lru_cache
D=tuple(F(i,64) for i in (1,2,4,8,12,16,24,32,40,48,56))
Q=tuple(F(i,128) for i in range(1,128))
@lru_cache(maxsize=300000)
def exp(j,q,d):return ns62.exp_upper(ns61.up(j/(1-q-d)))
def step(x,row,check=lambda:None):
 t,end,m,j=row; best=None
 for d in D:
  check()
  if x+m+d>=1:break
  for q in Q:
   if q<=x+m:continue
   if q+d>=1:break
   e=exp(j,q,d)
   if e is None:break
   p=ns61.up((x+m)*e)
   if p<q:
    decay=ns61.expneg(d*(end-t))[1] if end is not None else F(1)
    y=ns61.up((x*decay+m)*e)
    v=(y,q,d,p)
    if best is None or v<best:best=v
    break
 return best

def val(field,t):
 # upper bound of norm of difference with interval coefficients. combine real+imag, take vector norm upper.
 from collections import defaultdict
 grp=defaultdict(lambda:[[F(0)]*6,[F(0)]*6])
 for (k,rate,h,phase),vec in field.items():
  lo,hi=ns61.expneg(rate*t); a,b=grp[k];s=t**h
  for i,c in enumerate(vec):
   i+=phase*3; a[i]+=c*s*(lo if c>=0 else hi); b[i]+=c*s*(hi if c>=0 else lo)
 return ns61.up(sum(ns.inverse_wave_bound(k)*ns60.sqrt_upper(sum(max(abs(i),abs(j))**2 for i,j in zip(a,b))) for k,(a,b) in grp.items()))
