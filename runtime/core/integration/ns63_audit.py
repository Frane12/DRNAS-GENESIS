"""Replay a supplied proof schedule without executing search or hull optimization."""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
from . import ns60,ns61,ns62,ns_fourier as ns
from . import ns63_bootstrap as b
from . import ns63_shear as s

if not __debug__: raise RuntimeError("Run auditor without Python -O")

@lru_cache(None)
def all_shells():
 K=16; out=[]
 for m in range(1,K*K):
  for l in range(isqrt(m)+1):
   v=m-l*l
   if v<=0:continue
   inv=lambda n:F(1024,isqrt(n*1024**2))
   coeff=(ns60.sqrt_upper(F(m))+1)*ns60.sqrt_upper(F(v))*(inv(m+1+2*l)+inv(m+1-2*l))/2
   out.append((m,coeff))
 return out

def audited_g(A,den):
 assert den>0
 K=16; c=F(K+1,K-1)
 high=A*c*K-den*K*K if A*c<=2*den*K else A*A*c*c/(4*den)
 # check ALL shells rather than the search's upper hull
 return max(F(0),high,*(A*c-den*m for m,c in all_shells()))

def check_shear(sh):
 assert sh
 for (k,m,h,p),v in sh.items():
  assert k in ((1,0,0),(-1,0,0)) and m==1 and h==0 and p in (0,1) and v[0]==0
  assert sh[tuple(-i for i in k),m,h,p]==tuple((-1)**p*x for x in v)
 assert not ns.heat(sh) and not ns60.nonlinear(sh,sh)


def verify(task,c):
 try:
  assert type(c) is dict and set(c)=={'method','task_sha256','alpha','beta','refine','switch_index','shear_wave','prefix','tail','infinite','jump','switch_bound','amplitude_upper'}
  assert c['method']=='ns63-shear-switch-v1' and c['task_sha256']==ns61.digest(task)
  _,order,w=ns.parse(task);assert order==3 and c['shear_wave']==[1,0,0]
  assert c['alpha']==c['beta']=='1' and type(c['refine']) is int and c['refine']==8
  ref=ns60.recipe(w,F(1),F(1),F(0),'none')
  assert ns.initial(ref)==ns.initial(w) and all(not ns.dot(k,v) for (k,_,_,_),v in ref.items())
  rows=ns62.rows(ref,ns60.direct_defect(ref),w,8)
  i=c['switch_index']; assert type(i) is int and 0<i<len(rows) and len(c['prefix'])==i
  assert type(c['prefix']) is list and type(c['tail']) is list
  x=F(0)
  for rec,(t,end,m,j) in zip(c['prefix'],rows):
   assert type(rec) is dict and set(rec)=={'t','end','cap','delta','peak','endpoint'}
   assert end is not None and F(rec['t'])==t and F(rec['end'])==end
   q,d=F(rec['cap']),F(rec['delta']); assert q in b.Q and d in b.D and q+d<1
   e=ns62.exp_upper(ns61.up(j/(1-q-d)));assert e is not None
   peak=ns61.up((x+m)*e);assert peak<q and peak==F(rec['peak'])
   x=ns61.up((x*ns61.expneg(d*(end-t))[1]+m)*e); assert x==F(rec['endpoint'])
  t=rows[i][0];sh=s.shear_ref(ref);check_shear(sh)
  A=s.amp(sh);assert A==F(c['amplitude_upper'])
  jump=b.val(ns.combine((1,ref),(-1,sh)),t);assert jump==F(c['jump'])
  x=ns61.up(x+jump);assert x==F(c['switch_bound'])
  assert len(c['tail'])<=512
  for rec in c['tail']:
   assert type(rec) is dict and set(rec)=={'t','end','cap','delta','peak','endpoint'}
   assert F(rec['t'])==t and F(rec['end'])==t+F(1,32)
   q,d=F(rec['cap']),F(rec['delta']);assert 0<q<1 and d>=F(1,64) and q+d<1
   aa=ns61.up(A*ns61.expneg(t)[1]);g=audited_g(aa,1-q-d)
   e=ns62.exp_upper(ns61.up(g*F(1,32))); assert e is not None
   p=ns61.up(x*e);assert p<q and p==F(rec['peak'])
   x=ns61.up(p*ns61.expneg(d*F(1,32))[1]);assert x==F(rec['endpoint']);t+=F(1,32)
  inf=c['infinite'];assert type(inf) is dict and set(inf)=={'t','cap','delta','x','A'}
  q,d=F(inf['cap']),F(inf['delta']); assert 0<=x<q and d>=F(1,64) and q+d<1
  aa=ns61.up(A*ns61.expneg(t)[1]); assert F(inf['t'])==t and F(inf['x'])==x and F(inf['A'])==aa and audited_g(aa,1-q-d)==0
  return True
 except (ValueError,KeyError,TypeError,ArithmeticError,AssertionError,IndexError):return False
