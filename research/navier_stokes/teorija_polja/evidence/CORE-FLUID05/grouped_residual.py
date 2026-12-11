from fractions import Fraction as Q
from math import comb,isqrt,factorial
import json
NU=Q(2,25); AMP=Q(1,5); GRID=10**12

def up(x): return Q(-(-x.numerator*GRID//x.denominator),GRID)
def sqrtup(x):
 n=-(-(x*GRID**2).numerator//(x*GRID**2).denominator); r=isqrt(n);return Q(r+(r*r<n),GRID)
def moment(k):
 v=1
 for n in range(1,k//2+1):v*=2*n+1
 return Q(v)
def mom(k,grouped):
 if k%2==0:return moment(k)
 return Q(2**((k+1)//2)*factorial((k+1)//2))*Q(4,5) if grouped else sqrtup(moment(k-1)*moment(k+1))
def add(*ps):return [sum((p[i] for p in ps if i<len(p)),Q(0)) for i in range(max(map(len,ps)))]
def mul(a,b):
 out=[Q(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):out[i+j]+=x*y
 return out
def integ(p):return [Q(0)]+[v/(i+1) for i,v in enumerate(p)]
def ev(p,t):
 s=Q(0)
 for x in reversed(p):s=s*t+x
 return s
def conv(a,b,j):return add(*([comb(j+1,i)*x for x in mul(a[i],b[j+1-i])] for i in range(j+2)))
def envelopes(order,grouped):
 h=[[AMP*mom(j+1,grouped)*(Q(7,6)+Q(11,14)*Q(2,3)**(j+1) if grouped else 2+Q(2,3)**(j+1))] for j in range(order+2)]
 if order==0:return mul(h[0],h[0]),conv(h,h,-1),h[1]
 p=h;d=[integ(conv(p,p,j)) for j in range(order+1)];c=[add(p[j],d[j]) for j in range(order+1)]
 for n in range(1,order):
  nd=[integ(add(conv(p,d,j),conv(d,p,j),conv(d,d,j))) for j in range(order+1-n)]
  p,c,d=c,[add(c[j],nd[j]) for j in range(len(nd))],nd
 f=add(conv(p,d,-1),conv(d,p,-1),conv(d,d,-1));assert not any(f[:order]);return mul(c[0],c[0]),f,c[1]
def advance(x,mass,force):
 # fixed positive dissipation reserve, try barriers; exp(a)<=1/(1-a) for 0<=a<1.
 best=None
 for i in range(1,20):
  b=NU*Q(i,20); den=NU*Q(99,100)-b
  if x>=b or den<=0:continue
  a=mass/den
  if a>=1:continue
  u=up((x+force)/(1-a))
  if u<b and (best is None or u<best):best=u
 return best

def run(order,grouped,h=Q(1,2000),limit=Q(1,2)):
 m,f,g=envelopes(order,grouped); mi,fi=integ(m),integ(f); x=Q(0); t=Q(0); hist=[]
 while t<limit:
  r=min(t+h,limit); mass=ev(mi,r)-ev(mi,t);force=ev(fi,r)-ev(fi,t); y=advance(x,mass,force)
  if y is None:break
  x=y;t=r
  if t in (Q(1,10),Q(1,5),Q(3,10),Q(2,5)):hist.append([str(t),float(x)])
 return dict(order=order,grouped=grouped,t=str(t),error=str(x),error_float=float(x),checkpoints=hist,step=str(h),limit=str(limit))
if __name__=='__main__':
 rows=[]
 for n in range(5):
  for g in (False,True):
   r=run(n,g);rows.append(r);print(json.dumps(r),flush=True)
