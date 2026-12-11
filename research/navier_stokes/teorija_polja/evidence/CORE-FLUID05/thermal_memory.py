from fractions import Fraction as Q
from math import isqrt, comb, factorial
import json
GRID=10**14
A=Q(1,5);NU=Q(2,25);K=Q(1,2)
WIDTHS=(Q(1),Q(1),Q(3,2))
def up(x):
 x=Q(x); return Q(-(-x.numerator*GRID//x.denominator),GRID)
def rootup(x):
 y=x*GRID**2;n=-(-y.numerator//y.denominator);r=isqrt(n);return Q(r+int(r*r<n),GRID)
def moment(k):
 if k%2:return 2**((k-1)//2)*factorial((k+1)//2)*rootup(Q(355,226))
 v=1
 for n in range(3,k+2,2):v*=n
 return Q(355,452)*v
def H(t,j,grouped=False):
 k=j+4
 def fac(s):
  q=s*s+2*NU*t;x=1/q**(k//2)
  if k%2:x*=rootup(1/q)
  return s**3*x
 if grouped:
  k0=j+1
  if k0%2: raw=2**((k0+1)//2)*factorial((k0+1)//2)*rootup(Q(212,333))
  else:
   raw=1
   for n in range(3,k0+2,2):raw*=n
  return up(A*(rootup(Q(4,3))*raw*fac(Q(1))+moment(k0)*fac(Q(3,2))))
 return up(A*moment(j+1)*sum(fac(s) for s in WIDTHS))
def iprod(a,b):return (2*a[0]*b[0]+a[0]*b[1]+a[1]*b[0]+2*a[1]*b[1])/6
def B(a,b,j,integ):
 return sum(comb(j+1,i)*(iprod(a[i],b[j+1-i]) if integ else max(a[i])*max(b[j+1-i])) for i in range(j+2))
def pair(a,b):return tuple(x+y for x,y in zip(a,b))
def compare(x,m2,f):
 best=None
 for delta in (Q(1,4),Q(1,10),Q(1,100),Q(1,1000),Q(1,10000)):
  c=(1-delta)*NU/K
  if x>=c:continue
  for frac in (Q(1,16),Q(1,8),Q(1,4),Q(1,2),Q(3,4),Q(7,8),Q(15,16),Q(31,32)):
   b=x+frac*(c-x);a=up(K*m2/(c-b))
   if a>Q(1,2):continue
   term=s=Q(1)
   for j in range(1,15):term*=a/j;s+=term
   ee=up(s+term*a/15/(1-a/16));xx=up(ee*(x+f))
   if xx<b and (best is None or xx<best[0]):best=(xx,delta,b,a,ee)
 if best is None:return None
 xx,delta,b,a,ee=best
 exact_a=K*m2/((1-delta)*NU/K-b)
 assert 0<=exact_a<=a<=Q(1,2)
 assert x<b<(1-delta)*NU/K
 exp20=sum((exact_a**n/factorial(n) for n in range(21)),Q(0))+exact_a**21/factorial(21)/(1-exact_a/22)
 assert exp20*(x+f)<=xx<b
 return best

def run(order,h,T,mode,grouped=False):
 D=[None]+[[] for _ in range(order)];L=[None]+[[] for _ in range(order)]
 x=t=Q(0);steps=0; improvements=0; checkpoints={}; rows=[]
 max_steps=int(T/h)
 assert max_steps*h==T
 kernels={i:(rootup(Q(50000,271828)/(NU*h*i)),up(Q(100000,271828)/(NU*h*i))) for i in range(1,max_steps)}
 def past(hist,j):
  nonlocal improvements
  val=Q(0)
  for idx,src in enumerate(hist):
   lag=steps-idx-1;v=src[j+1];old=v
   if lag>0 and mode:
    k1,k2=kernels[lag];v=min(v,k1*src[j])
    if j>=1 and mode==2:v=min(v,k2*src[j-1])
   improvements+=v<old
   val+=v
  return up(val)
 while steps<max_steps:
  tn=t+h;base=[(H(t,j,grouped),H(tn,j,grouped)) for j in range(order+2)];p=[base];dif=[None]
  for n in range(1,order+1):
   last=p[n-1];drow=[];lrow=[];dp=[];lp=[]
   for j in range(-1,order+2-n):
    def dr(integ):
     if n==1:return B(base,base,j,integ)
     a,b=p[n-2],dif[n-1]
     return B(a,b,j,integ)+B(b,a,j,integ)+B(b,b,j,integ)
    drow.append(up(h*K*dr(True)));lrow.append(up(h*K*B(last,last,j,True)))
    if j>=0:
     old=past(D[n],j);oldl=past(L[n],j)
     dp.append((old,up(old+h*K*dr(False))))
     lp.append((oldl,up(old+h*K*B(last,last,j,False))))
   D[n].append(drow);L[n].append(lrow);dif.append(dp)
   p.append([min(pair(last[j],dp[j]),pair(base[j],lp[j]),key=sum) for j in range(len(dp))])
  m2=up(h*iprod(p[-1][0],p[-1][0]))
  f=up(K*h*(2*iprod(p[-2][0],dif[-1][0])+iprod(dif[-1][0],dif[-1][0]))) if order else up(K*m2)
  y=compare(x,m2,f)
  if y is None:break
  xx,delta,b,aa,ee=y
  rows.append(dict(t=str(t),tn=str(tn),x=str(x),upper=str(xx),delta=str(delta),barrier=str(b),m2=str(m2),f=str(f),a=str(aa),exp=str(ee)))
  x=xx;t=tn;steps+=1
  if t in (Q(1,5),Q(2,5),Q(1,2),Q(3,5),Q(4,5)):checkpoints[str(t)]=str(x)
 return dict(order=order,h=str(h),mode=mode,grouped=grouped,covered=str(t),error=str(x),error_float=float(x),steps=steps,improvements=improvements,checkpoints=checkpoints,rows=rows)
if __name__=='__main__':
 r=run(3,Q(1,800),Q(4,5),1,True)
 assert r['covered']=='4/5' and r['steps']==640
 with open('certificate.json','w') as f:json.dump(r,f,indent=2)
 print(json.dumps({k:v for k,v in r.items() if k!='rows'}),flush=True)
