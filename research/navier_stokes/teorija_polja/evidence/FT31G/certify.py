"""Rational full continuous Fourier residual for exact shear family (not general 3D)."""
from fractions import Fraction as F
from math import factorial,isqrt,lcm
from pathlib import Path
import json,sys
root=Path(__file__).parent
p=json.loads((root/'candidate.json').read_text()); modes=[(c['k'],F(str(c['a'])),F(str(c['b']))) for c in p['components']]
S=10**20; M=int(sys.argv[1]) if len(sys.argv)>1 else 48; L=2*M+1; order=5; h=F(1,100); steps=800;nu=F(3,1000); A=F(3,2)
T=lcm(*(100000**j*factorial(j) for j in range(order+1)));ts=[int(T*(-nu*h)**j/factorial(j)) for j in range(order+1)]; assert all(F(t,T)==(-nu*h)**j/factorial(j) for j,t in enumerate(ts))
B=lcm(100000,400*T); visc=int(B*h*nu); mix=[int(B*h*A/2*F(t,T)) for t in ts];assert all(F(m,B)==h*A/2*F(t,T) for m,t in zip(mix,ts)); DEN=S*S*B
# Exp on 0<=x<=.024 by alternating series. Fixed-point upper endpoint, exact error.
def exp_bounds(x):
 assert 0<=x<=F(3,100)
 t=F(1);v=t
 for j in range(1,21):t*=-x/j;v+=t
 return v-t*x/21,v

def floor(x):return x.numerator*S//x.denominator

def init(k,a,b):
 c=[];err=F(0)
 for l in range(-M,M+1):
  n=abs(l);sgn=(-1)**n if l<0 else 1;t=(a/2)**n/factorial(n);v=t
  for j in range(1,45):t*=-(a*a/4)/(j*(j+n));v+=t
  z=v-t*(a*a/4)/(45*(45+n));lo,hi=sorted((b*sgn*v,b*sgn*z));q=floor(lo);c.append(q);err+=(k+n)*max(abs(F(q,S)-lo),abs(F(q,S)-hi))
 n=M+1; first=2*abs(b)*(k+n)*(abs(a)/2)**n/factorial(n)
 assert abs(a)/2*(k+n+1)/(k+n)/(n+1)<F(1,2)
 err+=2*first
 return c,err

def advance(c0,k,Fj):
 C=[c0]
 for n in range(order):
  z=[]
  for i in range(L):
   v=visc*(k*k+(i-M)**2)*C[n][i]*S
   z0=0
   for j in range(n+1):
    row=C[n-j];z0+=mix[j]*((row[i-1] if i>0 else 0)-(row[i+1] if i+1<L else 0))
   z.append(-(v+k*Fj*z0)//((n+1)*S*B))
  C.append(z)
 # full polynomial residual incl l=±(M+1); signed exp approximation error handled separately.
 num=0;sn=0
 for l in range(-M-1,M+2):
  i=l+M;w=k+abs(l);v=visc*(k*k+l*l)*S
  def at(j,a):return C[j][a] if 0<=j<=order and 0<=a<L else 0
  shifts=[at(j,i-1)-at(j,i+1) for j in range(order+1)];sn+=w*sum(map(abs,shifts))
  for n in range(2*order+1):
   z=(n+1)*at(n+1,i)*S*B+v*at(n,i)+k*Fj*sum(mix[j]*shifts[n-j] for j in range(max(0,n-order),min(n,order)+1));num+=w*abs(z)
 assert F(2,S)*sum(abs(F(t,T)) for t in ts)+(nu*h)**(order+1)/factorial(order+1)<F(3,S)
 return [sum(c[i] for c in C) for i in range(L)],F(num,DEN)+h*k*A/2*F(3,S)*F(sn,S)

def norm2(c,k):return F(sum((k*k+(i-M)**2)*v*v for i,v in enumerate(c)),S*S)
def sqrt_bounds(x):
 Q=10**14;n=isqrt(x.numerator*Q*Q//x.denominator);return F(n,Q),F(n+1,Q)
# E'_k <= (|A|/2) E_k + ||R||_k (diffusion discarded).
# For j<=800, exp(6) < (11/4)^6 < 433; e<11/4 follows Taylor series.
AMP=F(11,4)**6; assert AMP<433
coeff={};err={}
for k,a,b in modes:coeff[k],err[k]=init(k,a,b)
sel={0,50,162,254,360,520,693,800};records=[]
def store(j):
 el,eh=exp_bounds(nu*h*j);lo=A*A/2*el*el;hi=A*A/2*eh*eh;info={}
 for k,a,b in modes:
  x,y=sqrt_bounds(norm2(coeff[k],k));e=AMP*err[k];lo+=max(F(0),x-e)**2/2;hi+=(y+e)**2/2;info[str(k)]={'error_upper':str(e),'error_float':float(e)}
 records.append(dict(step=j,t=str(h*j),G_lower=str(lo),G_upper=str(hi),G_lower_float=float(lo),G_upper_float=float(hi),modes=info));print('t',float(h*j),'G',float(lo),float(hi),flush=True,file=sys.stderr)
store(0)
for j in range(steps):
 el,eh=exp_bounds(nu*h*j);Fj=floor(eh);assert max(abs(F(Fj,S)-el),abs(F(Fj,S)-eh))<=F(2,S)
 for k,a,b in modes:coeff[k],r=advance(coeff[k],k,Fj);err[k]+=r
 if j+1 in sel:store(j+1)
lo=[F(r['G_lower']) for r in records];hi=[F(r['G_upper']) for r in records];checks={};growth=[]
for i in range(7):
 if i%2==0: checks[f'decline_{i//2}']=lo[i]>hi[i+1]
 else:
  checks[f'rise_{(i+1)//2}_gt_1pct']=lo[i+1]>F(101,100)*hi[i];growth.append([float(lo[i+1]/hi[i]),float(hi[i+1]/lo[i])])
result=dict(method='exact rational full Fourier residual for continuous periodic shear',M=M,h=str(h),order=order,amplification=str(AMP),checks=checks,growth_intervals=growth,records=records)
json.dump(result,sys.stdout,indent=2);assert all(checks.values()),checks
