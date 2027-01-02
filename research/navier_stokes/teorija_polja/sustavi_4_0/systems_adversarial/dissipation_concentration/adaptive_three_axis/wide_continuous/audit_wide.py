"""Independent exact Python integer spot audit, including coefficients beyond int64."""
import numpy as np,json
from pathlib import Path
p=Path('wide36.bin')
K,T,B,N=map(int,np.fromfile(p,'<i4',4));d=2*K+1
u=np.memmap(p,dtype='<i8',mode='r',offset=16,shape=(T,d,d,d,3,2));n=np.memmap(p,dtype='<u8',mode='r',offset=16+u.nbytes,shape=(2*T-1,4*K+1,4*K+1,4*K+1,3,2,2))
def decode(x):
 lo,hi=map(int,x);return lo+((hi if hi<2**63 else hi-2**64)<<64)
def cmul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def cross(a,b):return [sub(cmul(a[(i+1)%3],b[(i+2)%3]),cmul(a[(i+2)%3],b[(i+1)%3])) for i in range(3)]
U=[];W=[]
for t in range(T):
 a={};b={}
 for i,j,k in np.argwhere(np.any(u[t]!=0,axis=(3,4))):
  key=tuple(int(x)-K for x in (i,j,k));v=[tuple(map(int,z)) for z in u[t,i,j,k]];a[key]=v
  b[key]=[(-im,re) for re,im in cross([(x,0) for x in key],v)]
 U.append(a);W.append(b)
# pick a truly large coefficient (high word neither zero nor minus one)
hi=n[...,1];loc=np.argwhere((hi!=0)&(hi!=2**64-1))
assert len(loc)>0
_,i,j,k,_,_=loc[len(loc)//2];key=tuple(int(x)-2*K for x in (i,j,k))
modes=[key,(1,2,3),(0,0,0)];checked=0;large=0
for key in modes:
 for l in range(2*T-1):
  a=[[0,0] for _ in range(3)]
  for t in range(max(0,l-T+1),min(l,T-1)+1):
   for pt,v in U[t].items():
    qt=tuple(x-y for x,y in zip(key,pt));b=W[l-t].get(qt)
    if b is None:continue
    for j,z in enumerate(cross(v,b)):
     a[j][0]+=z[0];a[j][1]+=z[1]
  got=[[decode(z) for z in x] for x in n[(l,)+tuple(x+2*K for x in key)]]
  assert a==got,(key,l)
  large+=sum(abs(z)>2**63-1 for x in got for z in x);checked+=6
assert large>0
result=dict(status='PASS',checked_real_integer_coefficients=checked,above_int64=large,modes=modes)
json.dump(result,open('independent_wide_audit.json','w'),indent=2);print(result)
