"""Independent exact rational Fourier check at reference t=0 (no FFT)."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
D=Path(__file__).parent
zero=(0,0,0)
def add(*ps):
 r={}
 for p in ps:
  for k,v in p.items():r[k]=r.get(k,0)+v
 return {k:v for k,v in r.items() if v}
def scale(p,a):return {k:a*v for k,v in p.items() if a*v}
def mul(a,b):
 r={}
 for k,v in a.items():
  for l,w in b.items():
   t=tuple(i+j for i,j in zip(k,l));r[t]=r.get(t,0)+v*w
 return {k:v for k,v in r.items() if v}
def cos(k):return {k:F(1,2),tuple(-x for x in k):F(1,2)}
def avg(p):return p.get(zero,F(0))
x,y,z=(1,0,0),(0,1,0),(0,0,1);xy=(1,1,0)
# curl u: (-4cos y-4cos(x+y), -1.2cos z+4cos(x+y), -4cos x)
w=[scale(add(cos(y),cos(xy)),-4),add(scale(cos(z),F(-6,5)),scale(cos(xy),4)),scale(cos(x),-4)]
src=scale(mul(cos(z),cos(xy)),F(48,5))
weights=[scale(mul(add({zero:1},scale(cos(x),a)),add({zero:1},scale(cos(y),b))),F(1,4)) for a,b in [(1,1),(1,-1),(-1,1),(-1,-1)]]
C=[[F(0) for i in range(4)] for j in range(4)]
for i in range(4):
 s=mul(weights[i],src)
 for a,b in product(range(3),repeat=2):
  H={k:-F(k[a]*k[b],sum(v*v for v in k))*v for k,v in s.items() if k!=zero}
  for j in range(4):C[j][i]-=avg(mul(weights[j],mul(w[a],mul(w[b],H))))
print('exact C',[[str(x) for x in row] for row in C]); print('C_A<-C',C[0][2], 'C_C<-A',C[2][0]);assert C[0][2]==F(93,250) and C[2][0]==F(-57,250)
num=json.load(open(D/'padded_audit.json'))[0]['audits'][1]['C'];err=max(abs(float(C[j][i])-num[j][i]) for j,i in product(range(4),repeat=2));print('FFT vs rational max error',err);assert err<1e-12
(D/'exact_initial.json').write_text(json.dumps({'C_exact':[[str(x) for x in row] for row in C],'max_error_fft':err},indent=2))
