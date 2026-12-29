"""Independent exact rational Fourier audit of a nearby quantized continuum T³ seed.
No FFT, no Galerkin cutoff for N(u). For u_tt only the support needed by <Lu,u_tt>.
"""
from fractions import Fraction as Q
from math import lcm
from pathlib import Path
import json
base=Path(__file__).parent
SCALE=10**12
def q(k):return sum(i*i for i in k)
def zero():return [0]*6
def project(a,D):
 a={k:v for k,v in a.items() if q(k)>0 and any(v)}
 L=lcm(*(q(k) for k in a)) if a else 1
 b={}
 for k,v in a.items():
  rr=sum(k[i]*v[2*i] for i in range(3));ii=sum(k[i]*v[2*i+1] for i in range(3));qq=q(k)
  w=[(qq*v[2*i+j]-k[i]*(rr if j==0 else ii))*(L//qq) for i in range(3) for j in range(2)]
  if any(w):b[k]=w
 return b,D*L
def combine(a,A,b,B):
 D=lcm(A,B);a1=A and D//A;b1=B and D//B
 return {k:[a.get(k,[0]*6)[i]*a1+b.get(k,[0]*6)[i]*b1 for i in range(6)] for k in a.keys()|b.keys()},D
def heat(a,D):
 return {k:[-q(k)*i for i in v] for k,v in a.items()},D*50
def bilinear(a,A,b,B,wanted=None):
 c={}
 for p,u in a.items():
  for r,v in b.items():
   k=(p[0]+r[0],p[1]+r[1],p[2]+r[2])
   if k==(0,0,0) or (wanted is not None and k not in wanted):continue
   re=sum(r[i]*u[2*i] for i in range(3));im=sum(r[i]*u[2*i+1] for i in range(3))
   if re==0 and im==0:continue
   w=c.setdefault(k,[0]*6)
   for i in range(3):
    x,y=v[2*i:2*i+2];w[2*i]+=im*x+re*y;w[2*i+1]+=im*y-re*x
 return project(c,A*B)
def inner(a,A,b,B,L=False):
 return Q(sum((q(k) if L else 1)*sum(i*j for i,j in zip(a[k],b[k])) for k in a.keys()&b.keys()),A*B)
a={}
for line in (base/'target.txt').read_text().splitlines():
 i,j,k,*z=line.split();p=tuple(map(int,(i,j,k)));v=[round(Q(x)*SCALE) for x in z]
 a[p]=v
 if p[0]!=0:a[tuple(-x for x in p)]=[z0 if i%2==0 else -z0 for i,z0 in enumerate(v)]
u,U=project(a,SCALE)
assert all(sum(k[j]*v[2*j+i] for j in range(3))==0 for k,v in u.items() for i in range(2))
assert all(u[tuple(-i for i in k)]==[z if j%2==0 else -z for j,z in enumerate(v)] for k,v in u.items())
N,D=bilinear(u,U,u,U)
f,F=combine(N,D,*heat(u,U))
g,G=combine(*bilinear(u,U,f,F,set(u)),*bilinear(f,F,u,U,set(u)))
g,G=combine(g,G,*heat(f,F))
E=inner(u,U,u,U);Z=inner(u,U,u,U,True)
Zp=2*inner(u,U,f,F,True)
Zpp=2*(inner(f,F,f,F,True)+inner(u,U,g,G,True))
c=Zp/Z**3; cp=(Zpp*Z-3*Zp**2)/Z**4
assert Zp>0 and cp>0
vals=dict(U=E,Z=Z,Zprime=Zp,Zsecond=Zpp,c=c,cprime=cp,scalar_T=1/(2*c*Z**2))
res={k:{'decimal':float(v),'numerator':str(v.numerator),'denominator':str(v.denominator)} for k,v in vals.items()}
res['mode_count']=len(u);res['N_mode_count']=len(N);res['quantization_scale']=SCALE
(base/'exact_initial.json').write_text(json.dumps(res,separators=(',',':'))+'\n')
print({k:float(v) for k,v in vals.items()},'modes',len(u),len(N))
