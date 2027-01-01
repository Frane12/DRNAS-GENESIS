"""Exact rational sign of global polynomial F_t for a smooth full 3D periodic
solenoidal Fourier field. Modular DFT and CRT; not an evolution or a singularity
claim. Shows F is not universally monotone. All seven initial wave pairs.
"""
import numpy as np,sympy as sp,math,json
from fractions import Fraction as Q
from pathlib import Path
# k, real potential and imaginary potential: coefficient k cross a + i k cross b.
raw=[((1,0,0),(0,1,2),(1,-1,1)),((0,1,0),(2,0,-1),(1,1,1)),((0,0,1),(1,2,0),(-1,1,0)),((1,1,0),(0,1,-1),(1,0,2)),((1,0,1),(1,-1,0),(0,2,1)),((0,1,1),(-1,1,1),(2,0,1)),((1,-1,1),(0,1,2),(1,1,0))]
coeff=[];M=0
for k,a,b in raw:
 ar=np.cross(k,a).astype(int);bi=np.cross(k,b).astype(int);assert np.dot(k,ar)==np.dot(k,bi)==0;coeff.append((k,ar.tolist(),bi.tolist()));M+=2*(sum(abs(ar))+sum(abs(bi)))
M=int(M);N=16;L=math.lcm(*[i*i+j*j+k*k for i in range(-2,3)for j in range(-2,3)for k in range(-2,3)if i or j or k]);D=18*L;bound=200000*M**7*D
k1=np.rint(np.fft.fftfreq(N)*N).astype(np.int64);K=np.array(np.meshgrid(k1,k1,k1,indexing='ij'));k2=np.sum(K*K,axis=0);assert N>7

def remainders(p):
 primitive=int(sp.primitive_root(p));w=pow(primitive,(p-1)//N,p);im=pow(primitive,(p-1)//4,p);assert pow(w,N,p)==1 and pow(w,N//2,p)!=1 and im*im%p==p-1
 T=np.array([[pow(w,i*j,p)for j in range(N)]for i in range(N)],dtype='int64');Ti=np.array([[pow(w,-i*j,p)for j in range(N)]for i in range(N)],dtype='int64');invN=pow(N,-1,p)
 def transform(a,W,scale):
  a=a.copy()
  for ax in (-3,-2,-1):
   x=np.moveaxis(a,ax,-1);x=(x@W.T)%p;a=np.moveaxis(x, -1,ax)
   if scale:a=a*invN%p
  return a
 I=lambda a:transform(a,T,False);F=lambda a:transform(a,Ti,True)
 u=np.zeros((3,N,N,N),dtype='int64')
 for k,a,b in coeff:
  a=np.array(a,dtype='int64');b=np.array(b,dtype='int64');kp=tuple(v%N for v in k);kn=tuple(-v%N for v in k);u[(slice(None),)+kp]=(a+im*b)%p;u[(slice(None),)+kn]=(a-im*b)%p
 assert not (np.sum(K*u,axis=0)%p).any()
 grad=lambda x:np.array([[I((im*K[j]*x[i])%p)for j in range(3)]for i in range(3)])
 dot=lambda a,b:np.sum(a*b,axis=0)%p;mv=lambda a,b:np.einsum('ijxyz,jxyz->ixyz',a,b)%p
 curl=lambda a:np.array([a[2,1]-a[1,2],a[0,2]-a[2,0],a[1,0]-a[0,1]])%p
 sym=lambda a:(a+a.swapaxes(0,1))*pow(2,-1,p)%p
 v=I(u);A=grad(u);S=sym(A);om=curl(A);m=dot(om,om);Sw=mv(S,om);P=dot(om,Sw);q=np.einsum('ijxyz,jixyz->xyz',A,A)%p
 adv=F(mv(A,v));iv=np.zeros_like(k2);iv[k2!=0]=[pow(int(k),-1,p)for k in k2[k2!=0]];ut=(-adv+K*((np.sum(K*adv,axis=0)%p)*iv%p))%p
 def dF(ut):
  At=grad(ut);Wt=curl(At);St=sym(At);Pt=(2*dot(Wt,Sw)+dot(om,mv(St,om)))%p;qt=(2*np.einsum('ijxyz,jixyz->xyz',A,At))%p;mt=2*dot(om,Wt)%p;ft=(2*P*Pt+(2*pow(9,-1,p)%p)*((mt*q%p)*q%p+2*((m*q%p)*qt%p))%p)%p
  return int(ft.sum()%p)*pow(N**3,-1,p)%p
 return dF(ut)*D%p,dF((-k2*u)%p)*D%p
# For M=sum absolute Fourier coefficients, bound |D*F'_Euler| <= 2e5 M^7 D
# via l1 sup-product, |k|_infty<=1, Fourier Leray column sum <=4, etc.
# Unit viscosity derivative has lower degree and obeys the same crude envelope.
primes=[];rr=[];mod=1;p=1000033
while mod<=2*bound:
 if sp.isprime(p)and (p-1)%N==0:
  r=remainders(p);primes.append(p);rr.append(r);mod*=p;print(p,r,flush=True)
 p+=1
from sympy.ntheory.modular import crt
values=[]
for j in range(2):
 v=int(crt(primes,[x[j]for x in rr])[0]);v=v-mod if v>mod//2 else v;assert abs(v)<=bound;values.append(Q(v,D))
NE,V=values;assert NE!=0;sign=1 if NE>0 else -1;nu=Q(1,50);scale=1 if abs(NE)+nu*V>0 else max(1,int(abs(nu*V/NE))+2);deriv=scale**7*abs(NE)+nu*scale**6*V;assert deriv>0
out={'N_exact_quadrature':N,'coefficients_gaussian_integer':coeff,'l1_bound_M':M,'L':L,'denominator_D':D,'integer_bound':str(bound),'primes':primes,'residues_D_times_derivative':rr,'CRT_modulus':str(mod),'Euler_F_derivative_exact':str(NE),'unit_viscosity_F_derivative_exact':str(V),'choose_sign':sign,'nu':str(nu),'amplitude_scale':scale,'full_NS_F_derivative_exact':str(deriv),'full_NS_F_derivative':float(deriv),'status':'exact periodic initial-state counterexample to unconditional monotone global F; smooth solenoidal trigonometric data; no claim of singularity or long-time growth'}
Path('/tmp/drphys/exact_full_field_countertest.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items()if k!='coefficients_gaussian_integer'},indent=2))
