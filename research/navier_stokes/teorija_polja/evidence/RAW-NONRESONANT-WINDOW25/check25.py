"""Nonresonant first Picard and signed action certificates. T^3, mean-zero, normalized average. All decisions rational."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt, factorial
from pathlib import Path
import json
D=10**22; rho=F(1,16); c=1-rho; d=F(31,32); threshold=F(116,1000)
ZERO=(F(0),)*3

def up(x):
 x=F(x); return F(-(-x.numerator*D//x.denominator),D)
def rt(x):
 x=F(x); assert x>=0; n=isqrt(x.numerator*D*D//x.denominator); return F(n+(F(n,D)**2<x),D)
def expup(x):
 assert x>=0
 if x>=1:
  m=x.numerator//x.denominator+1; return up(expup(x/m)**m)
 p=s=F(1)
 for i in range(1,18):p*=x/i;s+=p
 return up(s+p*x/18/(1-x/19))
@lru_cache(None)
def decay(x):return up((1+x/64)**(-64))
@lru_cache(None)
def moment(j,rate,T):
 h=T/24
 S=sum(decay(rate*i*h)*(((i+1)*h)**(j+1)-(i*h)**(j+1))/(j+1) for i in range(24))
 return up(min(S,T**(j+1)/(j+1),F(factorial(j))/rate**(j+1)))
@lru_cache(None)
def peak(j,rate,T):
 if not j:return F(1)
 t=min(T,F(j)/rate);return up(t**j*decay(rate*t))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(s,a):return tuple(s*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def q2(q):return dot(q,q)
def clean(a):return {k:v for k,v in a.items() if any(v)}
def verify(a):
 for (sig,q),v in a.items():
  assert q2(q)>0 and dot(q,v)==0 and a[sig,mul(-1,q)]==mul(-1,v)
# Signature = (tuple of heat exponents, tuple of unordered Duhamel rate pairs).
def comb(a,b):return (tuple(sorted(a[0]+b[0])),tuple(sorted(a[1]+b[1])))
def conv(a,b):
 raw={}
 for (s,p),v in a.items():
  for (t,q),w in b.items():
   z=add(p,q);key=(comb(s,t),z);raw[key]=add(raw.get(key,ZERO),mul(dot(v,q),w))
 out={}
 for (s,q),v in clean(raw).items():
  assert q2(q)>0
  out[s,q]=add(v,mul(-dot(q,v)/q2(q),q))
 out=clean(out);verify(out);return out

def initial(geo,A,h,k):
 if geo==1: data=[((0,1,0),(1,0,0),A),((k,k,0),(1,-1,0),h),((0,k,k+1),(0,1,-F(k,k+1)),h)]
 elif geo==2:data=[((0,1,1),(1,1,-1),A),((k,0,k),(0,1,0),h),((k+1,k,0),(F(k,k+1),-1,1),h)]
 elif geo==3: # overlapping supports: nonorthogonal triad p+q=r, all high except p
  data=[((0,1,0),(1,0,1),A),((k,0,k),(0,1,0),h),((k,1,k),(1,0,-1),h)]
 else: raise ValueError(geo)
 a={}
 for q,v,x in data:
  sig=((q2(q),),());a[sig,q]=mul(-x/2,v);a[sig,mul(-1,q)]=mul(x/2,v)
 verify(a);return a

def picard(a,n):
 b={}
 for (sig,q),v in n.items():
  assert len(sig[0])==2 and not sig[1]
  s=q2(q);r=sum(sig[0]);key=(((),(tuple(sorted((r,s))),)),q);b[key]=add(b.get(key,ZERO),v)
 b=clean(b);verify(b);return b

def envelope(sig):return len(sig[1]),sum(sig[0])+sum(min(x) for x in sig[1])
def integrals(f,p,nu,T,modal=False):
 groups={}
 for (sig,q),v in f.items():
  key=(sig,q) if modal else sig
  groups[key]=groups.get(key,F(0))+q2(q)**p*dot(v,v)
 return up(sum(rt(s)*moment(j,nu*r,T) for key,s in groups.items() for j,r in [envelope(key[0] if modal else key)]))
def mode_amplitudes(f,nu,T):
 out={}
 for (sig,q),v in f.items():
  j,r=envelope(sig);out[q]=out.get(q,F(0))+rt(dot(v,v))*peak(j,nu*r,T)
 return out

def clip(x):return max(F(0),min(F(1),x))
def weight(q,K,soft):
 x=F(q2(q),K*K);U=clip((4*x-1)/3) if soft else F(x>=F(1,4));return U,clip((x-1)/3)-rho*U

def calculate(geo,A,h,K,nu):
 k=K; T=1/(nu*K*K);a=initial(geo,A,h,k);n=conv(a,a);b=picard(a,n);v={**a,**b};assert len(v)==len(a)+len(b)
 f={key:mul(-1,x) for key,x in conv(v,v).items() if key[0][1]};verify(f)
 assert any(r!=s for sig,_ in b for r,s in sig[1]);assert n and f
 al=mode_amplitudes(a,nu,T);bl=mode_amplitudes(b,nu,T)
 overlap=len(set(al)&set(bl));assert (overlap>0)==(geo==3)
 out=[]
 for label,ref,res in [('heat',a,n),('picard',v,f)]:
  I0=integrals(res,0,nu,T);I1=integrals(res,1,nu,T);G=integrals(ref,1,nu,T,True);H=integrals(ref,2,nu,T,True)
  E0=up(I0*expup(G));E1=up((I1+H*E0)*expup(2*G));boot=8*E1<nu
  for soft in (False,True):
   B0=sum(weight(q,K,soft)[0]*dot(x,x)/2 for (_,q),x in a.items());assert B0>0
   z0=sum(weight(q,K,soft)[1]*dot(x,x)/2 for (_,q),x in a.items())
   if label=='heat': amps=al;Av=F(0)
   else:
    amps={q:al.get(q,0)+bl.get(q,0) for q in set(al)|set(bl)}
    # Delta Z=Re<a,Vb>+<b,Vb>/2; both ends can contribute cross term.
    cross=sum(abs(weight(q,K,soft)[1])*al[q]*bl[q] for q in set(al)&set(bl))
    Av=up(2*cross+sum(abs(weight(q,K,soft)[1])*x*x/2 for q,x in bl.items()))
   BU=rt(sum(weight(q,K,soft)[0]*x*x for q,x in amps.items()));VU=rt(sum(abs(weight(q,K,soft)[1])*x*x for q,x in amps.items()))
   CU=1 if soft else 4; EU=min(E0,rt(CU)*E1/K);Habs=min(rt(c)*EU,rt(max(c/4,rho*CU))*E1/K)
   delta=min(c*(BU*EU+EU*EU/2),VU*Habs+Habs*Habs/2);S=up((Av+2*delta)/B0)
   assert F(3,16)*(1-1/sum(d**i/F(factorial(i)) for i in range(6)))>threshold
   out.append(dict(geo=geo,A=str(A),h=str(h),K=K,nu=str(nu),T=str(T),method=label,soft=soft,overlap=overlap,nonresonant=sum(r!=s for sig,_ in b for r,s in sig[1]),B0=str(B0),Z0=str(z0),res_modes=len({q for _,q in res}),res_terms=len(res),E0=str(E0),E1=str(E1),I0=str(I0),I1=str(I1),G=str(G),H=str(H),Av=str(up(Av/B0)),S=str(S),boot=boot,passed=boot and S<threshold))
 return out

def main():
 # fixed panel, no postselection in counts; three geometry families, two K, two nu.
 params=list(product((1,2,3),(F(1,100),F(1,10)),(F(1,1000),F(1,20)),(4,8),(F(1,50),F(2,25))))
 rows=[r for p in params for r in calculate(*p)]
 stats=[]
 for g,m,soft in product((1,2,3),('heat','picard'),(False,True)):
  rr=[x for x in rows if (x['geo'],x['method'],x['soft'])==(g,m,soft)];stats.append(dict(geo=g,method=m,soft=soft,n=len(rr),boot=sum(x['boot'] for x in rr),passed=sum(x['passed'] for x in rr)))
 out=dict(parameters=len(params),stats=stats,rows=rows);Path(__file__).with_name('results25.json').write_text(json.dumps(out,indent=2)+'\n');print(stats)
if __name__=='__main__':main()
