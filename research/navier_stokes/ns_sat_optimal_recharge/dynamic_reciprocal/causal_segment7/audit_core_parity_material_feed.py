"""Exact rational Fourier/Poisson/G_t/K_t replay of two parity witnesses.
No approximation of material derivatives: endpoints stationary by actual symmetry."""
from fractions import Fraction as Q
import json
from pathlib import Path
src=json.loads(Path(__file__).with_name("core_parity_material_feed_exact.json").read_text())
nu=Q(src["nu"]); ks=[tuple(k) for k in src["k"]]
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def add(a,b): return [x+y for x,y in zip(a,b)]
def sub(a,b): return [x-y for x,y in zip(a,b)]
def scv(a,c): return [v*c for v in a]
def outer(a,b): return [[x*y for y in b]for x in a]
def zero(): return [[Q(0)]*3 for _ in range(3)]
def ma(a,b): return [add(r,s)for r,s in zip(a,b)]
def ms(a,b): return [sub(r,s)for r,s in zip(a,b)]
def sc(a,c): return [scv(r,c)for r in a]
def mm(a,b): return [[dot(r,[b[k][j]for k in range(3)])for j in range(3)]for r in a]
def co(a,b): return sum(dot(r,s)for r,s in zip(a,b))
def parity(k,p): return -1 if dot(k,p)%2 else 1
def insert(M,k,a):
 if not any(k): return
 if next(v for v in k if v)<0: k=tuple(-v for v in k);a=scv(a,-1)
 M[k]=add(M.get(k,[Q(0)]*3),a)
def proj(k,a): return sub(a,scv(k,Q(dot(k,a),dot(k,k))))
def dt(modes):
 M={}
 for k,a in modes.items():
  insert(M,k,scv(a,-nu*dot(k,k)))
  for l,b in modes.items():
   coeff=-dot(a,l)/2
   for n in [tuple(add(k,l)),tuple(sub(k,l))]:
    if any(n): insert(M,n,proj(n,scv(b,coeff)))
 return {k:a for k,a in M.items() if any(a)}
def grad(m,p,lap=False):
 G=zero()
 for k,a in m.items():
  coeff=parity(k,p)*(-dot(k,k) if lap else 1)
  G=ma(G,sc(outer(a,k),coeff))
 return G
def kcross(m1,m2,p,factor=1):
 K=zero()
 for k,a in m1.items():
  for l,b in m2.items():
   q=dot(a,l)*dot(b,k)*factor/2
   for n in [tuple(add(k,l)),tuple(sub(k,l))]:
    if any(n): K=ma(K,sc(outer(n,n),-q*parity(n,p)/dot(n,n)))
 return K
def qparse(x):
 if isinstance(x,str): return Q(x)
 if isinstance(x,list): return [qparse(v)for v in x]
 if isinstance(x,dict): return {k:qparse(v)for k,v in x.items()}
 return x
for i,entry in enumerate(src["initial"]):
 m={k:[Q(v)for v in a]for k,a in zip(ks,entry["as"])}
 G=[grad(m,p)for p in [(0,0,0),(1,0,0)]]
 K=[kcross(m,m,p)for p in [(0,0,0),(1,0,0)]]
 L=[grad(m,p,True)for p in [(0,0,0),(1,0,0)]]
 T=ms(*G);S=sc(ms(mm(G[0],G[0]),mm(G[1],G[1])),-1);PK=sc(ms(*K),-1);F=ma(S,PK)
 gs=[outer(a,k)for k,a in m.items()]
 P=-sum(co(gs[a],mm(gs[b],gs[c]))for a in range(3)for b in range(3)for c in range(3)if len({a,b,c})==3)/4
 E=sum(dot(a,a)for a in m.values())/4; Z=sum(dot(a,a)*dot(k,k)for k,a in m.items())/2;A=sum(dot(a,a)*dot(k,k)**2 for k,a in m.items())/2
 visc=nu*co(T,ms(*L)); got={"U":{"G":G[0],"K":K[0],"L":L[0]},"V":{"G":G[1],"K":K[1],"L":L[1]},"T":T,"S":S,"PK":PK,"F":F,"E":E,"Z":Z,"A":A,"P":P,"H":P-nu*A,"self":co(T,S),"pressure":co(T,PK),"nonlinear":co(T,F),"visc":visc,"Gamma":co(T,T)/2,"GammaPrime":co(T,F)+visc,"FnormSq":co(F,F)}
 assert got==qparse({k:v for k,v in entry.items()if k!="as"})
 m1=dt(m)
 G1=[grad(m1,p)for p in [(0,0,0),(1,0,0)]]
 K1=[kcross(m,m1,p,2)for p in [(0,0,0),(1,0,0)]]
 T1=ms(*G1)
 # Consistency independent of Fourier pressure derivative: actual material gradient equation at stationary centers.
 assert T1==ma(F,sc(ms(*L),nu))
 GG1=[ma(mm(G1[j],G[j]),mm(G[j],G1[j]))for j in [0,1]]
 F1=sc(ma(ms(*GG1),ms(*K1)),-1)
 rate=src["rates"][i]
 expected_modes={tuple(o["k"]):[Q(x)for x in o["a"]]for o in rate["modes"]}
 assert m1==expected_modes
 got1={"T1":T1,"F1":F1,"TdotF":co(T,F),"componentT":co(T1,F),"componentF":co(T,F1),"rate":co(T1,F)+co(T,F1)}
 assert got1==qparse({k:v for k,v in rate.items()if k!="modes"})
 print(i+1,"P=",P,"H=",P-nu*A,"T:F=",co(T,F),"D(T:F)=",got1["rate"])
