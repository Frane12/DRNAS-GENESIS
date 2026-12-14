"""Exact finite-dimensional algebra regression; not PDE or regularity certification."""
from random import Random
import json

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def add(a,b): return [x+y for x,y in zip(a,b)]
def sub(a,b): return [x-y for x,y in zip(a,b)]
def mul(w,a): return [x*y for x,y in zip(w,a)]
def run():
 rng=Random(191903); n=6; m=3; checks=0
 def proj(a): return a[:m]+[0]*(n-m)
 for _ in range(5000):
  # Advection-like bilinear map B(a,b), skew in the second slot for every a.
  A=[[[0]*n for _ in range(n)] for _ in range(n)]
  for l in range(n):
   for i in range(n):
    for j in range(i):
     A[l][i][j]=rng.randint(-4,4); A[l][j][i]=-A[l][i][j]
  def B(a,b): return [sum(a[l]*A[l][i][j]*b[j] for l in range(n) for j in range(n)) for i in range(n)]
  u=proj([rng.randint(-4,4) for _ in range(n)]); N=B(u,u); NG=proj(N); R=sub(N,NG)
  def DN(v): return add(B(v,u),B(u,v))
  L=mul([rng.randint(-8,0) for _ in range(n)],u)
  for w in ([1]*n,[rng.randint(-4,5) for _ in range(n)]):
   Wu=mul(w,u)
   J=lambda v:dot(mul(w,v),v)+dot(Wu,DN(v))
   G=[dot(Wu,DN([int(i==j) for i in range(n)])) for j in range(n)]
   G=sub(G,proj(G)); net=add(mul(w,R),G)
   assert J(N)-J(NG)==dot(R,net)==dot(mul(w,R),R)+dot(Wu,DN(R))
   assert dot(R,net)**2<=dot(R,R)*dot(net,net)
   assert dot(mul(w,L),N)+dot(Wu,DN(L))==dot(mul(w,L),NG)+dot(Wu,proj(DN(L)))
   assert dot(Wu,N)==dot(Wu,NG)
   if w==[1]*n: assert net==[0]*n and J(N)==J(NG)==0
   checks+=1
 return dict(fixtures=5000,weight_checks=checks,scope='EXACT_FINITE_DIMENSIONAL_ALGEBRA_ONLY',global_R3='OPEN')
if __name__=='__main__': print(json.dumps(run(),indent=2))
