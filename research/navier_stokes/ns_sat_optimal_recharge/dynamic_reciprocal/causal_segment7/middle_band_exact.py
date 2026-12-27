#!/usr/bin/env python3
"""Exact signed projection/recharge audit, pinned CORE field; no solver fallback.
Uses complete Fourier tangent from archived rational arithmetic implementation.
"""
import json, hashlib, sys, tempfile, zipfile
from pathlib import Path
from fractions import Fraction as F
HERE=Path(__file__).resolve().parent
ZIP=HERE/'DRNAS-JOINT-GRADIENT-EXACT-SAT.zip'
assert hashlib.sha256(ZIP.read_bytes()).hexdigest()=='c46f2d9835e8dfa009eea70dde1b919cb364b5eb9ec818f6767ca5a0ee279641'
with tempfile.TemporaryDirectory() as td, zipfile.ZipFile(ZIP) as z:
 p=Path(td)
 (p/'direct_audit_extended.py').write_bytes(z.read('direct_audit_extended.py'))
 sys.path.insert(0,str(p))
 from direct_audit_extended import *
 panel=json.loads(z.read('gradient_0_0/panel.json'))
 amp=[1,1,-1,-1,1,-1]
 MZ=tuple(tuple(Z for _ in range(3)) for _ in range(3))
 def plus(a,b):return dictplus(a,b,matadd,MZ)
 def mul(a,c):return {k:mat_sc(v,c) for k,v in a.items()}
 def minus(a,b):return plus(a,mul(b,-1))
 def tf(a):return {k:tuple(tuple(v[i][j]-(tr(v)/3 if i==j else Z) for j in range(3))for i in range(3))for k,v in a.items()}
 def anti(a,b):return tf(plus(matconv(a,b),matconv(b,a)))
 def norms(a,b):return real(pair(a,b,trpair))
 def filt(a,f):return {k:mat_sc(v,f(knorm2(k)))for k,v in a.items()}
 def eq(a,b):return all(a.get(k,MZ)==b.get(k,MZ) for k in set(a)|set(b))
 def cutoff(alpha,R2):
  # smooth compact multiplier plateau below R², zero above 2R².
  x=F(alpha,R2)-1
  if x<=0:return F(1),F(0)
  if x>=1:return F(0),F(0)
  # R²'(0)=1, includes time derivative of both boundaries
  return 1-3*x*x+2*x*x*x, 6*x*(1-x)*alpha/(R2*R2)
 def c(alpha,r):return cutoff(alpha,r)[0]
 def ct(alpha,r):return cutoff(alpha,r)[1]
 def lap(a):return filt(a,lambda alpha:-alpha)
 def adv(u,a):
  out={}
  for k,v in u.items():
   for l,d in a.items():
    kl=ka(k,l);x=mat_sc(d,I*dot(v,l))
    out[kl]=matadd(out.get(kl,MZ),x)
  return out
 def grad_sq(a):
  out={}
  for k,v in a.items():
   for l,w in a.items():
    kl=ka(k,l);x=mat_sc(matmul(v,w),-sum(i*j for i,j in zip(k,l)))
    out[kl]=matadd(out.get(kl,MZ),x)
  return tf(out)
 def run(nu):
  U={}
  for b,a in zip(panel['modes'],amp):
   k=tuple(b['k']);v=tuple(C(F(a*r),F(a*i)) for r,i in zip(b['re'],b['im']))
   U[k]=v;U[kn(k)]=tuple(i.conjugate() for i in v)
  G=grad(U);S=sym(G);Om={k:tuple(tuple((v[i][j]-v[j][i])/2 for j in range(3))for i in range(3))for k,v in G.items()}
  q=scalarconv(G,G,trpair);K=pressure(q);K0=tf(K)
  w=dictplus(projection(vconv(U,curl(U),cross)),{k:sc(v,-nu) for k,v in lapneg(U).items()},vecadd,(Z,Z,Z))
  Gt=grad(w);St=sym(Gt);qt={k:z*2 for k,z in scalarconv(G,Gt,trpair).items()};K0t=tf(pressure(qt))
  T=plus(plus(matconv(S,S),matconv(Om,Om)),K)
  assert eq(plus(St,adv(U,S)),plus(mul(T,-1),mul(lap(S),nu)))
  R=F(3,2)
  h=lambda a:1-c(a,R);ht=lambda a:-ct(a,R)
  Sh=filt(S,h);Sht=plus(filt(St,h),filt(S,ht))
  comm=minus(adv(U,Sh),filt(adv(U,S),h))
  Shsrc=plus(plus(mul(filt(T,h),-1),comm),filt(S,ht))
  assert eq(minus(plus(Sht,adv(U,Sh)),mul(lap(Sh),nu)),Shsrc)
  A=tf(matconv(S,S));At=anti(S,St);Ah=tf(matconv(Sh,Sh));Aht=anti(Sh,Sht)
  Al=minus(A,Ah);Alt=minus(At,Aht)
  Ahsrc=minus(anti(Sh,Shsrc),mul(grad_sq(Sh),2*nu))
  assert eq(minus(plus(Aht,adv(U,Ah)),mul(lap(Ah),nu)),Ahsrc)
  B=plus(K0,A);Bt=plus(K0t,At);Y=plus(K0,Ah);Yt=plus(K0t,Aht)
  assert eq(B,plus(Y,Al)) and eq(Bt,plus(Yt,Alt))
  a,b=F(3,2),F(9,2)
  masks=[(lambda x:c(x,a),lambda x:ct(x,a)),(lambda x:c(x,b)-c(x,a),lambda x:ct(x,b)-ct(x,a)),(lambda x:1-c(x,b),lambda x:-ct(x,b))]
  rows=[]
  for mask,md in masks:
   stock=norms(filt(B,mask),B)/2
   motion=norms(filt(B,md),B)/2
   derivative=norms(filt(B,mask),Bt)+motion
   heat=nu*norms(filt(B,lambda x:mask(x)*x),B)
   aterm=-norms(filt(B,mask),adv(U,B))
   source=norms(filt(B,mask),minus(plus(Bt,adv(U,B)),mul(lap(B),nu)))
   assert derivative+heat==aterm+source+motion
   y=norms(filt(Y,mask),Y)/2;x=norms(filt(Al,mask),Al)/2
   sq=norms(filt(minus(Y,Al),mask),minus(Y,Al))/2
   assert stock==2*y+2*x-sq
   assert derivative==norms(filt(Y,mask),Yt)+norms(filt(Al,mask),Alt)+norms(filt(Y,mask),Alt)+norms(filt(Al,mask),Yt)+motion
   rows.append([stock,derivative,heat,aterm,source,motion,x,y,sq])
  assert sum(r[5]for r in rows)==0
  assert sum(r[3]for r in rows)==0
  assert sum(r[0]for r in rows)==norms(B,B)/2
  assert sum(r[1]for r in rows)==norms(B,Bt)
  assert sum(r[2]for r in rows)==nu*norms(filt(B,lambda x:x),B)
  print('PASS nu=',nu,'middle [F,Fprime,heat,transport,source,motion,X,Y,square]=',*(str(v)for v in rows[1]))
 for nu in [F(0),F(1,1000),F(1,100),F(1,100000000)]:run(nu)
 print('PASS all exact band, moving-boundary, high-input material-tangent and square identities; no continuum estimate inferred from test.')
