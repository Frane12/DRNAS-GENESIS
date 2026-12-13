from fractions import Fraction as F
from random import Random
# Dimensionless s=K/p. A_K filter primitives.
p0=lambda s:F(15,16)*(s-F(19,48)*s**3)
p1=lambda s:-1/(3*s)-F(19,24)*s+F(361,2304)*s**3
cd=p0(F(1,2))+p1(F(5,8))-p1(F(1,2))
assert cd==F(2804057,5898240)
# Exact maximum 125/18+65sqrt(13)/72 < 41/4.
assert F(361,100)**2>13
assert F(125,18)+F(65,72)*F(361,100)<F(41,4)
def L(s):
 if s<F(1,2) or s>4:return F(0)
 if s<=1:return F(4,3)-1/(3*s*s)
 if s<=2:return F(11,12)+1/(12*s*s)
 return F(15,16)
def stock(x):
 if x>=4:return F(0)
 a=F(15,16)*(4-max(x,F(2)))
 if x<2:
  t=max(x,F(1)); a+=F(11,12)*(2-t)+(1/t-F(1,2))/12
 if x<1:
  t=max(x,F(1,2));a+=F(4,3)*(1-t)+(1-1/t)/3
 return a
def visc(x):
 if x>=F(5,8):return F(0)
 if x>=F(1,2):return p1(F(5,8))-p1(x)
 return cd-p0(x)
assert stock(F(0))==F(19,6)
assert visc(F(0))==cd
for a in (2,3,4,8):
 ca=visc(F(1,a));print('a,c_a,2c_a:',a,ca,2*ca)
assert visc(F(1,2))==F(312857,5898240)
assert visc(F(1,4))==F(1455857,5898240)
# Rational fixtures of radial spectral measures, not NS trajectories.
rng=Random(422); count=0
for _ in range(500):
 K=F(rng.randint(1,80),rng.randint(1,10)); ps=[F(rng.randint(1,100),rng.randint(1,10)) for j in range(12)]; es=[F(rng.randint(1,100),100) for j in ps]
 H=sum(p*e*p*p/(p*p+K*K) for p,e in zip(ps,es)); BH=sum(p**3*e*p*p/(p*p+K*K) for p,e in zip(ps,es)); ell=sum(p*e*p*p*K*K/(p*p+K*K)**2 for p,e in zip(ps,es))/H
 A=sum(p*e*stock(K/p) for p,e in zip(ps,es)); d=sum(2*p**3*e*visc(K/p) for p,e in zip(ps,es)); AK=sum(e*L(K/p) for p,e in zip(ps,es))
 assert A<=F(41,4)*H and K*AK<=F(255,4)*H
 assert BH>=K*K*H*(1/ell-1)
 for a in (2,3,4,8):
  ca=visc(F(1,a)); assert d>=2*ca*max(F(0),BH-a*a*K*K*H)>=2*ca*K*K*H*max(F(0),1/ell-1-a*a)
  count+=1
print('PASS:',count,'rational spectral inequalities across 500 synthetic radial measures')
