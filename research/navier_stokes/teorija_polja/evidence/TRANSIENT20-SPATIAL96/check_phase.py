"""Exact bounded phase potentials and a genuine initial recharging sign."""
from fractions import Fraction as F
def phi(y):return y**3*(1-y)
def V1(y):return (1-y**3)/3-(1-y**4)/4
def V2(y):return (1-y**6)/6-2*(1-y**7)/7+(1-y**8)/8
def dV1(y):return -y**2+y**3
def dV2(y):return -y**5+2*y**6-y**7
assert V1(F(0))==F(1,12) and V2(F(0))==F(1,168)
for k in range(101):
 y=F(k,100)
 for m,V,der in [(1,V1,dV1),(2,V2,dV2)]:
  assert -y*der(y)==phi(y)**m
  assert 0<=V(y)<=V(F(0))
  for R in map(F,(-2,0,3)):
   G=F(5);a=F(2);nu=F(1,3)
   Q=G*phi(y)/nu**3
   assert y*der(y)*R+a*nu**(3*m)*Q**m==phi(y)**m*(a*G**m-R)
# c=2 exact known positive shared forcing: signed phase recharging.
nu=F(1,32);P=F(1,2);D=F(9);Dp=F(3)-2*nu*17;Pp=F(5,4)-4*nu*P
rho=Dp/D-Pp/P
assert P-nu*D==F(7,32) and rho==-F(311,144)
print('PHASE exact potentials m=1,2 and forcing/recharge checks PASS; c=2 rho =',rho)
