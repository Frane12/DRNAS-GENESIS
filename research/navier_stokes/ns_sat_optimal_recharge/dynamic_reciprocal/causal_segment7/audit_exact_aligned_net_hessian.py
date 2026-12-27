from fractions import Fraction as F
from random import Random
rng=Random(20261225)
n=0
for _ in range(512):
 r,s=F(rng.randint(1,20)),F(rng.randint(1,20))
 w,dr=(r+s)/2,r-s
 for k,alpha in ((F(13,4),2),(F(1,4),1)):
  S=alpha*k*w; l=alpha*k*dr; g=2*alpha*F(13,4)*dr
  B,m=(F(rng.randint(-9,9),3) for i in range(2))
  G=2*S*B*B+2*l*B*m+g*B*m
  Q=2*S*(B+l*m/(2*S))**2
  D=(l*l+(l+g)**2)/(4*S)
  assert G-Q/2==S*(B+(l+g)*m/(2*S))**2-D*m*m
  assert S*(-l*l/(4*S))-(l+g)**2/4==-(l*l+(l+g)**2)/4
  n+=2
assert 2*F(3,8)-F(1,2)-F(13,2)==-F(25,4)
assert 2*F(3,8)*(-1+F(1,3))**2==F(1,3)
assert -F(25,4)-F(1,6)==-F(77,12)
print(n+3,"exact rational identities")
