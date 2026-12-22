from fractions import Fraction as F
alpha=F(5,6)
theta=(3-2*alpha)/4
zpow=(3+2*alpha)/4
assert theta==F(1,3) and zpow==F(7,6)
assert zpow/(1-theta)==F(7,4)
assert 1/(1-theta)==F(3,2) and theta/(1-theta)==F(1,2)
assert (F(5,6))/(1-F(1,2))==F(5,3)
assert F(3,2)*F(1,6)==F(1,4) and F(3,2)*F(2,3)==1
for E0,nu,C,eta in [(F(2),F(1,4),F(3),F(1,2)),(F(5),F(1,16),F(7,2),F(2,3))]:
 rate=2*(1-eta)*nu/E0
 threshold=(C/rate)**4
 assert rate*(C/rate)**8==C*(C/rate)**7
 print('barrier',threshold)
# Known active compactifiable seed normalized on the torus.
P=F(1,4);D=F(3);nu=F(1,16);eta=F(3,4)
assert P-nu*D==F(1,16) and P-eta*nu*D==F(7,64)
print('GEOMETRIC23 exact exponents, coefficients and active-jet margins PASS')
