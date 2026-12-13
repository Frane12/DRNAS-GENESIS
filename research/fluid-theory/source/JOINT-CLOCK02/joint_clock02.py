"""Exact rational certificate for the joint energy/product entry clock (not DNS)."""
from fractions import Fraction as F
from math import factorial, isqrt
import json
from pathlib import Path
D = 10**15

def root_up(x):
    return F(isqrt(x.numerator*D*D//x.denominator)+1,D)

def up(x):
    return F(-(-x.numerator*D//x.denominator),D)

p, ph, nu, A = F(333,106), F(355,113), F(2,25), F(1,5)
d = F(13,4)
z = 3/(2*d)
exp_hi = sum((-z)**k/F(factorial(k)) for k in range(13))
B = 2*A*A*F(3,2)**3*(2*ph/d)*root_up(2*ph/d)*exp_hi/d**2
U = up(F(7,2)*A*A*ph*root_up(ph)+B)
G = up(F(20,3)*A*A*ph*root_up(ph)+(7/d-3/d**2)*B)
W = U*G
Wcrit = 27648*p**4*nu**4
w = F(999,1000)*(2*nu)**4*(2*p)**2
r = F(7,6)**6
delta = F(12,7)
theta4 = r*w/(2916*p**4*nu**4)
assert W < Wcrit and r*w < W
assert theta4 < (2-delta)**4
assert 2-delta < F(4,3)
assert w/(2*p)**2 < (2*nu)**4
# x in [1,r], y=x^(-1/6) in [6/7,1].
# g=7*y^6*(1-y); x*g=7*(1-y), x*x*g'=7*(-1+7*y/6).
# x*g + delta*x*x*g'/2 = 1 identically; check both coefficients.
assert 7 + delta*7/2*(-1) == 1
assert -7 + delta*7/2*F(7,6) == 0
assert 7*(1-F(6,7)) == 1
assert 7*(-1+F(7,6)*F(6,7)) == 0
# Exact rational sign checks across the entire y range by affine monotonicity.
for y in (F(6,7),F(1)):
    assert 7*(-1+F(7,6)*y) >= 0
    assert 7*(1-y) >= 0
T = U*U/(4*nu*w*r)
assert T < F(33) and T < F(94)
result = {k:str(v) for k,v in dict(U_upper=U,G_upper=G,W_upper=W,Wcrit_lower=Wcrit,
    target=w,ratio=r,delta_lower=delta,theta4_upper=theta4,theta4_limit=(2-delta)**4,
    time_upper=T,old_safe_time=F(94),new_safe_time=F(33)).items()}
result['decimal_time_upper_display']=str(up(T))
result['rational_identity_defect']='0'
print(json.dumps(result,indent=2))
Path(__file__).with_name('joint_clock02.json').write_text(json.dumps(result,indent=2)+'\n')
