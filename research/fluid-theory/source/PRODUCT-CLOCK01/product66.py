"""Rational audit: full-space energy-enstrophy product clock (not DNS)."""
from fractions import Fraction as R
from math import isqrt, factorial
import json
from pathlib import Path
D=10**15

def up(x):
    return R(-(-x.numerator*D//x.denominator),D)

def sqrtup(x):
    return R(isqrt(x.numerator*D*D//x.denominator)+1,D)

def fourthup(x):
    return sqrtup(sqrtup(x))

pi_lo,pi_hi=R(333,106),R(355,113)
nu,A=R(2,25),R(1,5)
d=R(13,4); x=R(3)/(2*d)
assert 0<x<1
# Even Taylor truncation bounds exp(-x) above.
e=sum((-x)**k/R(factorial(k)) for k in range(13))
B=2*A*A*R(3,2)**3*(2*pi_hi/d)*sqrtup(2*pi_hi/d)*e/d**2
U=up(R(7,2)*A*A*pi_hi*sqrtup(pi_hi)+B)
G=up(R(20,3)*A*A*pi_hi*sqrtup(pi_hi)+(7/d-3/d**2)*B)
W=U*G
# C^4=1/(2916*pi^4); use lower bound for pi.
C4=1/(2916*pi_lo**4)
Wcrit=R(256,27)*nu**4/C4
Amax=R(608,1000)
assert W*(Amax/A)**4<Wcrit
# Exact fractional fourth-root envelope, with max over q>=1.
def delta(w):
    theta4=C4*w/nu**4
    if theta4<=R(4,3)**4:
        return 2-fourthup(theta4)
    return 1-R(27,256)*theta4
assert delta(W)>0 and delta(W*(Amax/A)**4)>0
# Strict Fourier entry: use target slightly below conservative threshold.
Wstar=(2*nu)**4*(2*pi_lo)**2*R(999,1000)
assert Wstar<W

def clock(n):
    # Partition reciprocal W; on each segment use upper W at its left end.
    a,b=1/W,1/Wstar
    dt=(b-a)/n
    return sum(up(U*U*dt/(2*nu*delta(1/(a+i*dt)))) for i in range(n))

rows=[]
for n in (1,8,32,128,512):
    t=clock(n); rows.append({'panels':n,'time_upper':float(t),'time_upper_exact':str(t)})
T=clock(128);safe=T.numerator//T.denominator+1
assert safe>T
# On reaching Wstar, chi^-1 is strictly below 2nu; product stays decreasing.
chi4=Wstar/(2*pi_lo)**2
assert chi4<(2*nu)**4
out={'U_upper_exact':str(U),'G_upper_exact':str(G),'W_upper_exact':str(W),
     'U_upper':float(U),'G_upper':float(G),'W_upper':float(W),
     'Wcrit_lower':float(Wcrit),'A_certified':float(Amax),
     'Amax_W_over_Wcrit_upper':float(W*(Amax/A)**4/Wcrit),
     'theta_A02_upper':float(fourthup(C4*W/nu**4)),
     'delta_A608_lower':float(delta(W*(Amax/A)**4)),
     'Wstar_exact':str(Wstar),'Wstar':float(Wstar),
     'clock':rows,'safe_integer_T':safe,'chi_entry_fourth_power_upper_exact':str(chi4)}
print(json.dumps(out,indent=2));Path(__file__).with_name('product66.json').write_text(json.dumps(out,indent=2)+'\n')
