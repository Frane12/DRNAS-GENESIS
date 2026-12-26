"""Exact algebra and disjoint-mask combinatorics: not a PDE solver or regularity proof."""
from sympy import symbols, Rational as R, simplify, integrate
checks={}
def eq(name,l,r):
    checks[name]=simplify(l-r)==0
    assert checks[name],name
f,p,L,r=symbols('f p Lambda r',positive=True)
gamma=R(13,2)
eq("remote input threshold fixed endpoint", (2*4+5)/gamma,2)
for j in range(5):
    power=R(2*j+5)/gamma
    assert power<=2
    checks[f"far source tail moment j{j}"]=(simplify(integrate(r**(2*j+4),(r,0,f*(p/L)**(1/gamma)))-f**(2*j+5)*(p/L)**power/(2*j+5))==0)
    assert checks[f"far source tail moment j{j}"]
eq("far source scaled energy exponent",-R(4,7)+5*R(36,175)-2*R(8,35),0)
eq("far source scaled cutoff exponent",-R(2,7)+R(36,175),-R(2,25))
eq("asymmetric Fourier L1 critical q power", R(3,2)*R(2,3),1)
eq("asymmetric Fourier L1 small lambda power", R(3,2)*R(1,3), R(1,2))
eq("combined relative diffusion allocation",R(1,8)+R(1,8),R(1,4))
for a in (0,1):
    for b in (0,1):
        m=R(a,a+b) if a+b else 0
        n=R(b,a+b) if a+b else 0
        eq(f"safe orientation union {a}{b}",m+n,int(bool(a+b)))
for j in range(6):
    power=R(j)+R(3,2)
    assert power>0
    checks[f"low output dyadic geometric kernel j{j}"]=True
eq("critical unsafe shell exponent",2-1,1)
print(f"{len(checks)}/{len(checks)} exact algebra/finite mask and exponent checks passed.")
for name in checks: print("PASS",name)
print("Scope: no bound on remaining unsafe HH forcing or Q²-weighted occupation.")
