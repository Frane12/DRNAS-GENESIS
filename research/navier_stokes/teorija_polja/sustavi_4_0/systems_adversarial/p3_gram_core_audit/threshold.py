"""Recompute both thresholds by rational comparisons only.
No DRNAS routine is imported. The second test is a matrix identity tested
on a basis of all trace-free real 3x3 matrices by polarization.
"""
from fractions import Fraction as F
from itertools import combinations,product
from math import isqrt, factorial
from pathlib import Path
import json

def at(x,j):
    return sum(((-1)**k*F(x)**(2*k+1)/(2*k+1) for k in range(j)),F())
# Alternating sums for Machin's formula. Even length is lower.
pl=16*at(F(1,5),40)-4*at(F(1,239),11)
pu=16*at(F(1,5),41)-4*at(F(1,239),10)
N=10**54
sl=F(isqrt(2*N*N),N);su=sl+F(1,N)
assert sl**2<2<su**2 and F("3.14159265358979323846")<pl<pu<F("3.14159265358979323847")
def ab(l):
    a=2-F(9,4)*l*l
    return a,F(5,2)*(1+l)-a
# R^18=(4/3)^18 (a*b)^9 / (S^18 P^18). Only pi and sqrt(2) remain.
def R18(l,pi,rt2):
    a,b=ab(l)
    S18=F(2**12,3**9)/pi**12
    P18=F(2,3)**16*4**4*(1+rt2)**8*F(2,75)
    return F(4,3)**18*(a*b)**9/(S18*P18)
def checkR(l,lo,hi):
    low=R18(l,pl,su)
    high=R18(l,pu,sl)
    assert F(lo)**18<low<high<F(hi)**18
    return dict(lam=str(l),coefficients=[str(x) for x in ab(l)],R_lower=lo,R_upper=hi)
old=F(5,9);new=F(279,500)
ranges=[checkR(old,"4.99219981990384","4.99219981990385"),
        checkR(new,"4.99225727745505","4.99225727745506")]
assert R18(old,pu,sl)<F("4.9922")**18<R18(new,pl,su)
# D + l*N computed directly from the 3x3 matrix. N integrates to zero.
def difference(A,l):
    D=sum(u*u for u in A)+sum(u*u for u in A[:3])
    N=sum(A[3*i+j]*A[3*j+i] for i,j in product(range(3),repeat=2))
    N+=sum(A[3*j]*A[j] for j in range(3))
    a,b=ab(l)
    xx=D+l*N-a*sum(u*u for u in A[:3])-b*A[0]**2
    xx-=sum((A[3*j]+3*l*A[j]/2)**2 for j in [1,2])
    xx-=(1+l)*((A[4]-A[8])**2+(A[5]+A[7])**2)/2
    xx-=(1-l)*(A[5]-A[7])**2/2
    return xx
basis=[]
for i in range(8):
    b=[F(0)]*9;b[i]=F(1);b[8]=-b[0]-b[4];basis.append(b)
test=basis+[[a+b for a,b in zip(u,v)] for u,v in combinations(basis,2)]
for l in (old,new):
    assert -1<l<1 and min(ab(l))>0
    assert all(difference(A,l)==0 for A in test)
# Full spherical integral, via coordinate monomials, for arbitrary symmetric traceless F.
import sympy as sp
r,s,h,k,m=sp.symbols('r s h k m')
T=sp.Matrix([[r,h,k],[h,s,m],[k,m,-r-s]])
def mom(idx):
    if any(idx.count(i)%2 for i in set(idx)):return F(0)
    return F(1,5) if len(set(idx))==1 else F(1,15)
idx=[(q,mom(q)) for q in product(range(3),repeat=4) if mom(q)]
s4=sum(a*b*sp.prod(T[i,j] for i,j in zip(I,J)) for I,a in idx for J,b in idx)
assert sp.expand(s4-sp.Rational(2,75)*sp.trace(T*T)**2)==0
# Explicit upper bounds for the vortex with eta=1 and eps=2/5
# E(x) bounded above by a finite Taylor sum with a geometric tail.
def exp_upper(x,n=60):
    assert 0<x<n+2
    return sum(x**j/factorial(j) for j in range(n+1))+x**(n+1)/factorial(n+1)/(1-x/(n+2))
def rootbounds(x,k,den=10**24):
    i=0;j=den*max(2,int(x)+1)
    while j-i>1:
        mid=(i+j)//2
        if F(mid,den)**k<=x:i=mid
        else:j=mid
    return F(i,den),F(j,den)
L=4*10**6
cq=12/rootbounds(25,3)[0]
eps=F(2,5)
norm_lo=rootbounds(pl**2*L/36,3)[0]-eps
y_hi=exp_upper((1+2*cq)/4)*(eps+(1+cq)*rootbounds(pu,3)[1]/(40*rootbounds(L,3)[0]**2))
assert norm_lo>F("102.72225") and y_hi<F("3.99762")
# Coarse bounds in the second heat-stress criterion
assert rootbounds((8*pl/27)**2*10**9,6)[0]>30
Amax=F(64*18**3,9)*F(2,100)**3
Bmax=F(64*10**3,27)*F(32,10**19)**3
assert Amax<1 and Bmax<F(1,10**47) and Bmax*exp_upper(Amax)<F(1,3*6**3)
result=dict(thresholds=ranges,rounding_up=True,polarization_tests=len(test)*2,
            sphere_nonzero_terms=len(idx)**2,lower_norm_gt="102.72225",upper_Y_lt="3.99762",
            Amax=str(Amax), Bmax=str(Bmax))
Path('threshold.json').write_text(json.dumps(result,indent=2))
print(result)
