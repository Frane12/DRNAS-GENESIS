"""Exact rational LDLᵀ certificate for the two exceptional Fourier chains."""
from fractions import Fraction as Q

N = 128
def a2(p, n):
    q, r = 1+n*n, 1+(n+1)*(n+1)
    return Q(1,16*(q*q*r if n%2==p else q*r*r))
def pivots(m,p):
    d=m
    for n in range(-N,N+1):
        if d<=0:
            return False,n,d<0
        if n<N:
            d=m-a2(p,n)/d
    return True,None,False
lo, hi=Q(25249737138,10**11),Q(25249737139,10**11)
assert pivots(lo,0)==(False,4,True)
assert pivots(hi,0)==(True,None,False)
assert pivots(Q(19,100),1)==(True,None,False)
tail=Q(1,2*N**3)
assert Q(39604335,10**7) < 1/(hi+tail)
assert 1/lo < Q(39604373,10**7)
print("All rational pivots and reciprocal bounds verified.")
