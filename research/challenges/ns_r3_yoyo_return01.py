"""Exact rational algebra for YOYO-RETURN01. Not a PDE trajectory checker."""
from fractions import Fraction as Q
from itertools import product
import json

I = ((Q(1), Q(0)), (Q(0), Q(1)))

def mul(A, B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)) for i in range(2))

def det(A):
    return A[0][0]*A[1][1]-A[0][1]*A[1][0]

def inv(A):
    d=det(A)
    return ((A[1][1]/d, -A[0][1]/d), (-A[1][0]/d, A[0][0]/d))

def chain(*M):
    R=I
    for A in M:
        R=mul(R,A)
    return R

def trace(A):
    return A[0][0]+A[1][1]

def fixture(r):
    a=(r+1/r)/2; b=(r-1/r)/2
    D=((r,Q(0)),(Q(0),1/r)); B=((a,b),(b,a))
    M=chain(D,B,inv(D),inv(B))
    assert det(M)==1
    assert trace(M)==2-(r-1/r)**4/4
    assert chain(D,inv(D),B,inv(B))==I
    assert trace(chain(B,D,inv(B),inv(D)))==trace(M)
    return M

def budget(K,q,G,d,n):
    assert K>=1 and G>=K and 0<q<1 and d>0 and n>=1
    z=K*q
    exact=sum(G*d*z**j for j in range(n))
    if z<1:
        assert exact==G*d*(1-z**n)/(1-z)
        assert exact<G*d/(1-z)
    elif z==1:
        assert exact==G*d*n
    else:
        assert exact==G*d*(z**n-1)/(z-1)
    return exact, (G*d/(1-z) if z<1 else None)

def main():
    rs={Q(n,d) for n,d in product(range(1,13),range(1,9)) if n>=d}
    for r in rs: fixture(r)
    M=fixture(Q(3))
    assert M==((Q(-119,9),Q(160,9)),(Q(-160,81),Q(209,81)))
    assert trace(M)==Q(-862,81)<-2
    tests=0
    for K,q,n in product((Q(1),Q(3,2),Q(2),Q(3)),(Q(1,4),Q(1,3),Q(1,2),Q(3,4)),(1,2,8,32)):
        budget(K,q,K+1,Q(1,2),n); tests+=1
    assert budget(Q(3,2),Q(1,2),Q(2),Q(1,2),32)[1]==4
    assert budget(Q(2),Q(1,2),Q(2),Q(1,2),32)[1] is None
    print(json.dumps(dict(arithmetic='PASS',matrix_fixtures=len(rs),budget_fixtures=tests,commutator_trace=str(trace(M)),commutator_det=str(det(M)),example_integral_bound='4*Omega0',scope='KINEMATIC_AND_CONDITIONAL_PDE',trajectory='NOT_COMPUTED',native_new_decision='NOT_RUN',universal_regularity='UNKNOWN'),sort_keys=True))

if __name__=='__main__': main()
