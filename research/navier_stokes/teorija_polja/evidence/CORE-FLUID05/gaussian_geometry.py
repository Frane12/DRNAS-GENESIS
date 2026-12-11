"""Exact rational bounds for the CORE-FLUID04 Gaussian geometry.
Conditional on source-reported p3 error; not a replay of its PDE certificate.
"""
from fractions import Fraction as Q
from math import comb, factorial

A, T, NU = Q(1,5), Q(1,10), Q(2,25)
ERR = Q(4167800675981249,250000000000000000)

def mom(k):
    if k%2:
        return Q(2**((k+1)//2)*factorial((k+1)//2))*Q(4,5)
    v=1
    for n in range(1,k//2+1):
        v*=2*n+1
    return Q(v)

def add(*ps):
    return [sum((p[i] for p in ps if i<len(p)),Q(0))
            for i in range(max(map(len,ps)))]

def mul(a,b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out

def integ(p):
    return [Q(0)]+[v/(i+1) for i,v in enumerate(p)]

def conv(a,b,j):
    return add(*([comb(j+1,i)*x for x in mul(a[i],b[j+1-i])]
                 for i in range(j+2)))

def ev(p,t):
    return sum((x*t**i for i,x in enumerate(p)),Q(0))

def compute():
    # sqrt(4/3)<7/6, pi/4<11/14, sqrt(2/pi)<4/5.
    assert Q(7,6)**2>Q(4,3)
    h=[[A*mom(j+1)*(Q(7,6)+Q(11,14)*Q(2,3)**(j+1))]
       for j in range(4)]
    p=h
    for n in range(2):
        p=[add(h[j],integ(conv(p,p,j))) for j in range(len(p)-1)]
    delta=ev(integ(mul(p[0],p[0])),T)
    x=2*NU*T; y=x/Q(3,2)**2
    # (1+x)^(-3/2) <= (1+x)^(-1), >=1-3*x/2.
    hi=A*(Q(7,6)/(1+x)+Q(11,14)/(1+y))
    # dual vector has norm <=1; two cross terms vanish and third is nonnegative.
    assert Q(7,4)**2>3
    lo=A*Q(8,21)*(2*(1-Q(3,2)*x)+(1-Q(3,2)*y))
    return dict(heat_lower=lo,heat_upper=hi,p3_minus_heat_upper=delta,
                solution_lower=lo-delta-ERR,solution_upper=hi+delta+ERR)

if __name__=='__main__':
    r=compute()
    assert r['solution_lower']>NU
    assert r['solution_lower']<r['solution_upper']
    for k,v in r.items():
        print(k,str(v),float(v))
