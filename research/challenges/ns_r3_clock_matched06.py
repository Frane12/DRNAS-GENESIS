"""Pre-admission rational checks; no native decision or PDE trajectory."""
from fractions import Fraction as Q
import json, hashlib

def exp_bounds(t, n=96):
    if not 0 <= t <= 16: raise ValueError('exponential domain')
    term=s=Q(1)
    for i in range(1,n+1):
        term*=t/i; s+=term
    tail=term*t/(n+1)/(1-t/(n+2))
    return s,s+tail

def packet(g):
    if not 0 < g <= Q(1,16): raise ValueError('packet bandwidth')
    d=g*g; j=8*(1+d)**2; k=2*g*(7+4*d)/(1+d)
    return j,k

def matched(x,j,k,c=Q(1)):
    if not 0<=x<c<=1 or not 0<=k<1 or j<0: raise ValueError('invalid domain')
    if x==0 and k==0: return (Q(0),Q(0))
    a=1-k
    # ratio must be strictly < 1
    l,h=exp_bounds(a*a*j+a*(c-x))
    p=(k+a*x)/(k+a*c)
    return p*l,p*h

def reserve(x,j,k):
    z=x+j*k
    if z>=1: return (Q(2),Q(2))
    l,h=exp_bounds(1-z+j)
    return z*l,z*h

def verdict(bounds):
    l,h=bounds
    return 'PASS' if h<1 else 'REJECT' if l>=1 else 'UNKNOWN'

def rows():
    x=Q(1,20000)
    out=[]
    for n in range(16,25):
        j,k=packet(Q(1,2**n))
        old=reserve(x,j,k); new=matched(x,j,k)
        out.append(dict(n=n, old=verdict(old), new=verdict(new),old_ratio=float(old[1]),new_ratio=float(new[1])))
    return out

def neglog_bounds(q, n=48):
    if not 0<q<=1: raise ValueError('log domain')
    m=0
    while q<Q(1,2):
        q*=2; m+=1
    def series(v):
        s=2*sum((v**(2*i+1)/Q(2*i+1) for i in range(n)),Q(0))
        return s,s+2*v**(2*n+1)/((2*n+1)*(1-v*v))
    l,h=series((1-q)/(1+q)); l2,h2=series(Q(1,3))
    return l+m*l2,h+m*h2

def log_verdict(p,t):
    l,h=neglog_bounds(p)
    return 'PASS' if l>t else 'REJECT' if h<=t else 'UNKNOWN'

def main():
    out=rows()
    assert [r['n'] for r in out if r['old']=='PASS']==list(range(21,25))
    assert [r['n'] for r in out if r['new']=='PASS']==list(range(18,25))
    j,k=packet(Q(1,2**18)); x=Q(1,20000)
    assert matched(x,j,k,Q(1,2))[0]>1
    c=Q(11,20)
    assert matched(x,j,k,c)[1]<1
    b=2*c; d=1-c; F=2*j*k; J=4*j
    grad_bound=2/d*(2*x+F+b*J/(2*d))+8*(1+Q(1,2**36))
    assert grad_bound<182
    # Negative controls: no crossing equality, no negative budgets, no omitted residual.
    assert verdict((Q(1),Q(1)))=='REJECT'
    assert verdict((Q(99,100),Q(101,100)))=='UNKNOWN'
    assert verdict(matched(x,j,0))=='PASS'
    j17,k17=packet(Q(1,2**17))
    assert verdict(matched(x,j17,0))=='PASS'
    assert verdict(matched(x,j17,k17))=='REJECT' 
    assert verdict(matched(x,*packet(Q(1,2**17))))=='REJECT'
    bad=0
    for args in [(Q(1),j,k),(x,-j,k),(x,j,Q(1)),(x,j,-k),(-x,j,k),(x,j,k,x)]:
        try: matched(*args)
        except ValueError: bad+=1
        else: raise AssertionError('admitted invalid domain')
    # Separate evaluation of exponential via scaling and squaring (exact fractions).
    # For 0<=t<=16, use exp(t/16) with 32 terms, then raise both bounds to 16.
    for n in range(16,25):
        j,k=packet(Q(1,2**n)); a=1-k; t=a*a*j+a*(1-x)
        p=k+a*x
        l,h=exp_bounds(t/16,32)
        assert verdict((p*l**16,p*h**16))==verdict(matched(x,j,k))
        assert log_verdict(p,t)==verdict(matched(x,j,k))
        z=x+j*k; t=1-z+j
        l,h=exp_bounds(t/16,32)
        assert verdict((z*l**16,z*h**16))==verdict(reserve(x,j,k))
        assert log_verdict(z,t)==verdict(reserve(x,j,k))
    print(json.dumps({'status':'PASS','rows':out,'cap_11_20_ratio':float(matched(x,*packet(Q(1,2**18)),Q(11,20))[1]),'grad_integral_bound':float(grad_bound),'scaled_exp_checks':18,'independent_log_checks':18,'invalid_controls':bad,'native_new_decision':'NOT_RUN','universal_regularity':'UNKNOWN'},indent=2))
if __name__=='__main__': main()
