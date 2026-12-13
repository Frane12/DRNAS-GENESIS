"""EXIT70: exact rational lower bounds for the initial tent reconstruction error.
Standard library only. Exact Gaussian Fourier samples (not rounded pilot nodes).
No assertion of an upper bound on the exact-reference reconstruction error.
"""
from fractions import Fraction as F
import json
from pathlib import Path

def exp_neg_bounds(x, n=100):
    """Positive Taylor series for exp(x), then reciprocal; x>=0."""
    x=F(x); assert 0<=x<n+2
    term=F(1); s=term
    for k in range(1,n+1):
        term*=x/k; s+=term
    tail=term*x/(n+1)/(1-x/(n+2))
    return 1/(s+tail),1/s

def audit(h,m):
    assert 0<h<=F(1,2) and m>=1
    uz=F(2,5)*exp_neg_bounds(2)[0]+F(1,5)*exp_neg_bounds(F(5,2))[0]
    loss=(1-(1-h*h/6+h**4/120)**2)*uz
    alias=F(104,2**48-1)
    S0=1+3/h; S1=2/h**2+3/h
    J=m+1; x=h*h*J*J/2
    q=1/(1+h*h*(2*J+1)/2)
    ex=exp_neg_bounds(x)[1]
    T0=2*ex/(1-q)
    T1=2*ex*(J/(1-q)+q/(1-q)**2)
    tail=h**4*F(1,5)*F(7,100)*2*(T1*S0**2+2*S1*T0*S0)
    lower=loss-alias-tail
    return dict(h=h,m=m,N=2*m+1,loss_lower=loss,alias_upper=alias,discarded_nodes_upper=tail,chi0_error_lower=lower)

def encode(x):
    if isinstance(x,F): return dict(rational=str(x),decimal=float(x))
    if isinstance(x,list):return [encode(v) for v in x]
    if isinstance(x,dict):return {k:encode(v) for k,v in x.items()}
    return x

if __name__=='__main__':
    rows=[audit(F(1,2**j),6*2**j) for j in range(1,7)]
    assert rows[0]['chi0_error_lower']>F(568,100000)
    assert rows[0]['chi0_error_lower']>F(5,1000)
    assert rows[4]['chi0_error_lower']>F(2,100000)
    out=dict(status='rigorous lower bound for exact-sample initial tent reconstruction; no complete continuum certificate',rows=rows)
    Path(__file__).with_name('exit70_initial_audit.json').write_text(json.dumps(encode(out),indent=2)+'\n')
    for r in rows: print(r['N'], float(r['loss_lower']),float(r['discarded_nodes_upper']),float(r['chi0_error_lower']))
