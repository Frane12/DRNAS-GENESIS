"""Causal local forecasts for q=Z/E (smooth NS/Galerkin path).
No global regularity claim. All times in caller's units.
"""
from math import sqrt, log, isfinite

def predict(q, qp, qpp, q3=None, P=None, D=None, Pp=None, Dp=None, nu=None):
    if not all(isfinite(x) for x in (q,qp,qpp)) or q<=0 or qp<=0 or qpp>=0:
        return None
    a,b=qp,-qpp
    linear=a/b
    quadratic=eta=None
    if q3 is not None and isfinite(q3):
        eta=2*a*q3/b**2
        if eta<=1:
            quadratic=2*a/(b+sqrt(b*b-2*a*q3))
    ratio=None
    if all(v is not None and isfinite(v) for v in (P,D,Pp,Dp)) and P>D>0:
        fp=Pp/P-Dp/D
        if fp<0: ratio=-log(P/D)/fp
    return {'linear':linear,'quadratic':quadratic,'log':ratio,'eta':eta,
            'diffusive_horizon':None if nu is None else nu*q*linear}

def conditional_bracket(qp,qpp,K,H):
    """Certified ONLY if |q'''(t+s)|<=K is independently established on [0,H].
    Bounds first positive-to-nonpositive zero of q'; not an estimate of K.
    """
    if not all(isfinite(x) for x in (qp,qpp,K,H)) or not(qp>0 and qpp<0 and K>=0 and H>0): return None
    a,b=qp,-qpp
    if b*b<=2*K*a:return None
    lower=2*a/(b+sqrt(b*b+2*K*a));upper=2*a/(b+sqrt(b*b-2*K*a))
    return (lower,upper) if upper<=H else None
